"""Cell-state composition per sample on the complete sample x state grid, and the scCODA reference sweep."""

from __future__ import annotations

import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd

MALIGNANT = ["LUAD", "LUAD MSLN", "LUSC", "Neuroendocrine"]
RENAMED = {"B cells proliferating": "GC B cells", "Plasma Proliferating": "Plasmablasts"}

# pertpy's NUTS defaults, one chain, fixed key
NUM_SAMPLES = 10_000
NUM_WARMUP = 1_000
RNG_KEY = 0
FDR_LEVELS = (0.05, 0.1, 0.2)
FDR = 0.1


def model_states(obs: pd.DataFrame) -> pd.Series:
    """Fine states of the composition models: malignant states pooled, B cells on the B-cell labels (67 states)."""
    state = obs["cell_type_fine"].astype(str).replace({**RENAMED, **dict.fromkeys(MALIGNANT, "Malignant")})
    b = obs["cell_type"].astype(str).eq("B cells")
    state[b] = obs.loc[b, "cell_type_fine_b"].astype(str)
    return state.rename("state")


def parent_map(state: pd.Series, cell_type: pd.Series) -> pd.Series:
    """Coarse cell type of each fine state."""
    pairs = pd.DataFrame({"state": state.astype(str), "cell_type": cell_type.astype(str)}).drop_duplicates()
    assert pairs["state"].is_unique, "a state belongs to more than one cell type"
    return pairs.set_index("state")["cell_type"].sort_index()


def counts(obs: pd.DataFrame, state: str | pd.Series = "cell_type_fine", *, sample: str = "sample_id",
           states=None) -> pd.DataFrame:
    """Cells per sample (rows) and state (columns) on the complete grid, zeros filled.
    Samples in order of first occurrence (that of the shipped scCODA fits); states sorted, or as `states` names them."""
    labels = (obs[state] if isinstance(state, str) else state).astype(str)
    samples = obs[sample].astype(str)
    grid = pd.crosstab(samples, labels)
    columns = sorted(grid.columns) if states is None else list(states)
    # crosstab sorts the samples; restore first-occurrence order
    out = grid.reindex(index=pd.unique(samples), columns=columns, fill_value=0)
    out.index.name, out.columns.name = sample, None
    return out


def fractions(counts: pd.DataFrame, within=None) -> pd.DataFrame:
    """Percent of each sample's cells per state; with `within`, a list of states, only those form the denominator."""
    part = counts if within is None else counts[list(within)]
    return part.div(part.sum(axis=1), axis=0) * 100


def sample_table(obs: pd.DataFrame, columns=("patient_id", "treatment_status", "response_coarse"), *,
                 sample: str = "sample_id") -> pd.DataFrame:
    """One row per sample with columns that are constant within a sample, samples in the order they first occur."""
    table = obs[[sample, *columns]].astype("object").drop_duplicates()
    assert table[sample].is_unique, "a column varies within a sample"
    table[sample] = table[sample].astype(str)
    return table.set_index(sample)


def reference_ranking(counts: pd.DataFrame) -> pd.DataFrame:
    """pertpy's reference criterion on raw counts: present in more than 95 % of samples first, then by dispersion."""
    x = counts.to_numpy(float)
    rel = x / x.sum(axis=1, keepdims=True)
    rank = pd.DataFrame({"presence": 1.0 - (x == 0).mean(axis=0), "dispersion": rel.var(axis=0) / rel.mean(axis=0),
                         "total_cells": x.sum(axis=0)}, index=counts.columns)
    rank["eligible"] = rank["presence"] > 0.95
    return rank.sort_values(["eligible", "dispersion"], ascending=[False, True])


def _sample_adata(counts: pd.DataFrame, samples: pd.DataFrame):
    import anndata as ad

    obs = samples.loc[counts.index].copy()
    for column in obs.columns:
        if obs[column].dtype == object:
            obs[column] = obs[column].astype("category")
    adata = ad.AnnData(X=counts.to_numpy(np.float64), obs=obs, var=pd.DataFrame(index=counts.columns.astype(str)))
    # arviz 1.2 fails on a named obs index
    adata.obs.index.name = None
    adata.var.index.name = None
    return adata


def fit(counts: pd.DataFrame, samples: pd.DataFrame, *, group: str, base: str, reference: str,
        fdr_levels=FDR_LEVELS) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """One scCODA model with one reference state, `group` against `base`: effects, credible calls per FDR, run info."""
    import pertpy as pt

    formula = f"C({group}, Treatment('{base}'))"
    adata = _sample_adata(counts, samples)
    model = pt.tl.Sccoda()
    start = time.time()
    prepared = model.prepare(adata, formula=formula, reference_cell_type=reference)
    # slow: 16 to 33 min per fit (treatment), 2 to 11 min (response), one thread each
    model.run_nuts(prepared, num_samples=NUM_SAMPLES, num_warmup=NUM_WARMUP, rng_key=RNG_KEY)
    seconds = time.time() - start

    params = prepared.uns["scCODA_params"]
    # the key carries the whole term, e.g. effect_df_C(treatment_status, Treatment('naive'))[T.INNWOP]
    keys = [k for k in prepared.varm if k.startswith("effect_df_") and group in k]
    assert len(keys) == 1, f"expected one effect column for {group}, found {keys}"
    key = keys[0]
    design_column = key.removeprefix("effect_df_")

    effects = prepared.varm[key].copy()
    effects.index.name = "cell_type"
    effects = effects.reset_index().assign(reference=reference)

    rows = []
    for fdr in fdr_levels:
        # set_fdr rewrites the effect table in place: read the fold changes at each level
        model.set_fdr(prepared, est_fdr=fdr)
        cred = model.credible_effects(prepared)
        cred = cred[cred.index.get_level_values("Covariate") == design_column]
        lfc = prepared.varm[key]["log2-fold change"]
        for cell_type, is_credible in zip(cred.index.get_level_values("Cell Type"), cred.to_numpy()):
            rows.append({"cell_type": cell_type, "fdr": fdr, "credible": bool(is_credible),
                         "log2fc": float(lfc.get(cell_type, np.nan)),
                         "threshold_prob": float(params.get("threshold_prob", np.nan))})
    credible = pd.DataFrame(rows).assign(reference=reference)

    info = {"reference": reference, "reference_index": int(params["reference_index"]), "formula": formula,
            "design_column": design_column, "n_samples": int(adata.n_obs), "n_states": int(adata.n_vars),
            "num_samples": NUM_SAMPLES, "num_warmup": NUM_WARMUP, "rng_key": RNG_KEY,
            "num_chains": int(params["mcmc"]["num_chains"]),
            "acceptance_rate": float(np.mean(params["mcmc"]["acceptance_rate"])),
            "seconds": round(seconds, 1), "pertpy": pt.__version__}
    return effects, credible, info


def _slug(name: str) -> str:
    return "".join(c if c.isalnum() else "-" for c in str(name)).strip("-")


def _fit_and_save(args) -> dict:
    counts, samples, kwargs, folder = args
    effects, credible, info = fit(counts, samples, **kwargs)
    if folder is not None:
        stem = _slug(kwargs["reference"])
        effects.to_parquet(folder / f"effects_{stem}.parquet")
        credible.to_parquet(folder / f"credible_{stem}.parquet")
        (folder / f"run_{stem}.json").write_text(json.dumps(info, indent=1))
    return {"effects": effects, "credible": credible, "info": info}


def sweep(counts: pd.DataFrame, samples: pd.DataFrame, *, group: str, base: str, references, workers: int = 8,
          folder: Path | str | None = None) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """One scCODA fit per reference state in parallel; with `folder`, finished fits are saved and reused."""
    folder = None if folder is None else Path(folder)
    if folder is not None:
        folder.mkdir(parents=True, exist_ok=True)

    def stored(ref):
        return folder is not None and (folder / f"run_{_slug(ref)}.json").exists()

    todo = [r for r in references if not stored(r)]
    single_thread = {"OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
                     "XLA_FLAGS": "--xla_force_host_platform_device_count=1"}
    saved = {k: os.environ.get(k) for k in single_thread}
    os.environ.update(single_thread)       # inherited by the worker processes
    try:
        jobs = [(counts, samples, dict(group=group, base=base, reference=r), folder) for r in todo]
        with ProcessPoolExecutor(max_workers=max(1, min(workers, len(jobs) or 1)),
                                 mp_context=get_context("spawn")) as pool:
            done = {job[2]["reference"]: out for job, out in zip(jobs, pool.map(_fit_and_save, jobs))}
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v

    parts = []
    for ref in references:
        if ref in done:
            parts.append(done[ref])
        else:
            stem = _slug(ref)
            parts.append({"effects": pd.read_parquet(folder / f"effects_{stem}.parquet"),
                          "credible": pd.read_parquet(folder / f"credible_{stem}.parquet"),
                          "info": json.loads((folder / f"run_{stem}.json").read_text())})
    effects = pd.concat([p["effects"] for p in parts], ignore_index=True)
    credible = pd.concat([p["credible"] for p in parts], ignore_index=True)
    runs = pd.DataFrame([p["info"] for p in parts])
    return effects, credible, runs


def consensus(credible: pd.DataFrame, parent: pd.Series | dict) -> pd.DataFrame:
    """Votes of the reference fits per FDR level and state (own reference left out); credible above half."""
    rows = []
    for fdr, at_fdr in credible.groupby("fdr", sort=True):
        for cell_type, g in at_fdr.groupby("cell_type"):
            fits = g[g["reference"] != cell_type]
            lfc = fits.loc[fits["credible"], "log2fc"].dropna()
            rows.append({
                "fdr": fdr,
                "cell_type": cell_type,
                "times_credible": int(fits["credible"].sum()),
                "n_refs": int(len(fits)),
                "pct_credible": float(fits["credible"].mean()) if len(fits) else np.nan,
                "median_log2fc": float(lfc.median()) if len(lfc) else np.nan,
                "min_log2fc": float(lfc.min()) if len(lfc) else np.nan,
                "max_log2fc": float(lfc.max()) if len(lfc) else np.nan,
                "sign_stable": bool(len(lfc) > 0 and (np.sign(lfc) == np.sign(lfc.iloc[0])).all()),
                "baseline_log2fc": (float(fits.loc[~fits["credible"], "log2fc"].median())
                                    if (~fits["credible"]).any() else np.nan),
            })
    out = pd.DataFrame(rows)
    out["is_credible"] = out["pct_credible"] > 0.5
    out["cell_type_parent"] = out["cell_type"].map(dict(parent))
    assert out["cell_type_parent"].notna().all(), "a state has no parent cell type"
    out = out.sort_values(["is_credible", "times_credible", "median_log2fc"], ascending=[False, False, False])
    return out.sort_values("fdr", kind="stable").reset_index(drop=True)


def called(table: pd.DataFrame, min_share: float = 0.5) -> pd.Series:
    """Credible, and credible in at least `min_share` of the fits of that state."""
    floor = np.ceil(min_share * table["n_refs"])
    return table["is_credible"].astype(bool) & (table["times_credible"] >= floor)
