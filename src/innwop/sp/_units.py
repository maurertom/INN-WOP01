"""From cells to patients: per-unit summaries, paired tests across niches, depth control."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .. import stats


def per_unit(cells: pd.DataFrame, value: str | list[str], *, unit: str = "patient_id", by: str = "niche",
             min_cells: int = 50, how: str = "mean") -> pd.DataFrame:
    """One value per (unit, by): mean of `value`, or with how="pct_pos" the percentage of cells above 0."""
    values = [value] if isinstance(value, str) else list(value)
    g = cells.groupby([unit, by], observed=True)
    v = cells[values].gt(0).mul(100.0) if how == "pct_pos" else cells[values]
    out = v.groupby([cells[unit], cells[by]], observed=True).mean()
    out.insert(0, "n_cells", g.size())
    return out[out["n_cells"] >= min_cells].reset_index()


def paired_tests(units: pd.DataFrame, *, value: str, unit: str = "patient_id", by: str = "niche",
                 levels: list[str] | None = None, reference: str | None = None,
                 min_patients: int = 8) -> pd.DataFrame:
    """Each level of `by` against the patient's other levels (or `reference`): Wilcoxon signed-rank, BH over levels."""
    w = units.pivot_table(index=unit, columns=by, values=value, observed=True)
    w.columns = [str(c) for c in w.columns]
    levels = [c for c in (levels or list(w.columns)) if c in w.columns]
    rows = []
    for lev in levels:
        if lev == reference:
            continue
        other = w[reference] if reference else w.drop(columns=lev).mean(axis=1)
        d = (w[lev] - other).dropna()
        if len(d) < min_patients:
            continue
        nz = d[d != 0]
        p = stats.signed_rank(nz.to_numpy()) if len(nz) else np.nan
        rows.append(dict(level=lev, n_patients=int(len(d)), median_delta=float(d.median()),
                         frac_up=float((d > 0).mean()), median_value=float(w[lev].dropna().median()), p=p))
    out = pd.DataFrame(rows)
    if len(out):
        out["q"] = stats.bh(out["p"], nan="omit")
    return out


def depth_matched(cells: pd.DataFrame, value: str, *, group: str, depth: str = "transcript_counts",
                  n_bins: int = 10) -> pd.DataFrame:
    """A positivity rate per group, crude and standardized over `n_bins` depth bins of all cells."""
    d = cells[[group, value, depth]].copy()
    d["_bin"] = pd.qcut(d[depth].rank(method="first"), n_bins, labels=False)
    weight = d["_bin"].value_counts(normalize=True).sort_index()
    rows = []
    for g, s in d.groupby(group, observed=True):
        r = s.groupby("_bin")[value].mean()
        w = weight.reindex(r.index)
        rows.append({group: g, "n_cells": len(s), "crude_pct": 100 * float(s[value].mean()),
                     "standardised_pct": 100 * float((r * w).sum() / w.sum()), "bins_covered": int(r.notna().sum())})
    return pd.DataFrame(rows)


def thin(counts: pd.DataFrame, depth, *, target: int = 100, seed: int = 0) -> tuple[pd.DataFrame, np.ndarray]:
    """Binomial thinning of every cell's counts to depth `target`; shallower cells kept and flagged False.
    One generator draws the genes in column order: the result depends on the column order."""
    rng = np.random.default_rng(seed)
    n = np.asarray(depth, float)
    ok = n >= target
    p = np.where(ok, target / np.maximum(n, 1), 1.0)
    out = {}
    for g in counts.columns:
        c = counts[g].to_numpy().astype(np.int64)
        out[g] = np.where(ok, rng.binomial(c, p), c).astype(np.uint16)
    return pd.DataFrame(out, index=counts.index), ok
