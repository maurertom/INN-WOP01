"""scCellFie metabolic task scores of malignant tumor cells, averaged per sample (paper run: --graph stored --min-cells 1)."""
from __future__ import annotations

import os
import argparse
import hashlib
import json
import urllib.request
from pathlib import Path

import anndata as ad
import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import sccellfie                         # installed in the cluster environment only
from sccellfie.datasets.database import load_sccellfie_database
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf

matplotlib.use("Agg")

DATA_DIR = os.environ["INNWOP_DATA_DIR"]

DATA = Path(DATA_DIR + "/INNWOP")
REPO = Path(__file__).resolve().parent.parent
MALIGNANT = ["LUAD", "LUAD MSLN", "LUSC", "Neuroendocrine"]
DB_URL = "https://github.com/earmingol/scCellFie/raw/refs/heads/main/task_data/homo_sapiens/"
DB_FILES = ["Rxn-Info-Recon2-2.json", "Task-Info.csv", "Task_by_Rxn.csv", "Task_by_Gene.csv",
            "Rxn_by_Gene.csv", "Thresholds.csv"]


def fetch_db(folder: Path) -> dict:
    """Download the task database from scCellFie's GitHub `main` into `folder`; returns the MD5 of each file."""
    folder.mkdir(parents=True, exist_ok=True)
    for f in DB_FILES:
        if not (folder / f).exists():
            urllib.request.urlretrieve(DB_URL + f, folder / f)
    return {f: hashlib.md5((folder / f).read_bytes()).hexdigest() for f in DB_FILES}


def within_sample_knn(a: ad.AnnData, rep: str = "X_scvi", k: int = 10) -> None:
    """Replace the stored cross-patient graph with a block-diagonal kNN built inside each `batch`."""
    E = np.asarray(a.obsm[rep])
    parts = {"distances": [], "connectivities": []}
    for _, idx in a.obs.groupby("batch").indices.items():
        if len(idx) == 1:                              # one-cell sample: self-loop, left unsmoothed
            for key, v in (("distances", 1e-9), ("connectivities", 1.0)):
                parts[key].append((idx, idx, np.array([v])))
            continue
        s = ad.AnnData(obs=pd.DataFrame(index=a.obs_names[idx]), obsm={rep: E[idx]})
        sc.pp.neighbors(s, use_rep=rep, n_neighbors=min(k, len(idx)))
        for key in parts:
            m = s.obsp[key].tocoo()
            parts[key].append((idx[m.row], idx[m.col], m.data))
    for key, p in parts.items():
        r, c, v = (np.concatenate(x) for x in zip(*p))
        a.obsp[key] = sp.csr_matrix((v, (r, c)), shape=(a.n_obs, a.n_obs))
    a.uns["neighbors"] = {"connectivities_key": "connectivities", "distances_key": "distances",
                          "params": {"n_neighbors": k, "method": "umap", "metric": "euclidean",
                                     "use_rep": rep, "scope": "within batch"}}
    D = a.obsp["distances"].tocoo()
    b = a.obs["batch"].to_numpy()
    assert (b[D.row] == b[D.col]).all(), "kNN edge crosses samples"
    deg = np.diff(a.obsp["distances"].tocsr().indptr)
    print(f"within-sample kNN on {rep}: k = {k}, neighbours per cell min {deg.min()} / median {np.median(deg):.0f}")


def cliffs(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.sign(b[None, :] - a[:, None]).mean())          # > 0: higher in treated


def load(path: Path) -> ad.AnnData:
    full = ad.read_h5ad(path, backed="r")
    label = "cell_type_epi" if "cell_type_epi" in full.obs else "cell_type_fine"
    m = (full.obs["tissue_type"].astype(str).eq("TU")
         & full.obs[label].astype(str).isin(MALIGNANT)).to_numpy()
    a = full[m].to_memory()
    a.X = a.layers["counts"].copy()                                   # scCellFie takes counts
    if "n_counts" not in a.obs:
        a.obs["n_counts"] = np.asarray(a.X.sum(axis=1)).ravel()
    for c in ("batch", "treatment_status", "histology"):
        a.obs[c] = a.obs[c].astype(str)
    assert (a.obs.groupby("batch")["treatment_status"].nunique() == 1).all(), "arm varies within a sample"
    return a


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--object", default=str(DATA / "adata_epi_temp.h5ad"))
    ap.add_argument("--min-cells", type=int, default=20)
    ap.add_argument("--n-perm", type=int, default=2000)
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--graph", choices=["within", "stored"], default="within",
                    help="within: kNN rebuilt inside each sample (default). stored: the run of the paper, one pooled call "
                         "on the object's scVI graph (k = 20, across patients and arms)")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    out = Path(args.out or REPO / "metabolic_tasks" / f"{args.graph}_min{args.min_cells}")
    out.mkdir(parents=True, exist_ok=True)

    a = load(Path(args.object))
    n = a.obs.groupby("batch").size()
    keep = n[n >= args.min_cells].index
    a = a[a.obs["batch"].isin(keep)].copy()
    print(f"{a.n_obs:,} malignant tumour cells in {len(keep)} samples (≥ {args.min_cells} cells); "
          f"dropped {int((n < args.min_cells).sum())} samples")

    db_md5 = fetch_db(out / "sccellfie_db")
    db = load_sccellfie_database(organism="human", task_folder=str(out / "sccellfie_db"))
    del a.raw
    for k in list(a.layers):
        del a.layers[k]
    stored_nb = dict(a.uns["neighbors"])
    a.uns.clear()
    if args.graph == "within":
        within_sample_knn(a, rep="X_scvi", k=10)       # within-sample graph replaces the stored scVI graph
        per = out / "per_sample"
        per.mkdir(exist_ok=True)
        sccellfie.run_sccellfie_pipeline(
            a, organism="human", sccellfie_db=db, n_counts_col="n_counts",
            process_by_group=True, groupby="batch",      # one sample at a time
            neighbors_key="neighbors", n_neighbors=10, batch_key=None,
            threshold_key="sccellfie_threshold", smooth_cells=True, alpha=0.33,
            chunk_size=5000, disable_pbar=False, save_folder=str(per), save_filename="sccellfie")
        # returns nothing in this mode; samples joined outer, a missing task = 0
        mt = ad.concat([ad.read_h5ad(per / f"sccellfie_{b.replace(' ', '_')}_metabolic_tasks.h5ad")
                        for b in keep], join="outer", fill_value=0)
    else:                                              # one pooled call on the stored graph
        a.uns["neighbors"] = stored_nb
        res = sccellfie.run_sccellfie_pipeline(
            a, organism="human", sccellfie_db=db, n_counts_col="n_counts",
            process_by_group=False, neighbors_key="neighbors", n_neighbors=10, batch_key=None,
            threshold_key="sccellfie_threshold", smooth_cells=True, alpha=0.33,
            chunk_size=5000, disable_pbar=False, save_folder=None, save_filename=None)
        mt = res["adata"].metabolic_tasks
    assert set(mt.obs_names) == set(a.obs_names) and mt.obs_names.is_unique, "scCellFie read-back lost cells"
    mt.obs["batch"] = a.obs.loc[mt.obs_names, "batch"].to_numpy()
    task_info = db["task_info"].set_index("Task")
    X = mt.X.toarray() if hasattr(mt.X, "toarray") else np.asarray(mt.X)
    scores = pd.DataFrame(X, index=mt.obs_names, columns=mt.var_names)
    scores["batch"] = mt.obs["batch"].astype(str).values
    tasks = list(mt.var_names)

    # per-sample table
    meta = (a.obs.groupby("batch")
              .agg(arm=("treatment_status", "first"), histology=("histology", "first"),
                   n_cells=("n_counts", "size"), median_umi=("n_counts", "median")))
    pp = scores.groupby("batch")[tasks].mean().join(meta)
    pp["log_umi"] = np.log10(pp["median_umi"])
    pp.to_csv(out / "task_scores_per_patient.csv")
    na, tr = pp["arm"].eq("naive"), pp["arm"].eq("INNWOP")
    print("samples per arm:", pp["arm"].value_counts().to_dict(),
          "| LUSC per arm:", pp.groupby("arm")["histology"].apply(lambda s: int((s == "LUSC").sum())).to_dict())

    # per-task statistics
    rows = []
    for t in tasks:
        v = pp[t]
        if v.std() == 0:
            continue
        r = {"task": t, "median_naive": v[na].median(), "median_treated": v[tr].median(),
             "cliffs_delta": cliffs(v[na], v[tr]),
             "p_mwu": mannwhitneyu(v[na], v[tr], alternative="two-sided").pvalue}
        sd = np.sqrt((v[na].std(ddof=1) ** 2 + v[tr].std(ddof=1) ** 2) / 2)
        r["cohens_d"] = (v[tr].mean() - v[na].mean()) / (sd + 1e-12)
        d = pd.DataFrame({"y": (v - v.mean()) / v.std(), "arm": (pp["arm"] == "INNWOP").astype(int),
                          "lusc": (pp["histology"] == "LUSC").astype(int), "depth": pp["log_umi"]})
        fit = smf.ols("y ~ arm + lusc + depth", data=d).fit()
        r["beta_arm_adj"], r["p_arm_adj"] = fit.params["arm"], fit.pvalues["arm"]
        r["rho_depth"] = float(pd.Series(v).corr(pp["log_umi"], method="spearman"))
        rows.append(r)
    st = pd.DataFrame(rows).set_index("task").join(task_info, how="left")
    st["q_mwu"] = multipletests(st["p_mwu"], method="fdr_bh")[1]
    st["q_arm_adj"] = multipletests(st["p_arm_adj"], method="fdr_bh")[1]
    st["hit"] = (st["q_mwu"] < args.fdr)
    st["hit_adj"] = (st["q_arm_adj"] < args.fdr)
    st["nominal"] = (st["p_mwu"] < 0.05) & (st["cohens_d"].abs() >= 0.3)  # uncorrected
    st["fdr_family"] = f"BH over {len(st)} tasks"
    st.sort_values("p_mwu").to_csv(out / "task_stats.csv")

    # system counts
    sys_col = "System"
    st[sys_col] = st[sys_col].fillna("Unknown").str.title()
    sysc = st.groupby(sys_col).agg(
        tested=("p_mwu", "size"),
        down_in_treated=("hit", lambda h: int((h & (st.loc[h.index, "cliffs_delta"] < 0)).sum())),
        up_in_treated=("hit", lambda h: int((h & (st.loc[h.index, "cliffs_delta"] > 0)).sum())),
        down_adj=("hit_adj", lambda h: int((h & (st.loc[h.index, "beta_arm_adj"] < 0)).sum())),
        up_adj=("hit_adj", lambda h: int((h & (st.loc[h.index, "beta_arm_adj"] > 0)).sum())),
        nominal_down=("nominal", lambda h: int((h & (st.loc[h.index, "cohens_d"] < 0)).sum())),
        nominal_up=("nominal", lambda h: int((h & (st.loc[h.index, "cohens_d"] > 0)).sum())))

    # label-permutation null for the system counts
    rng = np.random.default_rng(0)
    arms = pp["arm"].to_numpy()
    M = pp[st.index].to_numpy()
    null, null_nd, null_nu = [], [], []
    for _ in range(args.n_perm):
        perm = rng.permutation(arms)
        A, B = M[perm == "naive"], M[perm == "INNWOP"]
        p = mannwhitneyu(A, B, axis=0).pvalue
        q = multipletests(p, method="fdr_bh")[1]
        null.append(pd.Series(q < args.fdr, index=st.index).groupby(st[sys_col]).sum())
        d = (B.mean(0) - A.mean(0)) / (np.sqrt((A.var(0, ddof=1) + B.var(0, ddof=1)) / 2) + 1e-12)
        nom = (p < 0.05) & (np.abs(d) >= 0.3)
        null_nd.append(pd.Series(nom & (d < 0), index=st.index).groupby(st[sys_col]).sum())
        null_nu.append(pd.Series(nom & (d > 0), index=st.index).groupby(st[sys_col]).sum())
    null, null_nd, null_nu = pd.DataFrame(null), pd.DataFrame(null_nd), pd.DataFrame(null_nu)
    for col, nl in (("nominal_down", null_nd), ("nominal_up", null_nu)):
        sysc[f"{col}_null_median"] = nl.median().reindex(sysc.index)
        sysc[f"{col}_null_95pct"] = nl.quantile(0.95).reindex(sysc.index)
        sysc[f"{col}_p_perm"] = [(1 + (nl[s] >= sysc.loc[s, col]).sum()) / (1 + len(nl)) for s in sysc.index]
    tot = {c: int(sysc[c].sum()) for c in ("nominal_down", "nominal_up")}
    print(f"\nNominal call (p < 0.05 and |d| ≥ 0.3, uncorrected): {tot['nominal_down']} lower / "
          f"{tot['nominal_up']} higher in treated; null 95th pct of the total "
          f"{null_nd.sum(axis=1).quantile(.95):.0f} / {null_nu.sum(axis=1).quantile(.95):.0f}")
    sysc["hits"] = sysc["down_in_treated"] + sysc["up_in_treated"]
    sysc["null_median_hits"] = null.median().reindex(sysc.index)
    sysc["null_95pct_hits"] = null.quantile(0.95).reindex(sysc.index)
    sysc["p_perm"] = [(1 + (null[s] >= sysc.loc[s, "hits"]).sum()) / (1 + len(null)) for s in sysc.index]
    sysc.sort_values("hits", ascending=False).to_csv(out / "system_counts.csv")
    null.to_csv(out / "system_null.csv", index=False)

    print("\nBH-significant tasks:", int(st["hit"].sum()), "of", len(st),
          "| after histology + depth adjustment:", int(st["hit_adj"].sum()))
    print(sysc.round(3).to_string())

    s_ = sysc[sysc.hits > 0].sort_values("hits")
    fig, ax = plt.subplots(figsize=(4.2, 0.32 * max(4, len(s_)) + 1.2))
    y = np.arange(len(s_))
    ax.barh(y, -s_["down_in_treated"], color="#E08214", height=0.6, label="lower with Pembro + Lenva")
    ax.barh(y, s_["up_in_treated"], color="#2E6DB4", height=0.6, label="higher with Pembro + Lenva")
    for i, (sy, r) in enumerate(s_.iterrows()):
        ax.text(max(r.up_in_treated, 0) + 0.4, i, f"{int(r.hits)}/{int(r.tested)} · null {r.null_median_hits:.0f}",
                va="center", fontsize=6, color="#444")
    ax.set_yticks(y, s_.index, fontsize=7)
    ax.axvline(0, color="#333", lw=0.6)
    ax.set_xlabel(f"tasks at BH q < {args.fdr} (malignant cells, ≥ {args.min_cells} cells/patient)", fontsize=7)
    ax.legend(frameon=False, fontsize=6, loc="lower right")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(out / "fig_systems.pdf"); fig.savefig(out / "fig_systems.png", dpi=300)

    mt.write_h5ad(out / "metabolic_tasks.h5ad")
    json.dump({**vars(args), "n_samples": int(len(pp)), "arms": pp["arm"].value_counts().to_dict(),
               "sccellfie": getattr(sccellfie, "__version__", "?"),
               "smoothing_graph": ("kNN k=10 on X_scvi, built within each batch (stored scVI graph replaced)"
                                   if args.graph == "within" else
                                   "stored scVI kNN (k=20, across patients and arms), one pooled call"),
               "sccellfie_db": {"source": DB_URL, "md5": db_md5}},
              open(out / "run_parameters.json", "w"), indent=2, default=str)
    print("->", out)


if __name__ == "__main__":
    main()
