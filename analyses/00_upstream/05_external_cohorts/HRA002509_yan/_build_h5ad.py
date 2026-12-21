"""Build the Yan et al. Nat Genet 2025 cohort (HRA002509) as .h5ad from the export of `_export_rds.R`."""
from __future__ import annotations

import os
import shutil
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

DATA_DIR = os.environ["INNWOP_DATA_DIR"]

ROOT = Path(DATA_DIR + "/INNWOP/HRA002509")
EXP = ROOT / "export"
OUT = ROOT / "HRA002509_all.h5ad"
NEU_OUT = ROOT / "HRA002509_neutrophils.h5ad"

N_GENES, N_CELLS, NNZ = 31_272, 232_080, 332_447_819
N_NEUTROPHILS = 2_771
NUMERIC = ["nCount_RNA", "nFeature_RNA", "percent.mt", "percent.rb", "housekeeping_score",
           "S.Score", "G2M.Score"]
# category orders; anything not listed is sorted
ORDERS = {
    "Timepoint": ["Pre-biopsy", "Post-surgery"],
    "PathRes": ["NMPR", "MPR", "pCR"],
    "Group": ["PreNMPR", "PreMPR", "PostNMPR", "PostMPR"],
    "Match": ["Yes", "No"],
    "Platform": ["BD", "Singleron"],
    "PathType": ["LUAD", "LUSC"],
}


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def read_manifest() -> dict[str, str]:
    m = pd.read_csv(EXP / "manifest.csv", dtype=str)
    return dict(zip(m["item"], m["value"]))


def load_counts() -> sp.csr_matrix:
    """The R dgCMatrix slots read as a cells x genes CSR."""
    i = np.fromfile(EXP / "counts_i.int32", dtype="<i4")
    p = np.fromfile(EXP / "counts_p.int32", dtype="<i4")
    x = np.fromfile(EXP / "counts_x.int32", dtype="<i4")
    assert len(i) == len(x) == NNZ, (len(i), len(x))
    assert len(p) == N_CELLS + 1 and p[0] == 0 and p[-1] == NNZ
    assert i.min() >= 0 and i.max() < N_GENES and x.min() >= 1
    X = sp.csr_matrix((x.astype(np.float32), i, p), shape=(N_CELLS, N_GENES))
    assert X.has_sorted_indices
    log(f"counts CSR {X.shape[0]:,} x {X.shape[1]:,}, nnz {X.nnz:,}, max {x.max()}")
    return X


def lognorm(counts: sp.csr_matrix, check: pd.DataFrame) -> sp.csr_matrix:
    """Seurat LogNormalize: log1p(count / library size * 1e4), natural log."""
    lib = np.asarray(counts.sum(axis=1), dtype=np.float64).ravel()
    vals = np.log1p(counts.data.astype(np.float64)
                    / np.repeat(lib, np.diff(counts.indptr)) * 1e4)
    rows = np.repeat(np.arange(N_CELLS), np.diff(counts.indptr))
    s1 = np.bincount(rows, weights=vals, minlength=N_CELLS)
    s2 = np.bincount(rows, weights=vals ** 2, minlength=N_CELLS)
    r1 = np.abs(s1 - check["data_sum"].to_numpy()) / check["data_sum"].to_numpy()
    r2 = np.abs(s2 - check["data_sumsq"].to_numpy()) / check["data_sumsq"].to_numpy()
    log(f"X vs R `data`, all {N_CELLS:,} cells: max rel. diff sum {r1.max():.2e}, "
        f"sum of squares {r2.max():.2e}")
    assert r1.max() < 1e-6 and r2.max() < 1e-6, "recomputed X does not match R's data slot"
    X = sp.csr_matrix((vals.astype(np.float32), counts.indices.copy(), counts.indptr.copy()),
                      shape=counts.shape)
    f1 = np.asarray(X.sum(axis=1), dtype=np.float64).ravel()
    assert (np.abs(f1 - check["data_sum"].to_numpy()) / check["data_sum"].to_numpy()).max() < 1e-5
    return X


def build_obs(barcodes: np.ndarray) -> pd.DataFrame:
    obs = pd.read_csv(EXP / "obs.csv", dtype=str, keep_default_na=False)
    assert (obs["cell_id"].to_numpy() == barcodes).all(), "obs order != barcode order"
    obs = obs.set_index("cell_id")
    obs.index.name = None

    for c in NUMERIC:
        obs[c] = pd.to_numeric(obs[c], errors="raise")
    for c in ["nCount_RNA", "nFeature_RNA", "housekeeping_score"]:
        assert (obs[c] == obs[c].round()).all()
        obs[c] = obs[c].astype(np.int64)

    lev = pd.read_csv(EXP / "obs_factor_levels.csv", dtype=str)
    for c, g in lev.groupby("column", sort=False):
        levels = g.sort_values("order", key=lambda s: s.astype(int))["level"].tolist()
        assert set(obs[c]) <= set(levels), c
        obs[c] = pd.Categorical(obs[c], categories=levels)
    for c in obs.columns:
        if obs[c].dtype == object:
            cats = ORDERS.get(c, sorted(obs[c].unique()))
            assert set(obs[c]) == set(cats), (c, set(obs[c]) ^ set(cats))
            obs[c] = pd.Categorical(obs[c], categories=cats)

    pre = obs["Timepoint"].eq("Pre-biopsy").to_numpy()
    resp = obs["PathRes"].isin(["pCR", "MPR"]).to_numpy()
    obs["library"] = obs["Sample"]
    obs["patient_label"] = obs["Patient"]
    obs["timepoint"] = pd.Categorical(np.where(pre, "pre", "post"), categories=["pre", "post"])
    obs["specimen"] = pd.Categorical(np.where(pre, "biopsy", "resection"),
                                     categories=["biopsy", "resection"])
    batch = obs["Patient"].astype(str) + "_" + obs["timepoint"].astype(str)
    batch_order = [f"{p}_{t}" for p in sorted(obs["Patient"].unique()) for t in ("pre", "post")
                   if f"{p}_{t}" in set(batch)]
    obs["batch"] = pd.Categorical(batch, categories=batch_order)
    obs["response_coarse"] = pd.Categorical(np.where(resp, "MPR", "nonMPR"),
                                            categories=["nonMPR", "MPR"])
    obs["response_fine"] = obs["PathRes"]
    obs["group_paper"] = pd.Categorical(
        np.where(pre, "Pre", "Post") + np.where(resp, "R", "NR"),
        categories=["PreR", "PreNR", "PostR", "PostNR"])
    obs["residual_pct"] = pd.to_numeric(obs["Residual"].astype(str)).astype(float)
    obs["paired"] = obs["Match"].eq("Yes").to_numpy()
    obs["platform"] = obs["Platform"]
    obs["cohort"] = pd.Categorical(["Yan2025"] * len(obs))

    assert obs.loc[obs.PathRes.eq("pCR"), "residual_pct"].eq(0).all()
    assert obs.loc[obs.PathRes.eq("MPR"), "residual_pct"].le(10).all()
    assert obs.loc[obs.PathRes.eq("NMPR"), "residual_pct"].gt(10).all()
    assert obs["batch"].nunique() == 26 and obs["library"].nunique() == 27
    return obs


def check_tallies(obs: pd.DataFrame) -> None:
    tab = pd.read_csv(EXP / "check_tables.csv", dtype={"value": str})
    for c, g in tab.groupby("column"):
        want = dict(zip(g["value"], g["n"]))
        got = obs[c].astype(str).value_counts().to_dict()
        got = {k: v for k, v in got.items() if v > 0}
        assert got == want, f"{c}: tallies differ from R"
    assert (obs["lineage"] == "Neutrophil").sum() == N_NEUTROPHILS
    log(f"obs tallies == R for {tab['column'].nunique()} columns "
        f"({N_NEUTROPHILS:,} neutrophils, 27 libraries, 26 patient-timepoints)")


def build(force: bool = False) -> Path:
    if OUT.exists() and NEU_OUT.exists() and not force:
        log(f"{OUT.name} already built ({OUT.stat().st_size/1e9:.1f} GB) -- skipping")
        return OUT
    log("Yan 2025 (HRA002509) to h5ad")
    man = read_manifest()
    assert int(man["n_genes"]) == N_GENES and int(man["n_cells"]) == N_CELLS
    assert int(man["nnz"]) == NNZ

    genes = np.array((EXP / "features.txt").read_text().splitlines())
    barcodes = np.array((EXP / "barcodes.txt").read_text().splitlines())
    assert genes.shape == (N_GENES,) and len(set(genes)) == N_GENES
    assert barcodes.shape == (N_CELLS,) and len(set(barcodes)) == N_CELLS

    counts = load_counts()
    assert int(counts.sum(dtype=np.float64)) == int(man["sum_counts"])
    check = pd.read_csv(EXP / "check_data_colsums.csv")
    assert (check["cell_id"].to_numpy() == barcodes).all()

    obs = build_obs(barcodes)
    rs = np.asarray(counts.sum(axis=1), dtype=np.float64).ravel()
    assert (rs == obs["nCount_RNA"].to_numpy()).all(), "counts row sums != nCount_RNA"
    assert (rs == check["counts_sum"].to_numpy()).all()
    assert (np.diff(counts.indptr) == obs["nFeature_RNA"].to_numpy()).all(), "nnz/row != nFeature_RNA"
    log("counts row sums == nCount_RNA and nnz per cell == nFeature_RNA, every cell")
    check_tallies(obs)

    X = lognorm(counts, check)

    hv = set((EXP / "var_features.txt").read_text().splitlines())
    mf = pd.read_csv(EXP / "meta_features.csv").set_index("gene")
    assert (mf.index.to_numpy() == genes).all()
    var = mf.rename(columns=lambda c: c.replace(".", "_"))
    var.index.name = None
    var["highly_variable"] = var.index.isin(hv)
    assert var["highly_variable"].sum() == len(hv) == 2927

    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.layers["counts"] = counts
    for r, key in [("umap", "X_umap"), ("tsne", "X_tsne"), ("pca", "X_pca"),
                   ("harmony", "X_harmony")]:
        e = pd.read_csv(EXP / f"emb_{r}.csv").to_numpy(dtype=np.float32)
        assert e.shape[0] == N_CELLS and not np.isnan(e).any(), r
        adata.obsm[key] = e
    adata.uns["source"] = {
        "accession": "GSA-human HRA002509 (raw); Zenodo 13901289 (processed)",
        "citation": ("Yan Y, Sun D, Hu J, Chen Y et al. Multi-omic profiling highlights factors "
                     "associated with resistance to immuno-chemotherapy in non-small-cell lung "
                     "cancer. Nat Genet 2025;57:126-139. doi 10.1038/s41588-024-01998-y"),
        "rds": f"{man['rds_path']} (md5 {man['rds_md5']}, {int(man['rds_bytes']):,} bytes)",
        "converted_with": (f"{man['R_version']}, SeuratObject {man['SeuratObject_version']}, "
                           f"Seurat object version {man['seurat_object_version']}; "
                           "HRA002509_yan/_export_rds.R + _build_h5ad.py"),
        "X": ("log1p(count / library size * 1e4), recomputed from counts; equals the Seurat "
              "`data` slot for every cell (row sums and sums of squares, rel. diff < 1e-6)"),
        "layers_counts": "integer UMI counts (float32), as in the Seurat `counts` slot",
        "obsm": ("X_umap / X_tsne / X_pca / X_harmony are the PUBLISHED embeddings (Harmony on "
                 "platform, 20 PCs) -- not recomputed"),
        "design": ("Neoadjuvant anti-PD-1 + platinum chemotherapy (5 different anti-PD-1 "
                   "antibodies, column Drug). 19 patients; 7 have a pre-treatment BIOPSY and a "
                   "post-treatment RESECTION (Match == Yes), 12 a resection only. No "
                   "treatment-naive resections. Responders (response_coarse == 'MPR') are "
                   "pCR + MPR."),
        "units": ("batch = patient x timepoint (26) is the analysis unit; library = sequencing "
                  "library (27: P01's resection was sequenced on BD and on Singleron)."),
        "qc_by_authors": ("cells with < 400 genes, > 25 % mitochondrial or > 25 % ribosomal "
                          "UMIs, or housekeeping (ACTB+GAPDH+MALAT1) < 1 were removed before "
                          "deposit; low-RNA neutrophils are under-represented"),
    }

    log(f"writing {OUT} ...")
    t0 = time.time()
    adata.write_h5ad(OUT, compression="gzip")
    log(f"wrote {OUT.stat().st_size/1e9:.2f} GB in {(time.time()-t0)/60:.1f} min")

    neu = adata[adata.obs["lineage"] == "Neutrophil"].copy()
    neu.layers["log1p_norm"] = neu.X.copy()
    assert neu.n_obs == N_NEUTROPHILS
    neu.write_h5ad(NEU_OUT, compression="gzip")
    log(f"wrote {NEU_OUT} ({NEU_OUT.stat().st_size/1e6:.0f} MB) {neu.shape}")

    verify(adata)
    return OUT


def verify(ref: ad.AnnData) -> None:
    """Read the written object back and compare."""
    back = ad.read_h5ad(OUT, backed="r")
    assert back.shape == ref.shape
    assert back.obs.equals(ref.obs), "obs changed on the round trip"
    rng = np.random.default_rng(0)
    rows = np.sort(rng.choice(ref.n_obs, 500, replace=False))
    assert (abs(sp.csr_matrix(back.X[rows]) - ref.X[rows]).max() == 0)
    back.file.close()
    neu = ad.read_h5ad(NEU_OUT)
    assert neu.raw is None and set(neu.layers.keys()) - {None} >= {"counts", "log1p_norm"}
    assert neu.n_obs == N_NEUTROPHILS
    log("round trip ok (shape, obs, 500 random X rows, neutrophil object)")


if __name__ == "__main__":
    build(force="--force" in sys.argv)
    if EXP.exists():
        shutil.rmtree(EXP)
        log(f"removed the intermediate export {EXP}")
    sys.exit(0)
