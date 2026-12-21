"""Build the GSE243013 immune atlas (Liu et al., Cell 2025) and its neutrophil object from the GEO files."""
from __future__ import annotations

import logging
import os
import subprocess
import sys
import time
from pathlib import Path

import anndata as ad
import harmonypy
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

DATA_DIR = os.environ["INNWOP_DATA_DIR"]

RAW = Path(DATA_DIR + "/INNWOP/GSE243013/raw")
UMAP_DIR = Path(DATA_DIR + "/INNWOP/GSE243013/umap")
OUT = Path(DATA_DIR + "/INNWOP/GSE243013/GSE243013_immune.h5ad")
NEU_OUT = Path(DATA_DIR + "/INNWOP/GSE243013/GSE243013_neutrophils.h5ad")
NEU_STATE = "Neu_FCGR3B"          # the deposit's neutrophil label

N_CELLS, N_GENES, NNZ = 1_254_749, 31_831, 2_010_550_708
CHUNK = 40_000_000
LINEAGES = ["CD4T", "CD8T", "NK", "B", "myeloid"]


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


GEO_BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE243nnn/GSE243013/suppl"
GEO_FILES = {
    "GSE243013_genes.csv.gz": 0.1e6,
    "GSE243013_barcodes.csv.gz": 6.4e6,
    "GSE243013_NMF_all_group_5.csv.gz": 1.1e3,
    "GSE243013_NSCLC_immune_scRNA_metadata.csv.gz": 38.8e6,
    "GSE243013_UMAP_info.tar.gz": 20.6e6,
    "GSE243013_T_with_TCR_annotation.csv.gz": 15.2e6,
    "GSE243013_NSCLC_immune_scRNA_counts.mtx.gz": 6.6e9,
}


def download(force: bool = False) -> None:
    """Fetch the GEO supplementary files; resumes partial transfers."""
    RAW.mkdir(parents=True, exist_ok=True)
    for fname, approx in GEO_FILES.items():
        dest = RAW / fname
        if dest.exists() and not force and dest.stat().st_size > 0.9 * approx:
            log(f"  have {fname} ({dest.stat().st_size/1e6:,.0f} MB)")
            continue
        log(f"  downloading {fname} (~{approx/1e6:,.0f} MB) ...")
        subprocess.run(["curl", "-sS", "-L", "-C", "-", "--retry", "5",
                        "--retry-delay", "10", "--retry-all-errors",
                        "-o", str(dest), f"{GEO_BASE}/{fname}"], check=True)
        log(f"  got {fname} ({dest.stat().st_size/1e6:,.0f} MB)")

    if force or not all((UMAP_DIR / f"{l}_UMAP.csv").exists() for l in LINEAGES):
        UMAP_DIR.mkdir(parents=True, exist_ok=True)
        subprocess.run(["tar", "xzf", str(RAW / "GSE243013_UMAP_info.tar.gz"),
                        "-C", str(UMAP_DIR)], check=True)
        log(f"  extracted UMAP archive -> {UMAP_DIR}")


def load_axes():
    barcodes = pd.read_csv(RAW / "GSE243013_barcodes.csv.gz")["barcode"].to_numpy()
    genes = pd.read_csv(RAW / "GSE243013_genes.csv.gz")["geneSymbol"].to_numpy()
    meta = pd.read_csv(RAW / "GSE243013_NSCLC_immune_scRNA_metadata.csv.gz", low_memory=False)

    assert barcodes.shape == (N_CELLS,), barcodes.shape
    assert genes.shape == (N_GENES,), genes.shape
    assert len(meta) == N_CELLS
    assert (meta["cellID"].to_numpy() == barcodes).all(), "metadata order != barcode order"
    assert len(set(genes)) == N_GENES, "duplicate gene symbols"
    log(f"axes ok: {N_CELLS:,} cells x {N_GENES:,} genes, metadata aligned")
    return barcodes, genes, meta


def stream_matrix() -> sp.csr_matrix:
    """One streaming pass over the .mtx.gz into a CSR matrix."""
    path = RAW / "GSE243013_NSCLC_immune_scRNA_counts.mtx.gz"

    with subprocess.Popen(["gzip", "-dc", str(path)], stdout=subprocess.PIPE,
                          stderr=subprocess.DEVNULL) as hp:
        head = [hp.stdout.readline().decode() for _ in range(3)]
        hp.kill()
    dims = [int(x) for x in head[2].split()]
    assert dims == [N_CELLS, N_GENES, NNZ], f"unexpected mtx header {dims}"
    log(f"mtx header ok: {dims[0]:,} x {dims[1]:,}, nnz={dims[2]:,}")

    indices = np.empty(NNZ, dtype=np.int32)   # ~8.0 GB
    data = np.empty(NNZ, dtype=np.float32)    # ~8.0 GB
    row_counts = np.zeros(N_CELLS, dtype=np.int64)

    pos, last_row, t0 = 0, 0, time.time()
    proc = subprocess.Popen(["gzip", "-dc", str(path)], stdout=subprocess.PIPE,
                            stderr=subprocess.DEVNULL)
    reader = pd.read_csv(proc.stdout, sep=" ", header=None, skiprows=3, chunksize=CHUNK,
                         dtype={0: np.int32, 1: np.int32, 2: np.float32}, engine="c")
    for ch in reader:
        r = ch[0].to_numpy(); c = ch[1].to_numpy(); v = ch[2].to_numpy()
        n = len(r)
        assert r[0] >= last_row and np.all(np.diff(r) >= 0), "mtx is not row-major sorted"
        last_row = r[-1]
        indices[pos:pos + n] = c - 1                 # MatrixMarket is 1-based
        data[pos:pos + n] = v
        row_counts += np.bincount(r - 1, minlength=N_CELLS)
        pos += n
        if (pos // CHUNK) % 5 == 0:
            el = time.time() - t0
            log(f"  {pos/NNZ:6.1%}  {pos:>13,}/{NNZ:,}  {el/60:5.1f} min "
                f"(eta {el/max(pos,1)*(NNZ-pos)/60:5.1f} min)")
    proc.stdout.close(); proc.wait()

    assert pos == NNZ, f"read {pos:,} entries, header promised {NNZ:,}"
    assert indices.min() >= 0 and indices.max() < N_GENES

    indptr = np.zeros(N_CELLS + 1, dtype=np.int64)
    np.cumsum(row_counts, out=indptr[1:])
    assert indptr[-1] == NNZ

    X = sp.csr_matrix((data, indices, indptr), shape=(N_CELLS, N_GENES))
    log(f"CSR built in {(time.time()-t0)/60:.1f} min "
        f"(density {NNZ/(N_CELLS*N_GENES):.3%}, max count {data.max():.0f})")
    return X


def build_obs(meta: pd.DataFrame, barcodes: np.ndarray) -> tuple[pd.DataFrame, np.ndarray]:
    obs = meta.copy()

    coords = np.full((N_CELLS, 2), np.nan, dtype=np.float32)
    lineage = np.full(N_CELLS, "", dtype=object)
    row_of = pd.Series(np.arange(N_CELLS), index=barcodes)
    for lin in LINEAGES:
        u = pd.read_csv(UMAP_DIR / f"{lin}_UMAP.csv")
        idx = row_of.reindex(u["cellID"]).to_numpy()
        assert not np.isnan(idx).any(), f"{lin}: cellIDs absent from barcodes"
        idx = idx.astype(np.int64)
        assert np.isnan(coords[idx, 0]).all(), f"{lin}: cells already assigned (overlap)"
        coords[idx, 0] = u["UMAP1"].to_numpy()
        coords[idx, 1] = u["UMAP2"].to_numpy()
        lineage[idx] = lin
        log(f"  UMAP {lin:>7}: {len(u):>9,} cells")
    assert not np.isnan(coords).any(), "some cells have no published UMAP coordinate"
    obs["lineage"] = pd.Categorical(lineage, categories=LINEAGES)

    for c in ["cycles", "pathological_response", "radiological_response",
              "cancer_type", "gender", "smoking_history", "pre_treatment_staging"]:
        obs[c] = obs[c].astype(str).str.strip()
    obs = obs.replace({"unknowm": np.nan, "unknown": np.nan, "nan": np.nan, "": np.nan})

    resp = pd.Categorical(obs["pathological_response"], categories=["non-MPR", "MPR", "pCR"])
    obs["pathological_response"] = resp
    obs["responder"] = pd.Categorical(
        np.where(obs["pathological_response"].isna(), None,
                 np.where(resp.codes >= 1, "responder (MPR/pCR)", "non-responder (non-MPR)")),
        categories=["non-responder (non-MPR)", "responder (MPR/pCR)"])

    obs["pathological_response_rate"] = pd.to_numeric(
        obs["pathological_response_rate"], errors="coerce")

    obs["radiological_response"] = pd.Categorical(
        obs["radiological_response"].where(
            obs["radiological_response"].isin(["CR", "PR", "SD", "PD"])),
        categories=["PD", "SD", "PR", "CR"])

    obs["received_antiPD1"] = pd.Categorical(
        np.where(obs["anti-PD1_therapy"].isna(), None,
                 np.where(obs["anti-PD1_therapy"].eq("No"), "chemo only", "anti-PD1 + chemo")),
        categories=["chemo only", "anti-PD1 + chemo"])

    for c in ["sampleID", "major_cell_type", "sub_cell_type", "cancer_type", "gender",
              "smoking_history", "anti-PD1_therapy", "chemotherapy", "targeted_therapy",
              "cycles", "pre_treatment_staging"]:
        obs[c] = obs[c].astype("category")

    tcr = pd.read_csv(RAW / "GSE243013_T_with_TCR_annotation.csv.gz", low_memory=False)
    keep = ["TRA_cdr3", "TRB_cdr3", "clonotype", "expansion", "clonotype_number"]
    tcr = tcr.set_index("cellID")[keep]
    assert tcr.index.is_unique, "duplicate cellIDs in the TCR table"
    tcr = tcr.reindex(barcodes)
    for c in keep:
        obs[c] = tcr[c].to_numpy()
    obs["expansion"] = obs["expansion"].astype("category")
    obs["has_TCR"] = obs["TRB_cdr3"].notna() | obs["TRA_cdr3"].notna()
    log(f"  TCR merged: {int(obs['has_TCR'].sum()):,} cells with a chain")

    nmf = pd.read_csv(RAW / "GSE243013_NMF_all_group_5.csv.gz", index_col=0)
    obs["NMF_group"] = pd.Categorical(
        obs["sampleID"].astype(str).map(dict(zip(nmf["sampleID"], nmf["group"].astype(str)))),
        categories=[str(i) for i in range(1, 6)])

    obs.index = pd.Index(barcodes, name="cellID")
    obs = obs.drop(columns=["cellID"])
    return obs, coords


def build(force: bool = False) -> Path:
    """Build the .h5ad and return its path; skipped if it exists."""
    if OUT.exists() and not force:
        log(f"{OUT.name} already built ({OUT.stat().st_size/1e9:.1f} GB) -- skipping")
        return OUT
    log("GSE243013 to h5ad")
    barcodes, genes, meta = load_axes()
    obs, coords = build_obs(meta, barcodes)
    X = stream_matrix()

    var = pd.DataFrame(index=pd.Index(genes, name="geneSymbol"))
    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.obsm["X_umap_lineage"] = coords
    adata.uns["source"] = {
        "accession": "GSE243013",
        "citation": ("Liu Z, Yang Z, Wu J, Zhang W et al. Cell 2025;188(11):3081-3096.e19. "
                     "PMID 40147443. doi 10.1016/j.cell.2025.02.019"),
        "X": "raw UMI counts (float32), cells x genes, as deposited",
        "obsm_X_umap_lineage": ("PUBLISHED per-lineage UMAP coordinates. The five lineage "
                                "embeddings (CD4T/CD8T/NK/B/myeloid) are SEPARATE; there is no "
                                "global UMAP in the deposit. Always facet on obs['lineage'] -- "
                                "plotting all cells in one panel overlays five unrelated "
                                "coordinate systems."),
        "note": ("Immune compartment only (T/NK, B, myeloid). Post-neoadjuvant surgical "
                 "samples; every contrast is at-resection, none is baseline/predictive."),
    }

    log(f"writing {OUT} ...")
    t0 = time.time()
    adata.write_h5ad(OUT, compression=None)
    log(f"wrote {OUT.stat().st_size/1e9:.1f} GB in {(time.time()-t0)/60:.1f} min")
    log(str(adata))
    return OUT


def build_neutrophils(force: bool = False) -> Path:
    """Subset to neutrophils, re-embed with Harmony on the patient and cluster; skipped if the object exists."""
    if NEU_OUT.exists() and not force:
        log(f"{NEU_OUT.name} already built ({NEU_OUT.stat().st_size/1e6:.0f} MB) -- skipping")
        return NEU_OUT
    logging.getLogger("harmonypy").setLevel(logging.WARNING)

    adata = ad.read_h5ad(build(), backed="r")
    mask = (adata.obs["sub_cell_type"] == NEU_STATE).to_numpy()
    neu = adata[mask].to_memory()
    neu.X = sp.csr_matrix(neu.X)
    log(f"neutrophils: {neu.n_obs:,} cells, {neu.obs.sampleID.nunique()} patients")

    sc.pp.filter_genes(neu, min_cells=3)
    counts, genes = neu.X.copy(), neu.var_names.copy()
    sc.pp.normalize_total(neu, target_sum=1e4)
    sc.pp.log1p(neu)
    neu.raw = neu
    sc.pp.highly_variable_genes(neu, n_top_genes=2000)
    neu = neu[:, neu.var.highly_variable].copy()
    sc.pp.scale(neu, max_value=10)
    sc.tl.pca(neu, n_comps=30, svd_solver="arpack")

    sc.pp.neighbors(neu, n_neighbors=15, n_pcs=30, key_added="raw")
    sc.tl.umap(neu, neighbors_key="raw"); neu.obsm["X_umap_raw"] = neu.obsm["X_umap"].copy()

    ho = harmonypy.run_harmony(neu.obsm["X_pca"], neu.obs, ["sampleID"], max_iter_harmony=20)
    Z = np.asarray(ho.Z_corr)
    if Z.shape[0] != neu.n_obs:                   # harmonypy 2.0 returns (cells, PCs)
        Z = Z.T
    assert Z.shape == (neu.n_obs, neu.obsm["X_pca"].shape[1]), Z.shape
    neu.obsm["X_pca_harmony"] = Z.astype(np.float32)

    sc.pp.neighbors(neu, n_neighbors=15, n_pcs=30, use_rep="X_pca_harmony")
    sc.tl.umap(neu); neu.obsm["X_umap_harmony"] = neu.obsm["X_umap"].copy()
    sc.tl.leiden(neu, resolution=0.5, key_added="neu_cluster", flavor="igraph", n_iterations=2)
    sc.tl.rank_genes_groups(neu, "neu_cluster", method="wilcoxon", use_raw=True)

    out = neu.raw.to_adata()
    out.obs = neu.obs.copy()
    assert list(out.var_names) == list(genes)
    out.layers["counts"] = counts
    for k in ("X_umap_raw", "X_umap_harmony", "X_pca", "X_pca_harmony"):
        out.obsm[k] = neu.obsm[k]
    out.uns["rank_genes_groups"] = neu.uns["rank_genes_groups"]
    out.write_h5ad(NEU_OUT, compression="gzip")
    log(f"wrote {NEU_OUT} ({NEU_OUT.stat().st_size/1e6:.0f} MB) {out.shape}")
    return NEU_OUT


if __name__ == "__main__":
    download()
    build()
    build_neutrophils()
    sys.exit(0)
