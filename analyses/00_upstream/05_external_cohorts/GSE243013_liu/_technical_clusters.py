"""GSE243013 neutrophils: re-embedding, clustering and removal of technical clusters."""
from __future__ import annotations

import os
import re
from pathlib import Path

import anndata as ad
import harmonypy
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

DATA_DIR = os.environ["INNWOP_DATA_DIR"]

ATLAS = Path(DATA_DIR + "/INNWOP/GSE243013/GSE243013_immune.h5ad")
CLEAN_OUT = Path(DATA_DIR + "/INNWOP/GSE243013/GSE243013_neutrophils_clean.h5ad")
RESP_ORDER = ["non-MPR", "MPR", "pCR"]
NEU_STATE, SEED = "Neu_FCGR3B", 0

atlas = ad.read_h5ad(ATLAS, backed="r")
obs_all = atlas.obs

neu = atlas[(obs_all.sub_cell_type == NEU_STATE).to_numpy()].to_memory()
neu.X = sp.csr_matrix(neu.X)
neu.obs["response"] = pd.Categorical(neu.obs.pathological_response, categories=RESP_ORDER, ordered=True)

sc.pp.filter_genes(neu, min_cells=3)
counts, gene_names = neu.X.copy(), neu.var_names.copy()
sc.pp.normalize_total(neu, target_sum=1e4)
sc.pp.log1p(neu)
neu.raw = neu
sc.pp.highly_variable_genes(neu, n_top_genes=2000)
neu = neu[:, neu.var.highly_variable].copy()
sc.pp.scale(neu, max_value=10)
sc.tl.pca(neu, n_comps=30, svd_solver="arpack", random_state=SEED)

sc.pp.neighbors(neu, n_neighbors=15, n_pcs=30, key_added="uncorr", random_state=SEED)
sc.tl.umap(neu, neighbors_key="uncorr", random_state=SEED)
neu.obsm["X_umap_uncorrected"] = neu.obsm["X_umap"].copy()
sc.tl.leiden(neu, resolution=0.5, key_added="leiden_uncorr", neighbors_key="uncorr",
             flavor="igraph", n_iterations=2, random_state=SEED)

# Harmony on the patient
ho = harmonypy.run_harmony(neu.obsm["X_pca"], neu.obs, ["sampleID"], max_iter_harmony=20)
Z = np.asarray(ho.Z_corr)
if Z.shape[0] != neu.n_obs:
    Z = Z.T
neu.obsm["X_pca_harmony"] = Z.astype(np.float32)
sc.pp.neighbors(neu, n_neighbors=15, n_pcs=30, use_rep="X_pca_harmony", random_state=SEED)
sc.tl.umap(neu, random_state=SEED)
neu.obsm["X_umap_harmony"] = neu.obsm["X_umap"].copy()
sc.tl.leiden(neu, resolution=0.5, key_added="leiden", flavor="igraph", n_iterations=2, random_state=SEED)
sc.tl.rank_genes_groups(neu, "leiden", method="wilcoxon", use_raw=True)

RULES = {
    "QC · ribosomal": r"^RP[LS]\d|^RPLP|^EEF1A",
    "QC · mitochondrial": r"^MT-",
    "QC · metallothionein": r"^MT[12][A-Z]",
    "doublet · immunoglobulin": r"^IG[HKL][VJC]|^IGKC|^JCHAIN",
    "ambient · airway": r"^SFTP|^SCGB",
    "artefact · heat-shock": r"^HSP|^DNAJ",
}
technical = []
for c in neu.obs.leiden.cat.categories:
    top = sc.get.rank_genes_groups_df(neu, group=c).names.head(15).tolist()
    hits = {k: sum(bool(re.search(v, g)) for g in top) for k, v in RULES.items()}
    if max(hits.values()) >= 4:
        technical.append(c)
neu.obs["is_technical"] = neu.obs.leiden.isin(technical).to_numpy()

clean = neu.raw.to_adata()
clean.obs = neu.obs.copy()
clean.layers["counts"] = counts
clean.obsm["X_umap"] = neu.obsm["X_umap_harmony"]
clean.obsm["X_umap_uncorrected"] = neu.obsm["X_umap_uncorrected"]
clean.obsm["X_pca_harmony"] = neu.obsm["X_pca_harmony"]
clean = clean[~clean.obs.is_technical].copy()
clean.obs["leiden"] = clean.obs.leiden.cat.remove_unused_categories()
clean.write_h5ad(CLEAN_OUT, compression="gzip")
