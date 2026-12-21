"""GSE243013 neutrophils: re-embedding of the clean cells and the atlas neutrophil state of each cluster."""
from __future__ import annotations

import os
from pathlib import Path

import anndata as ad
import harmonypy
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

DATA_DIR = os.environ["INNWOP_DATA_DIR"]

CLEAN = Path(DATA_DIR + "/INNWOP/GSE243013/GSE243013_neutrophils_clean.h5ad")
RECLUST_OUT = Path(DATA_DIR + "/INNWOP/GSE243013/GSE243013_neutrophils_reclustered.h5ad")
SIGNATURES = Path(__file__).resolve().parents[4] / "tables/gene_sets/neutrophil_state_signatures.csv"
SEED = 0
RES = [0.3, 0.5, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5]

signatures = pd.read_csv(SIGNATURES)
INNWOP = {state: genes["gene"].tolist() for state, genes in signatures.groupby("state", sort=False)}

re_ad = ad.read_h5ad(CLEAN)
re_ad.X = sp.csr_matrix(re_ad.X)
re_ad.raw = re_ad
sc.pp.highly_variable_genes(re_ad, n_top_genes=2000)
sub_ = re_ad[:, re_ad.var.highly_variable].copy()
sc.pp.scale(sub_, max_value=10)
sc.tl.pca(sub_, n_comps=30, svd_solver="arpack", random_state=SEED)

_h2 = harmonypy.run_harmony(sub_.obsm["X_pca"], sub_.obs, ["sampleID"], max_iter_harmony=20)
Z2 = np.asarray(_h2.Z_corr)
if Z2.shape[0] != sub_.n_obs:
    Z2 = Z2.T
sub_.obsm["X_pca_harmony"] = Z2.astype(np.float32)
sc.pp.neighbors(sub_, n_neighbors=15, n_pcs=30, use_rep="X_pca_harmony", random_state=SEED)
sc.tl.umap(sub_, random_state=SEED)
re_ad.obsm["X_umap"] = sub_.obsm["X_umap"]
re_ad.obsm["X_pca_harmony"] = sub_.obsm["X_pca_harmony"]
for r_ in RES:
    sc.tl.leiden(sub_, resolution=r_, key_added=f"leiden_{r_}", flavor="igraph", n_iterations=2, random_state=SEED)
    re_ad.obs[f"leiden_{r_}"] = sub_.obs[f"leiden_{r_}"].values

# state genes detected in at least 1 % of the cells
for s_, gs in INNWOP.items():
    det_ = [g for g in gs if g in re_ad.var_names
            and float((np.asarray(re_ad[:, g].X.todense()).ravel() > 0).mean()) >= 0.01]
    if len(det_) >= 3:
        sc.tl.score_genes(re_ad, det_, score_name=f"v2_{s_}", random_state=SEED)
usable2 = [s_ for s_ in INNWOP if f"v2_{s_}" in re_ad.obs]

# lowest resolution with a TAN 1 cluster high in HLA-DRA and CD274 and all three TAN states
hla = np.asarray(re_ad[:, "HLA-DRA"].X.todense()).ravel()
cd274 = np.asarray(re_ad[:, "CD274"].X.todense()).ravel()
found_at = None
for r_ in RES:
    key = f"leiden_{r_}"
    S2 = re_ad.obs[[f"v2_{s_}" for s_ in usable2]].copy()
    S2.columns = usable2
    prof2 = S2.groupby(re_ad.obs[key].to_numpy(), observed=True).mean()
    best2 = ((prof2 - prof2.mean()) / prof2.std()).idxmax(axis=1)
    d = pd.DataFrame({"top_state": best2,
                      "hla": pd.Series(hla).groupby(re_ad.obs[key].to_numpy(), observed=True).mean(),
                      "cd274_pct": pd.Series(cd274 > 0).groupby(re_ad.obs[key].to_numpy(), observed=True).mean() * 100})
    tan1 = d[(d.top_state == "TAN 1") & (d.hla > np.median(d.hla)) & (d.cd274_pct > np.median(d.cd274_pct))]
    poles = {"TAN 1", "TAN Interferon", "TAN Angiogenic"} <= set(best2)
    if len(tan1) and poles:
        found_at = r_
        break

RES_FINAL = found_at if found_at is not None else 1.0
re_ad.obs["leiden"] = re_ad.obs[f"leiden_{RES_FINAL}"]
S2 = re_ad.obs[[f"v2_{s_}" for s_ in usable2]].copy()
S2.columns = usable2
prof2 = S2.groupby(re_ad.obs.leiden.to_numpy(), observed=True).mean()
Z2s = (prof2 - prof2.mean()) / prof2.std()
re_ad.obs["innwop_state"] = pd.Categorical(re_ad.obs.leiden.map(dict(zip(Z2s.index, Z2s.idxmax(axis=1)))))
print(f"resolution {RES_FINAL}: {re_ad.obs.leiden.nunique()} clusters")
print(re_ad.obs.innwop_state.value_counts().to_string())

re_ad.write_h5ad(RECLUST_OUT, compression="gzip")
