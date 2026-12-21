"""Per-neutrophil tables of GSE243013 and HRA002509 (library, labels, library size, CD274 count) for Figure 6K."""
from __future__ import annotations

import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

DATA_DIR = os.environ["INNWOP_DATA_DIR"]

LIU_ALL = Path(DATA_DIR + "/INNWOP/GSE243013/GSE243013_neutrophils.h5ad")
LIU_CLEAN = Path(DATA_DIR + "/INNWOP/GSE243013/GSE243013_neutrophils_clean.h5ad")
YAN = Path(DATA_DIR + "/INNWOP/HRA002509/HRA002509_neutrophils.h5ad")
OUT = Path(DATA_DIR + "/precomputed/50_neutrophil_pdl1_ifng")

# HRA002509: UMIs of two or more genes of one set flag a cell as contaminated
CONTAMINATION = {"macrophage": ["C1QA", "C1QB", "APOE", "CD68", "CSF1R", "MS4A7"],
                 "T cell": ["CD3D", "CD3E", "TRAC", "CD2"],
                 "epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19"]}


def gse243013() -> None:
    a = ad.read_h5ad(LIU_ALL)
    clean = ad.read_h5ad(LIU_CLEAN, backed="r").obs_names
    out = pd.DataFrame({"library": "GSE243013_" + a.obs["sampleID"].astype(str).to_numpy(),
                        "pathological_response": a.obs["pathological_response"].astype(str).to_numpy(),
                        "received_antiPD1": a.obs["received_antiPD1"].astype(str).to_numpy(),
                        "n_counts": a.obs["total_counts"].to_numpy(float),
                        "CD274": np.asarray(a[:, "CD274"].layers["counts"].todense()).ravel(),
                        "technical": ~a.obs_names.isin(clean)})
    out.to_parquet(OUT / "gse243013_neutrophils.parquet", index=False)


def hra002509() -> None:
    a = ad.read_h5ad(YAN)
    C = a.layers["counts"].tocsc()
    hit = np.column_stack([np.asarray((C[:, [a.var_names.get_loc(g) for g in genes]] > 0).sum(1)).ravel() >= 2
                           for genes in CONTAMINATION.values()]).any(1)
    out = pd.DataFrame({"library": "HRA002509_" + a.obs["batch"].astype(str).to_numpy(),
                        "timepoint": a.obs["timepoint"].astype(str).to_numpy(),
                        "response_coarse": a.obs["response_coarse"].astype(str).to_numpy(),
                        "response_fine": a.obs["response_fine"].astype(str).to_numpy(),
                        "n_counts": a.obs["nCount_RNA"].to_numpy(float),
                        "CD274": np.asarray(C[:, a.var_names.get_loc("CD274")].todense()).ravel(),
                        "contaminated": hit})
    out.to_parquet(OUT / "hra002509_neutrophils.parquet", index=False)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    gse243013()
    hra002509()
