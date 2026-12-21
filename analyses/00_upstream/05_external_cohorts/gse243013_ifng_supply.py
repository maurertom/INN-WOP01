"""IFNG counts of T and NK cells per GSE243013 patient and the state of every neutrophil, for 50_neutrophil_pdl1_ifng/25."""
from __future__ import annotations

import os
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem

DATA_DIR = os.environ["INNWOP_DATA_DIR"]

IMMUNE = Path(DATA_DIR + "/INNWOP/GSE243013/GSE243013_immune.h5ad")
LIU_ALL = Path(DATA_DIR + "/INNWOP/GSE243013/GSE243013_neutrophils.h5ad")
RECLUSTERED = Path(DATA_DIR + "/INNWOP/GSE243013/GSE243013_neutrophils_reclustered.h5ad")
OUT = Path(DATA_DIR + "/precomputed/50_neutrophil_pdl1_ifng")
PRODUCERS = ["CD4T", "CD8T", "NK"]
BLOCK = 200_000


def ifng_supply() -> None:
    with h5py.File(IMMUNE, "r") as f:
        obs = pd.DataFrame({c: read_elem(f["obs"][c]) for c in ["sampleID", "lineage", "total_counts"]})
        genes = pd.Index(read_elem(f["var"]).index.astype(str))
        col = genes.get_loc("IFNG")
        indptr = f["X/indptr"][:]
        ifng = np.zeros(len(obs))
        for s in range(0, len(obs), BLOCK):
            e = min(s + BLOCK, len(obs))
            lo, hi = int(indptr[s]), int(indptr[e])
            hit = np.flatnonzero(f["X/indices"][lo:hi] == col)
            if hit.size:
                rows = np.searchsorted(indptr, lo + hit, side="right") - 1
                ifng[rows] = f["X/data"][lo:hi][hit]
    producer = obs["lineage"].astype(str).isin(PRODUCERS).to_numpy()
    per = pd.DataFrame({"library": "GSE243013_" + obs["sampleID"].astype(str).to_numpy(),
                        "ifng_t_nk": np.where(producer, ifng, 0.0),
                        "library_size": obs["total_counts"].to_numpy(float)})
    out = per.groupby("library").agg(ifng_t_nk=("ifng_t_nk", "sum"), library_size=("library_size", "sum"),
                                     n_cells=("library", "size")).reset_index()
    out.to_csv(OUT / "gse243013_ifng_supply.csv", index=False)


def neutrophil_states() -> None:
    obs = ad.read_h5ad(LIU_ALL, backed="r").obs
    recl = ad.read_h5ad(RECLUSTERED, backed="r").obs["innwop_state"].astype(str)
    out = pd.DataFrame({"library": "GSE243013_" + obs["sampleID"].astype(str).to_numpy(),
                        "state": recl.reindex(obs.index).to_numpy()})
    out.to_parquet(OUT / "gse243013_neutrophil_states.parquet", index=False)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    ifng_supply()
    neutrophil_states()
