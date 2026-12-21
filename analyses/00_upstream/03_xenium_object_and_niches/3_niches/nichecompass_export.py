"""Export of the NicheCompass result for the data bundle, to standard output.

    python nichecompass_export.py cells > nichecompass_cells.npz
    python nichecompass_export.py tables enriched_gps_per_named_niche.csv > nichecompass_tables.json
"""
import hashlib
import io
import json
import os
import sys

import h5py
import numpy as np
import pandas as pd

DATA_DIR = os.environ["INNWOP_DATA_DIR"]
RUN = "<run folder>"                        # the time-stamped folder written by run_nichecompass.py
ADATA_PATH = DATA_DIR + "/INNWOP_Xenium/results/nichecompass_production/" + RUN + "/model/adata_leiden.h5ad"
CLUSTER_KEY = "nichecompass_leiden_0.5"
BLOCK = 50_000


def categorical(group):
    """Values of an obs column stored as an AnnData categorical (codes + categories)."""
    cats = group["categories"].asstr()[:] if group["categories"].dtype.kind == "O" else group["categories"][:]
    codes = group["codes"][:]
    return np.asarray(cats).astype(str), codes


def cells(f):
    names = f["obs"]["obs_names"].asstr()[:]
    key = np.array([hashlib.blake2b(n.encode(), digest_size=8).hexdigest() for n in names], dtype="S16")
    cats, codes = categorical(f["obs"][CLUSTER_KEY])
    umap = np.asarray(f["obsm"]["X_umap"][:], dtype=np.float32)
    buf = io.BytesIO()
    np.savez_compressed(buf, cell_key=key, cluster=cats[codes].astype("U3"), umap=umap)
    sys.stdout.buffer.write(buf.getvalue())


def tables(f, gp_file):
    cats, codes = categorical(f["obs"][CLUSTER_KEY])
    k = len(cats)
    gps = pd.read_csv(gp_file)["gene_program"].drop_duplicates().tolist()
    active = list(f["uns"]["nichecompass_active_gp_names"].asstr()[:])
    idx = [active.index(g) for g in gps]
    latent = f["obsm"]["nichecompass_latent"]
    sums = np.zeros((k, len(gps)))
    for start in range(0, latent.shape[0], BLOCK):
        block = latent[start:start + BLOCK][:, idx]
        c = codes[start:start + BLOCK]
        for j in range(len(gps)):
            sums[:, j] += np.bincount(c, weights=block[:, j], minlength=k)
    n = np.bincount(codes, minlength=k)
    out = {"clusters": cats.tolist(), "n_cells": n.tolist(), "gene_programs": gps,
           "mean_activity": (sums / n[:, None]).tolist()}
    for col in ["cell_type", "response_coarse"]:
        vcats, vcodes = categorical(f["obs"][col])
        ct = pd.crosstab(cats[codes], np.where(vcodes >= 0, vcats[vcodes.clip(0)], "NaN"))
        out[f"counts_by_{col}"] = {"index": ct.index.tolist(), "columns": ct.columns.tolist(),
                                   "values": ct.to_numpy().tolist()}
    sys.stdout.write(json.dumps(out))


if __name__ == "__main__":
    with h5py.File(ADATA_PATH, "r") as f:
        if sys.argv[1] == "cells":
            cells(f)
        else:
            tables(f, sys.argv[2])
