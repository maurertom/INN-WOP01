"""Reading the Xenium data: per-cell table, expression and pseudobulk sums, in row blocks of the CSR arrays."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .. import io

NICHES = ["TLS / Lymphocyte", "Plasma", "Endothelial–Stromal", "Adjacent Stromal", "Neutrophil Niche",
          "Epithelial–Stromal", "Epithelial–Myeloid", "Epithelial excluded"]
NEUTROPHIL_NICHE = "Neutrophil Niche"
TLS = "TLS / Lymphocyte"
CELL_TABLE = "30_spatial_niches/cell_table.parquet"
_LAYER = {"lognorm": "X", "X": "X", "counts": "layers/counts"}
_BLOCK = 200_000


def _object() -> Path:
    return io.xenium_file()


def cells(columns: list[str] | None = None) -> pd.DataFrame:
    """One row per cell in object order: section, patient, labels, niche, x, y (µm, per section)."""
    df = io.xenium_cells(columns)
    if "niche" in df:
        df["niche"] = pd.Categorical(df["niche"], categories=NICHES, ordered=True)
    return df


def cell_table(columns: list[str] | None = None, genes=(), layers=("ln", "ct")) -> pd.DataFrame:
    """The table of `01_cell_table.ipynb`: obs columns, `ln_<gene>` (log-normalized) and `ct_<gene>` (counts)."""
    cols = list(columns or ["cell_id", "section_id", "patient_id", "niche", "cell_type", "cell_type_fine",
                            "treatment_status", "response_coarse", "tissue_origin", "run", "transcript_counts", "x", "y"])
    cols += [f"{ly}_{g}" for g in genes for ly in layers]
    df = io.load_result(CELL_TABLE, columns=list(dict.fromkeys(cols)))
    if "niche" in df:
        df["niche"] = pd.Categorical(df["niche"], categories=NICHES, ordered=True)
    return df


def _cell_table_columns() -> set[str]:
    path = io.results_dir().joinpath(*CELL_TABLE.split("/"))
    if not path.exists():
        return set()
    import pyarrow.parquet as pq

    return set(pq.read_schema(path).names)


def _mask(cells, n: int) -> np.ndarray | None:
    if cells is None:
        return None
    m = np.asarray(cells)
    if m.dtype != bool:
        out = np.zeros(n, bool)
        out[m] = True
        m = out
    assert m.shape == (n,)
    return m


def expression(genes, *, layer: str = "lognorm", cells=None, cached: bool = True) -> pd.DataFrame:
    """Expression of a few genes, one column per gene, rows in the order of `cells()`; `layer` "lognorm" or "counts"."""
    genes = list(dict.fromkeys(genes))
    prefix = "ln_" if layer in ("lognorm", "X") else "ct_"
    have = _cell_table_columns() if cached else set()
    if genes and all(prefix + g in have for g in genes):
        df = io.load_result(CELL_TABLE, columns=[prefix + g for g in genes])
        df.columns = genes
        m = _mask(cells, len(df))
        return df if m is None else df[m].reset_index(drop=True)
    return _stream_genes(genes, layer=layer, cells=cells)


def _stream_genes(genes, *, layer: str, cells=None) -> pd.DataFrame:
    import h5py

    with h5py.File(_object(), "r") as f:
        var = f["var"][f["var"].attrs["_index"]][:].astype(str)
        pos = {g: i for i, g in enumerate(var)}
        missing = [g for g in genes if g not in pos]
        if missing:
            raise KeyError(f"not on the Xenium panel: {missing}")
        grp = f[_LAYER[layer]]
        indptr = grp["indptr"][:].astype(np.int64)
        n_obs = len(indptr) - 1
        keep = _mask(cells, n_obs)
        row_pos = np.arange(n_obs) if keep is None else np.cumsum(keep) - 1
        n_out = n_obs if keep is None else int(keep.sum())
        # output column per panel gene, -1 if not asked for
        col = np.full(len(var), -1, np.int32)
        col[[pos[g] for g in genes]] = np.arange(len(genes))
        out = np.zeros((n_out, len(genes)), np.float32)
        for start in range(0, n_obs, _BLOCK):
            stop = min(start + _BLOCK, n_obs)
            lo, hi = indptr[start], indptr[stop]
            if hi == lo or (keep is not None and not keep[start:stop].any()):
                continue
            idx = grp["indices"][lo:hi]
            sel = col[idx] >= 0
            if not sel.any():
                continue
            rows = np.repeat(np.arange(start, stop), np.diff(indptr[start:stop + 1]))[sel]
            vals = grp["data"][lo:hi][sel]
            j = col[idx[sel]]
            if keep is not None:
                ok = keep[rows]
                rows, vals, j = rows[ok], vals[ok], j[ok]
            out[row_pos[rows], j] = vals
    return pd.DataFrame(out, columns=genes)


def subset(cells_mask, *, obs: pd.DataFrame | None = None):
    """All 5,090 genes for some cells, as an AnnData (X log-normalized, layers["counts"])."""
    import anndata as ad
    import h5py
    from scipy import sparse

    with h5py.File(_object(), "r") as f:
        var = f["var"][f["var"].attrs["_index"]][:].astype(str)
        n_obs = int(f["X"].attrs["shape"][0])
        keep = _mask(cells_mask, n_obs)
        mats = {}
        for name, path in (("X", "X"), ("counts", "layers/counts")):
            grp = f[path]
            indptr = grp["indptr"][:].astype(np.int64)
            data, indices, nnz = [], [], []
            for start in range(0, n_obs, _BLOCK):
                stop = min(start + _BLOCK, n_obs)
                k = keep[start:stop]
                if not k.any():
                    continue
                lo, hi = indptr[start], indptr[stop]
                per_row = np.diff(indptr[start:stop + 1])
                sel = np.repeat(k, per_row)
                indices.append(grp["indices"][lo:hi][sel])
                data.append(grp["data"][lo:hi][sel])
                nnz.append(per_row[k])
            ptr = np.concatenate([[0], np.cumsum(np.concatenate(nnz))])
            mats[name] = sparse.csr_matrix((np.concatenate(data), np.concatenate(indices), ptr),
                                           shape=(int(keep.sum()), len(var)))
    if obs is None:
        obs = cells()[keep].reset_index(drop=True)
    obs = obs.copy()
    obs.index = obs["cell_id"].astype(str) if "cell_id" in obs else obs.index.astype(str)
    return ad.AnnData(mats["X"], obs=obs, var=pd.DataFrame(index=var), layers={"counts": mats["counts"]})


def pseudobulk(groups, *, layer: str = "counts"):
    """Sum every gene over groups of cells (one label per cell, in `cells()` order); `var["n_cells_detected"]` per cell."""
    import anndata as ad
    import h5py
    from scipy import sparse

    labels = pd.Series(np.asarray(groups, dtype=object))
    codes, uniq = pd.factorize(labels, sort=True)
    with h5py.File(_object(), "r") as f:
        var = f["var"][f["var"].attrs["_index"]][:].astype(str)
        grp = f[_LAYER[layer]]
        indptr = grp["indptr"][:].astype(np.int64)
        n_obs, n_var = len(indptr) - 1, len(var)
        assert len(codes) == n_obs, "one label per cell of the object"
        sums = np.zeros((len(uniq), n_var))
        detected = np.zeros(n_var, np.int64)
        for start in range(0, n_obs, _BLOCK):
            stop = min(start + _BLOCK, n_obs)
            lo, hi = indptr[start], indptr[stop]
            c = codes[start:stop]
            ok = c >= 0
            if hi == lo or not ok.any():
                continue
            block = sparse.csr_matrix((grp["data"][lo:hi], grp["indices"][lo:hi], indptr[start:stop + 1] - lo),
                                      shape=(stop - start, n_var))
            ind = sparse.csr_matrix((np.ones(ok.sum()), (c[ok], np.flatnonzero(ok))), shape=(len(uniq), stop - start))
            sums += (ind @ block).toarray()
            detected += np.bincount(block[ok].indices, minlength=n_var)
    obs = pd.DataFrame({"n_cells": np.bincount(codes[codes >= 0], minlength=len(uniq))},
                       index=pd.Index(uniq.astype(str), name="group"))
    return ad.AnnData(sums, obs=obs, var=pd.DataFrame({"n_cells_detected": detected}, index=var))
