"""Pseudobulk counts and the per-sample table that goes with them."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse

from .. import io


def _mask(obs: pd.DataFrame, rule) -> np.ndarray:
    if isinstance(rule, str):
        return obs.eval(rule).to_numpy(bool)
    mask = np.asarray(rule, bool)
    if mask.shape != (len(obs),):
        raise ValueError(f"a unit mask has {mask.size} entries for {len(obs)} cells")
    return mask


def fit_order(names) -> list:
    """Sample ids in the fit order (`order` in samples.csv); names not listed there follow in their own order."""
    order = io.samples()["order"]
    return sorted(names, key=lambda s: order.get(s, np.inf))


def pseudobulk(adata, *, sample: str = "sample_id", units: dict, layer: str | None = "counts",
               block: int = 50_000):
    """Sum the counts of the cells of each unit (mask or query on obs) per sample.
    Rows: units in the order given, samples in `fit_order`."""
    import anndata as ad

    obs = adata.obs
    samples = pd.Categorical(obs[sample])
    samples = samples.reorder_categories(fit_order(list(samples.categories)))
    names = list(samples.categories)
    codes = samples.codes.astype(np.int64)
    n_s, unit_names = len(names), list(units)
    # a cell without a sample has code -1 and goes into no row
    masks = np.vstack([_mask(obs, units[u]) & (codes >= 0) for u in unit_names])

    # sparse indicator (unit x sample, cell): one product per block
    unit_idx, cell_idx = np.nonzero(masks)
    row_of = unit_idx * n_s + codes[cell_idx]
    n_rows = len(unit_names) * n_s
    mat = adata.layers[layer] if layer else adata.X
    sums = np.zeros((n_rows, adata.n_vars))
    cells = np.flatnonzero(masks.any(0))
    for start in range(0, cells.size, block):
        idx = cells[start:start + block]
        blk = mat[idx]
        blk = blk if sparse.issparse(blk) else sparse.csr_matrix(np.asarray(blk))
        pick = np.isin(cell_idx, idx)
        col = np.searchsorted(idx, cell_idx[pick])
        ind = sparse.csr_matrix((np.ones(col.size), (row_of[pick], col)), shape=(n_rows, idx.size))
        sums += (ind @ blk).toarray()

    n_cells = np.bincount(row_of, minlength=n_rows)
    keep = n_cells > 0
    counts = np.rint(sums[keep])
    assert np.array_equal(counts, sums[keep]), "the layer does not hold integer counts"
    meta = pd.DataFrame({"unit": np.repeat(unit_names, n_s)[keep], sample: np.tile(names, len(unit_names))[keep],
                         "n_cells": n_cells[keep], "n_counts": counts.sum(1).astype(np.int64)})
    meta.index = meta["unit"] + "|" + meta[sample]
    return ad.AnnData(X=counts.astype(np.int64), obs=meta, var=pd.DataFrame(index=adata.var_names.copy()))


def sample_table(obs: pd.DataFrame, *, sample: str = "sample_id", composition: str | None = None,
                 levels: list[str] | None = None, exclude=(),
                 keep=("patient_id", "treatment_status", "response_coarse", "histology",
                       "viable_tumor_cells_pct")) -> pd.DataFrame:
    """One row per sample: cell numbers and shares of each level of `composition`, median depth per cell, labels."""
    obs = obs.copy()
    obs[sample] = obs[sample].astype(str)
    by = obs.groupby(sample, observed=True)
    labels = [c for c in keep if c in obs.columns]
    if labels:
        assert (by[labels].nunique(dropna=False) <= 1).all().all(), "a label differs between cells of one sample"
    table = by[labels].first() if labels else pd.DataFrame(index=sorted(by.groups))
    depth = {"genes_per_cell": "n_genes_by_counts", "counts_per_cell": "total_counts", "pct_mt": "pct_counts_mt"}
    for name, col in depth.items():
        if col in obs.columns:
            table[name] = by[col].median()
    if composition is not None:
        n = pd.crosstab(obs[sample], obs[composition].astype(str))
        if levels is not None:
            n = n.reindex(columns=list(levels), fill_value=0)
        shown = n.drop(columns=[c for c in exclude if c in n.columns])
        table = table.join(shown.div(shown.sum(1), axis=0).add_prefix("frac_")).join(n.add_prefix("n_"))
    return table.rename_axis(sample).reset_index()
