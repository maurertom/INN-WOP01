"""Geometry within a section: lymphoid aggregates, nearest-cell distances, neighborhoods, areas."""

from __future__ import annotations

import numpy as np
import pandas as pd


def aggregates(cells: pd.DataFrame, mask, *, eps: float = 30.0, min_samples: int = 10, min_cells: int = 200,
               by: str = "section_id") -> pd.DataFrame:
    """Lymphoid aggregates: DBSCAN clusters of the cells in `mask` per section; their cells with `aggregate_id`."""
    from sklearn.cluster import DBSCAN

    mask = np.asarray(mask, bool)
    out = []
    for sid, sub in cells[mask].groupby(by, observed=True, sort=True):
        if len(sub) < min_cells:
            continue
        lab = DBSCAN(eps=eps, min_samples=min_samples).fit_predict(sub[["x", "y"]].to_numpy())
        sizes = pd.Series(lab).value_counts()
        big = [k for k, v in sizes.items() if k >= 0 and v >= min_cells]
        if not big:
            continue
        keep = np.isin(lab, big)
        rec = sub[keep].copy()
        rec["aggregate_id"] = [f"{sid}:a{a}" for a in lab[keep]]
        out.append(rec)
    return pd.concat(out) if out else pd.DataFrame(columns=[*cells.columns, "aggregate_id"])


def distance_to(cells: pd.DataFrame, target_mask, *, source_mask=None, label: str | None = None,
                by: str = "section_id", min_targets: int = 1, min_sources: int = 1) -> pd.DataFrame:
    """Distance (µm) from each cell in `source_mask` to the nearest target cell of the same section."""
    from scipy.spatial import cKDTree

    target_mask = np.asarray(target_mask, bool)
    source_mask = np.ones(len(cells), bool) if source_mask is None else np.asarray(source_mask, bool)
    sid = cells[by].to_numpy()
    xy = cells[["x", "y"]].to_numpy(float)
    lab = cells[label].to_numpy() if label else None
    src_idx = np.flatnonzero(source_mask)
    dist = np.full(len(src_idx), np.nan)
    near = np.full(len(src_idx), None, dtype=object)
    pos = pd.Series(np.arange(len(src_idx)), index=src_idx)
    for s, rows in pd.Series(np.arange(len(cells))).groupby(sid, sort=False):
        rows = rows.to_numpy()
        t = rows[target_mask[rows]]
        q = rows[source_mask[rows]]
        if len(t) < min_targets or len(q) < min_sources or len(q) == 0:
            continue
        d, i = cKDTree(xy[t]).query(xy[q], k=1)
        dist[pos[q].to_numpy()] = d
        if lab is not None:
            near[pos[q].to_numpy()] = lab[t][i]
    out = pd.DataFrame({"distance": dist}, index=cells.index[src_idx])
    if label:
        out["nearest"] = near
    return out


def knn_composition(cells: pd.DataFrame, *, k: int = 10, label: str = "cell_type", by: str = "section_id",
                    source_mask=None) -> pd.DataFrame:
    """Share of each `label` among the k nearest other cells of the same section, per cell in `source_mask`."""
    from scipy.spatial import cKDTree

    source_mask = np.ones(len(cells), bool) if source_mask is None else np.asarray(source_mask, bool)
    levels = pd.Index(sorted(pd.unique(cells[label].astype(str))))
    code = levels.get_indexer(cells[label].astype(str))
    xy = cells[["x", "y"]].to_numpy(float)
    src_idx = np.flatnonzero(source_mask)
    out = np.zeros((len(src_idx), len(levels)))
    pos = pd.Series(np.arange(len(src_idx)), index=src_idx)
    for _, rows in pd.Series(np.arange(len(cells))).groupby(cells[by].to_numpy(), sort=False):
        rows = rows.to_numpy()
        q = rows[source_mask[rows]]
        if len(q) == 0 or len(rows) < 2:
            continue
        kk = min(k + 1, len(rows))      # the first neighbor is the cell itself
        _, nb = cKDTree(xy[rows]).query(xy[q], k=kk)
        nb_codes = code[rows[np.atleast_2d(nb)[:, 1:]]]
        p = pos[q].to_numpy()
        for j in range(nb_codes.shape[1]):
            np.add.at(out, (p, nb_codes[:, j]), 1.0)
    out /= np.maximum(out.sum(1, keepdims=True), 1)
    return pd.DataFrame(out, index=cells.index[src_idx], columns=levels)


def occupied_area(x, y, *, bin_um: float = 50.0) -> float:
    """Area (mm2) covered by a set of cells: the occupied `bin_um` grid squares."""
    ix = np.floor(np.asarray(x, float) / bin_um).astype(np.int64)
    iy = np.floor(np.asarray(y, float) / bin_um).astype(np.int64)
    return len(set(zip(ix.tolist(), iy.tolist()))) * bin_um ** 2 / 1e6
