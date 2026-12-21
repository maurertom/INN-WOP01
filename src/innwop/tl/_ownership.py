"""Which compartment carries a gene's expression in the tumor (from the pseudobulk of every compartment)."""

from __future__ import annotations

import numpy as np
import pandas as pd


def ownership(pb, compartment: str, *, by: str = "unit", exclude=("Pooled",)) -> pd.DataFrame:
    """Share of each gene's expression (median CPM over samples) carried by `compartment`, among all of `pb`."""
    rows = ~pb.obs[by].isin(list(exclude)).to_numpy()
    X = np.asarray(pb.X[rows], dtype=float)
    cpm = X / np.maximum(X.sum(1, keepdims=True), 1) * 1e6     # an empty row stays at zero
    profile = pd.DataFrame(cpm, columns=pb.var_names).groupby(pb.obs[by].to_numpy()[rows]).median()
    share = profile.div(profile.sum(0).replace(0, np.nan), axis=1) * 100
    other = share.drop(index=[compartment])
    filled = other.fillna(-np.inf)
    return pd.DataFrame({"gene": pb.var_names,
                         "cpm": profile.loc[compartment].to_numpy(),
                         "share_pct": share.loc[compartment].to_numpy(),
                         "top_other": np.where(other.notna().any(axis=0), filled.idxmax(axis=0), None),
                         "top_other_share_pct": other.max(0).to_numpy(),
                         "rank": share.rank(ascending=False, axis=0).loc[compartment].to_numpy()})


def set_ownership(own: pd.DataFrame, net: pd.DataFrame, *, reference_genes) -> tuple[pd.DataFrame, float]:
    """Median ownership share of each set's members, and its ratio to the median share of `reference_genes`."""
    own = own.set_index("gene")
    ref = float(own.loc[own.index.isin(list(reference_genes)), "share_pct"].median())
    rows = []
    for label, members in net.groupby("source", sort=False)["target"]:
        m = members[members.isin(own.index)]
        s = own.loc[m, "share_pct"]
        rows.append({"label": label, "n_owned_genes": len(m),
                     "own_pct": float(s.median()) if len(m) else np.nan,
                     "own_ratio": float(s.median() / ref) if len(m) else np.nan,
                     "own_rank": float(own.loc[m, "rank"].median()) if len(m) else np.nan})
    return pd.DataFrame(rows), ref
