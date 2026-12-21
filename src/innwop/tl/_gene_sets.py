"""Gene sets: the tables of the repository, the membership net, ULM scores and abundance-matched nulls."""

from __future__ import annotations

import warnings
import zlib

import numpy as np
import pandas as pd

from .. import io


def _decoupler():
    """decoupler, imported without the progress-bar warning it raises in a notebook without ipywidgets."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        import decoupler
    return decoupler


def gene_sets(name: str) -> pd.DataFrame:
    """A gene-set table of the repository, e.g. ``gene_sets("hallmark")`` (``tables/gene_sets/hallmark.csv``)."""
    return pd.read_csv(io.repo_root() / "tables" / "gene_sets" / f"{name}.csv")


def gene_set_net(panel: pd.DataFrame, resources: dict[str, pd.DataFrame], present) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Membership net of the sets of `panel`, restricted to `present`; also declared and present members per set."""
    present = set(present)
    rows, meta = [], []
    for r in panel.itertuples():
        res = resources[r.collection]
        sub = res[res.iloc[:, 0] == r.set].drop_duplicates("gene")
        weight = sub["weight"] if "weight" in sub else pd.Series(1.0, index=sub.index)
        keep = sub["gene"].isin(present)
        rows.append(pd.DataFrame({"source": r.label, "target": sub.loc[keep, "gene"].to_numpy(),
                                  "weight": weight[keep].astype(float).to_numpy()}))
        meta.append({"label": r.label, "n_declared": len(sub), "n_present": int(keep.sum())})
    net = pd.concat(rows, ignore_index=True).drop_duplicates(["source", "target"]).reset_index(drop=True)
    return net, pd.DataFrame(meta)


def score_sets(stat: pd.Series, net: pd.DataFrame, *, tmin: int = 5) -> pd.DataFrame:
    """ULM score (t value) of each set on a gene statistic, in one decoupler call: one BH family."""
    dc = _decoupler()
    es, padj = dc.mt.ulm(data=stat.rename("contrast").to_frame().T, net=net, tmin=tmin)
    size = net[net["target"].isin(stat.index)].groupby("source").size()
    dropped = set(size[size >= tmin].index) - set(es.columns)
    if dropped:
        raise ValueError(f"decoupler dropped sets that have enough genes: {sorted(dropped)}")
    return pd.DataFrame({"label": es.columns, "score": es.iloc[0].to_numpy(), "padj": padj.iloc[0].to_numpy()})


def score_matrix(data: pd.DataFrame, net: pd.DataFrame, *, tmin: int = 5) -> tuple[pd.DataFrame, pd.DataFrame]:
    """ULM scores and BH-adjusted p values of many rows of `data` (genes as columns); each row one BH family."""
    dc = _decoupler()
    return dc.mt.ulm(data=data, net=net, tmin=tmin)


def _draws(members, decile: pd.Series, by_decile: dict, rng, n_draws: int) -> list[np.ndarray]:
    need = decile.reindex(members).dropna().astype(int).value_counts().sort_index()
    pools = {d: pool[~np.isin(pool, members)] for d, pool in by_decile.items() if d in need.index}
    out = []
    for _ in range(n_draws):
        out.append(np.concatenate([rng.choice(pools[d], size=min(k, pools[d].size), replace=False)
                                   for d, k in need.items()]))
    return out


def matched_null(stat: pd.Series, base_mean: pd.Series, net: pd.DataFrame, *, n_draws: int = 2000,
                 n_bins: int = 10, seed: int = 0, statistic: str = "ulm", tmin: int = 5) -> pd.DataFrame:
    """Scores of random gene sets matched per baseMean decile to each set, never its own members.
    Each set has its own random stream, from `seed` and the set's name."""
    dc = _decoupler()
    decile = pd.qcut(base_mean.reindex(stat.index).rank(method="first"), n_bins, labels=False)
    by_decile = {d: g.index.to_numpy() for d, g in decile.groupby(decile)}
    data = stat.rename("contrast").to_frame().T
    out = []
    for label, members in net.groupby("source", sort=False)["target"]:
        # crc32: stable across processes, unlike hash()
        rng = np.random.default_rng([seed, zlib.crc32(label.encode())])
        draws = _draws(members.to_numpy(), decile, by_decile, rng, n_draws)
        if statistic == "mean":
            value = np.array([stat.loc[d].mean() for d in draws])
        else:
            names = np.repeat([f"draw{k}" for k in range(n_draws)], [d.size for d in draws])
            rand = pd.DataFrame({"source": names, "target": np.concatenate(draws), "weight": 1.0})
            es, _ = dc.mt.ulm(data=data, net=rand, tmin=tmin)
            value = es.iloc[0].reindex([f"draw{k}" for k in range(n_draws)]).to_numpy()
        out.append(pd.DataFrame({"label": label, "draw": np.arange(n_draws), "value": value}))
    return pd.concat(out, ignore_index=True)


def null_summary(draws: pd.DataFrame, observed: pd.Series) -> pd.DataFrame:
    """Where each observed score (indexed by set label) falls in its null: percentile, two-sided p, z."""
    rows = []
    for label, d in draws.groupby("label", sort=False)["value"]:
        d, x = d.dropna().to_numpy(), observed[label]
        pct = float((d < x).mean() * 100)
        mu, sd = float(d.mean()), float(d.std(ddof=1))
        rows.append({"label": label, "null_n": d.size, "null_median": float(np.median(d)),
                     "null_lo": float(np.percentile(d, 2.5)), "null_hi": float(np.percentile(d, 97.5)),
                     "null_pct": pct, "clears_null": pct <= 2.5 or pct >= 97.5,
                     "null_mean": mu, "null_sd": sd, "z_null": (x - mu) / sd if sd > 0 else np.nan,
                     "p_null": min((float((np.abs(d - mu) >= abs(x - mu)).sum()) + 1) / (d.size + 1), 1.0)})
    return pd.DataFrame(rows)
