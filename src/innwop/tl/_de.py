"""DESeq2 on pseudobulk counts (pydeseq2), several models at once, and how far they agree."""

from __future__ import annotations

import numpy as np
import pandas as pd

from ._gene_sets import _decoupler
from ._pseudobulk import _mask, fit_order

RESULT_COLUMNS = ["gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "decile", "decile_pct"]


def abundance_deciles(res: pd.DataFrame, n_bins: int = 10) -> pd.DataFrame:
    """Add `decile` (of baseMean, ties broken by order) and `decile_pct`, the percentile of `stat` within it."""
    res = res.copy()
    res["decile"] = pd.qcut(res["baseMean"].rank(method="first"), n_bins, labels=False)
    res["decile_pct"] = res.groupby("decile")["stat"].rank(pct=True) * 100
    return res


def de_samples(pb, *, levels: dict[str, list[str]] | None = None, min_cells: int = 0,
               min_counts: int = 1000) -> np.ndarray:
    """The rows of a pseudobulk that `deseq2` fits with the same arguments (a boolean mask)."""
    keep = (pb.obs["n_cells"] >= min_cells).to_numpy() & (np.asarray(pb.X).sum(1) >= min_counts)
    for col, lv in (levels or {}).items():
        keep &= pb.obs[col].astype(str).isin(lv).to_numpy()
    return keep


def deseq2(pb, *, design: str, contrast, levels: dict[str, list[str]] | None = None, min_cells: int = 0,
           min_counts: int = 1000, min_per_group: int | dict[str, int] = 4, drop_genes=None,
           gene_filter: str = "by_expr", filter_group: str = "response_coarse", sample: str = "sample_id",
           n_cpus: int = 8) -> pd.DataFrame | None:
    """Wald test of one DESeq2 model on a pseudobulk; None when too few samples remain.
    Samples are fitted in `fit_order` (`order` in samples.csv), whatever the row order of `pb`."""
    import anndata as ad
    from pydeseq2.dds import DefaultInference, DeseqDataSet
    from pydeseq2.ds import DeseqStats

    if gene_filter not in ("by_expr", "total_count"):
        raise ValueError(f"gene_filter is 'by_expr' or 'total_count', not {gene_filter!r}")
    levels = levels or {}
    keep = de_samples(pb, levels=levels, min_cells=min_cells, min_counts=min_counts)
    obs, X = pb.obs[keep], np.asarray(pb.X)[keep]
    rank = {s: i for i, s in enumerate(fit_order(list(dict.fromkeys(obs[sample].astype(str)))))}
    by_order = np.argsort(obs[sample].astype(str).map(rank).to_numpy(), kind="stable")
    obs, X = obs.iloc[by_order], X[by_order]

    group = contrast[0] if isinstance(contrast, (list, tuple)) else filter_group
    n = obs[group].astype(str).value_counts()
    need = (min_per_group if isinstance(min_per_group, dict)
            else dict.fromkeys(levels.get(group, n.index), min_per_group))
    if any(n.get(g, 0) < k for g, k in need.items()):
        return None

    genes = pb.var_names
    if drop_genes is not None:
        cols = ~genes.isin(list(drop_genes))
        X, genes = X[:, cols], genes[cols]
    if gene_filter == "total_count":
        cols = X.sum(0) >= 15
        X, genes = X[:, cols], genes[cols]
    pdata = ad.AnnData(X=X.astype(np.float32), obs=obs.reset_index(drop=True).rename(index=str),
                       var=pd.DataFrame(index=genes))
    if gene_filter == "by_expr":
        pdata.obs[filter_group] = pdata.obs[filter_group].astype(str)
        _decoupler().pp.filter_by_expr(pdata, group=filter_group, min_count=10, min_total_count=15)
    for col, lv in levels.items():
        pdata.obs[col] = pd.Categorical(pdata.obs[col].astype(str), categories=lv)

    inference = DefaultInference(n_cpus=n_cpus)
    dds = DeseqDataSet(adata=pdata, design=design, refit_cooks=True, inference=inference, quiet=True)
    dds.deseq2()
    if isinstance(contrast, str):
        cols = list(dds.obsm["design_matrix"].columns)
        contrast = np.eye(len(cols))[cols.index(contrast)]
    st = DeseqStats(dds, contrast=contrast, inference=inference, quiet=True)
    st.summary()
    res = st.results_df.dropna(subset=["stat"]).rename_axis("gene").reset_index()
    return abundance_deciles(res)[RESULT_COLUMNS]


def fit_models(pb, models: dict[str, dict]) -> pd.DataFrame:
    """Fit several DESeq2 models (dicts of `deseq2` arguments plus `unit`, `rows`); one table with a `model` column."""
    out = []
    for name, spec in models.items():
        spec = dict(spec)
        rows = np.ones(pb.n_obs, bool)
        if "unit" in spec:
            rows &= (pb.obs["unit"] == spec.pop("unit")).to_numpy()
        if "rows" in spec:
            rows &= _mask(pb.obs, spec.pop("rows"))
        res = deseq2(pb[rows], **spec)
        if res is not None:
            out.append(res.assign(model=name))
    return pd.concat(out, ignore_index=True)[["model", *RESULT_COLUMNS]]


def model_concordance(de: pd.DataFrame, on: str = "stat", alpha: float = 0.05) -> pd.DataFrame:
    """Agreement of every pair of models on the genes both tested: correlations, sign agreement, shared hits."""
    wide = de.pivot_table(index="gene", columns="model", values=on)
    models = list(dict.fromkeys(de["model"]))
    rows = []
    for i, a in enumerate(models):
        for b in models[i + 1:]:
            w = wide[[a, b]].dropna()
            sa = set(de.loc[(de.model == a) & (de.padj < alpha), "gene"])
            sb = set(de.loc[(de.model == b) & (de.padj < alpha), "gene"])
            rows.append({"model_a": a, "model_b": b, "n_shared": len(w),
                         "pearson": w[a].corr(w[b]), "spearman": w[a].corr(w[b], method="spearman"),
                         "sign_agreement": float((np.sign(w[a]) == np.sign(w[b])).mean()),
                         "n_sig_a": len(sa), "n_sig_b": len(sb),
                         "jaccard_sig": len(sa & sb) / max(1, len(sa | sb))})
    return pd.DataFrame(rows)
