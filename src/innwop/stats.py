"""Small statistics helpers; the unit of every test is the patient."""

from __future__ import annotations

import math

import numpy as np
import pandas as pd
from scipy import stats as _st
from statsmodels.stats.multitest import multipletests

# the three pairwise contrasts of the response figures, shortest span first
PAIRS = [("not treated", "nonMPR"), ("nonMPR", "MPR"), ("not treated", "MPR")]


def _bh_ranks(p):
    order = np.argsort(p)
    q = np.empty(len(p))
    q[order] = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)


_BH = {
    "statsmodels": lambda p: multipletests(p, method="fdr_bh")[1],
    "scipy": lambda p: _st.false_discovery_control(p, method="bh"),
    "ranks": _bh_ranks,
}


def bh(p, *, nan: str = "propagate", method: str = "statsmodels") -> np.ndarray:
    """Benjamini-Hochberg q values of the p values handed in, in that order; `nan`: propagate, omit or raise."""
    p = np.asarray(list(p), float)
    q = np.full(p.size, np.nan)
    missing = ~np.isfinite(p)
    if missing.any() and nan == "raise":
        raise ValueError("a p value is missing")
    if missing.any() and nan == "propagate":
        return q
    if (~missing).any():
        q[~missing] = _BH[method](p[~missing])
    return q


def mwu(a, b, alternative: str = "two-sided") -> float:
    """p value of the Mann-Whitney U test."""
    return float(_st.mannwhitneyu(np.asarray(a, float), np.asarray(b, float), alternative=alternative).pvalue)


def cliffs(a, b) -> float:
    """Cliff's delta, positive when b is larger."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.sign(b[:, None] - a[None, :]).mean())


def signed_rank(a, b=None, *, drop_zeros: bool = False) -> float:
    """Two-sided Wilcoxon signed-rank p of paired values (or differences if b is None); `drop_zeros` drops zeros."""
    d = np.asarray(a, float) if b is None else np.asarray(a, float) - np.asarray(b, float)
    return float(_st.wilcoxon(d[d != 0] if drop_zeros else d).pvalue)


def three_tests(vals) -> dict:
    """Two-sided Mann-Whitney U for every pair of three groups, in the order the brackets are drawn."""
    return {(i, j): mwu(vals[i], vals[j]) for i, j in ((0, 1), (1, 2), (0, 2))}


def pairwise(values: dict, pairs=PAIRS):
    """Two-sided Mann-Whitney U per pair of groups, BH over these tests; returns ({pair: p}, {pair: q})."""
    p = [_st.mannwhitneyu(values[a], values[b], alternative="two-sided").pvalue for a, b in pairs]
    return dict(zip(pairs, p)), dict(zip(pairs, multipletests(p, method="fdr_bh")[1]))


def group_tests(D: pd.DataFrame, cols, family: str, *, group: str = "response_coarse", pairs=PAIRS) -> pd.DataFrame:
    """Two-sided Mann-Whitney U per pair and readout, BH over the family; one row per readout and pair."""
    rows = []
    for c in cols:
        for g1, g2 in pairs:
            a = D.loc[D[group] == g1, c].dropna().to_numpy()
            b = D.loc[D[group] == g2, c].dropna().to_numpy()
            rows.append(dict(readout=c, g1=g1, g2=g2, n1=len(a), n2=len(b), median1=float(np.median(a)),
                             median2=float(np.median(b)), cliffs_delta=cliffs(a, b),
                             p=float(_st.mannwhitneyu(a, b, alternative="two-sided").pvalue)))
    t = pd.DataFrame(rows)
    t["q"] = multipletests(t.p, method="fdr_bh")[1]
    t["family"] = family
    return t


def pval(S: pd.DataFrame, readout, g1, g2) -> float:
    """The p value of one readout and pair in a table of `group_tests`."""
    r = S[(S.readout == readout) & (S.g1 == g1) & (S.g2 == g2)]
    assert len(r) == 1, (readout, g1, g2)
    return float(r.p.iloc[0])


def tests_record(S: pd.DataFrame, digits: int = 4) -> dict:
    """A table of `group_tests` as a compact dict for the numbers file: one entry per readout and pair."""
    return {f"{r.readout} | {r.g1} vs {r.g2}": dict(n=[int(r.n1), int(r.n2)],
                                                  median=[round(r.median1, digits), round(r.median2, digits)],
                                                  cliffs_delta=round(r.cliffs_delta, 3), p=round(r.p, 5),
                                                  q=round(r.q, 4))
            for r in S.itertuples()} | {"family": S.family.iloc[0], "test": "two-sided Mann-Whitney U"}


def se_median(v, n_boot: int = 2000, seed: int = 0) -> float:
    """Bootstrap standard error of the median, patients resampled within the group."""
    v = np.asarray(v, float)
    v = v[~np.isnan(v)]
    rng = np.random.default_rng(seed)
    return float(np.std(np.median(rng.choice(v, (n_boot, len(v))), axis=1), ddof=1))


def _finite(x) -> np.ndarray:
    v = np.asarray(x, dtype=float).ravel()
    return v[np.isfinite(v)]


def two_group_test(a, b, *, direction: str = "two-sided", ci: bool = True, n_boot: int = 2000, seed: int = 0,
                   **meta) -> dict:
    """Mann-Whitney U, Cliff's delta and its bootstrap 95% interval for two groups of patients.
    `a` is the reference: delta > 0 when `b` is larger; `direction` is for b against a."""
    a, b = _finite(a), _finite(b)
    row = dict(meta, n_a=int(a.size), n_b=int(b.size),
               median_a=float(np.median(a)) if a.size else np.nan,
               median_b=float(np.median(b)) if b.size else np.nan,
               cliffs_delta=np.nan, ci_lo=np.nan, ci_hi=np.nan, p=np.nan)
    if a.size and b.size:
        # from U (ties count half); scipy's U is that of the first sample
        u = _st.mannwhitneyu(a, b, alternative="two-sided").statistic
        row["cliffs_delta"] = float(1.0 - 2.0 * u / (a.size * b.size))
        # all values equal: p stays NaN
        if not (np.ptp(a) == 0 and np.ptp(b) == 0 and a[0] == b[0]):
            # scipy's alternative is about a against b, `direction` about b against a
            alternative = {"two-sided": "two-sided", "less": "greater", "greater": "less"}[direction]
            row["p"] = float(_st.mannwhitneyu(a, b, alternative=alternative).pvalue)
    if ci and a.size >= 2 and b.size >= 2:
        rng = np.random.default_rng(seed)
        # keep this order: all draws for a, then for b
        ia = rng.integers(0, a.size, size=(n_boot, a.size))
        ib = rng.integers(0, b.size, size=(n_boot, b.size))
        d = np.array([np.mean(np.sign(b[j][None, :] - a[i][:, None])) for i, j in zip(ia, ib)])
        level = 0.95
        row["ci_lo"] = float(np.nanpercentile(d, (1 - level) / 2 * 100))
        row["ci_hi"] = float(np.nanpercentile(d, (1 + level) / 2 * 100))
    return row


def stars(p: float) -> str:
    """Significance stars: *** below 0.001, ** below 0.01, * below 0.05, otherwise ns."""
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


def fmt_p(p: float, prefix: bool = True) -> str:
    """A p value with two significant digits ("p = 0.032"), "p < 0.001" below that. Without `prefix`: "0.032"."""
    if p < 0.001:
        return "p < 0.001" if prefix else "< 0.001"
    digits = max(2, 1 - int(math.floor(math.log10(p)))) if p < 1 else 1
    return f"p = {p:.{digits}f}" if prefix else f"{p:.{digits}f}"


def fmt_q(q: float, prefix: bool = True) -> str:
    """A BH-adjusted p value with three decimals: "q = 0.012", "q < 0.001" below that."""
    if q < 0.001:
        return "q < 0.001" if prefix else "< 0.001"
    return f"q = {q:.3f}" if prefix else f"{q:.3f}"


def sci(p: float, mathtext: bool = False) -> str:
    """1.3e-05 as "1.3 × 10⁻⁵"; with `mathtext` the exponent is set by Matplotlib instead."""
    mantissa, exponent = f"{p:.1e}".split("e")
    if mathtext:
        return f"{mantissa} × 10$^{{{minus(str(int(exponent)))}}}$"
    superscript = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    return f"{mantissa} × 10" + str(int(exponent)).translate(superscript)


def minus(s: str) -> str:
    """A typographic minus sign in a formatted number."""
    return s.replace("-", "−")
