"""The contrasts between the response groups that several notebooks of this folder test in the same way."""

import numpy as np

import innwop as iw

PAIRS = iw.stats.PAIRS


def pairwise(df, value, **meta):
    """The three contrasts of one readout: Mann-Whitney U and Cliff's delta, groups of at least 3 tumors."""
    out = []
    for a, b in PAIRS:
        va = df.loc[df["response_coarse"] == a, value].dropna().to_numpy(float)
        vb = df.loc[df["response_coarse"] == b, value].dropna().to_numpy(float)
        r = iw.stats.two_group_test(va, vb, ci=False) if len(va) >= 3 and len(vb) >= 3 else {}
        out.append(dict(meta, readout=value, group_a=a, group_b=b, n_a=len(va), n_b=len(vb),
                        median_a=np.median(va) if len(va) else np.nan, median_b=np.median(vb) if len(vb) else np.nan,
                        cliffs_delta=r.get("cliffs_delta", np.nan), p=r.get("p", np.nan)))
    return out


def band_side(r):
    """Where the delta sits against the housekeeping interval: inside, or outside with or against its drift."""
    if np.isnan(r["cliffs_delta"]) or np.isnan(r["hk_lo"]):
        return "not tested"
    if r["hk_lo"] <= r["cliffs_delta"] <= r["hk_hi"]:
        return "inside"
    drift = (r["hk_lo"] + r["hk_hi"]) / 2
    return "against drift" if np.sign(r["cliffs_delta"]) != np.sign(drift) else "with drift"
