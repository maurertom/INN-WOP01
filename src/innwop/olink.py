"""Plasma proteomics (Olink Reveal): loaders and paired statistics; T1 baseline, T3 before surgery, T5 adjuvant."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats as _st

from . import io
from .stats import bh

T1, T3, T5 = "T1_Baseline", "T3_Post_Neoadjuvant", "T5_Adjuvant"
TIMEPOINTS = [T1, T3, T5]
SHORT = {T1: "T1", T3: "T3", T5: "T5"}
# the Olink tables spell the groups MPR / Non_Responder
RESPONSE = {"MPR": "MPR", "Non_Responder": "nonMPR"}


def load() -> tuple[pd.DataFrame, pd.DataFrame]:
    """NPX (samples x 1,034 proteins) and the sample table, indexed by ``sample_id``, in sample-sheet order.
    Per-patient frames come in ``order``, which resampling and plotting follow."""
    meta = io.table("olink/samples.csv").set_index("sample_id")
    meta["response"] = meta["Response_Group"].map(RESPONSE)
    wide = io.table("olink/npx_wide.csv").set_index("sample_id").loc[meta.index]
    return wide, meta


def center(wide: pd.DataFrame) -> pd.DataFrame:
    """NPX with each sample's median over all proteins subtracted (removes the per-sample offset)."""
    return wide.sub(wide.median(axis=1), axis=0)


def patient_order(table: pd.DataFrame) -> pd.Index:
    """The patients of a table with ``patient_id`` and ``order`` columns, in that order."""
    return pd.Index(table.sort_values("order", kind="stable")["patient_id"].unique(), name="patient_id")


def by_timepoint(values, meta: pd.DataFrame) -> pd.DataFrame:
    """A per-sample series as patients x (T1, T3, T5), patients in ``order``."""
    d = meta[["patient_id", "Timepoint"]].assign(v=pd.Series(values).reindex(meta.index).to_numpy())
    return d.pivot(index="patient_id", columns="Timepoint", values="v").reindex(index=patient_order(meta),
                                                                               columns=TIMEPOINTS)


def paired_frame(wide: pd.DataFrame, meta: pd.DataFrame, t_from: str = T1, t_to: str = T3):
    """The rows of `wide` at two time points, one row per patient sampled at both, in ``order``."""
    a = meta[meta["Timepoint"] == t_from].reset_index().set_index("patient_id")
    b = meta[meta["Timepoint"] == t_to].reset_index().set_index("patient_id")
    patients = pd.Index([p for p in patient_order(meta) if p in a.index and p in b.index], name="patient_id")
    return (wide.loc[a.loc[patients, "sample_id"].to_numpy()].set_index(patients),
            wide.loc[b.loc[patients, "sample_id"].to_numpy()].set_index(patients))


def paired_change(before: pd.DataFrame, after: pd.DataFrame) -> pd.DataFrame:
    """Per column: n, median change (after - before), patients higher, two-sided Wilcoxon signed-rank p, BH q."""
    d = after - before
    rows = []
    for c in d.columns:
        x = d[c].dropna()
        rows.append(dict(feature=c, n=len(x), median_change=float(np.median(x)), n_higher=int((x > 0).sum()),
                         p=float(_st.wilcoxon(x).pvalue)))
    out = pd.DataFrame(rows)
    out["q"] = bh(out["p"])
    return out
