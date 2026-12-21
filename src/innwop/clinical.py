"""The clinical trial table: treated and evaluable patients, labels and response categories."""

from __future__ import annotations

import numpy as np
import pandas as pd

from . import io

CATEGORIES = ["pCR", "MPR", "pPR", "NR"]              # best to worst
RESPONDER = ["pCR", "MPR"]                            # the primary endpoint, MPR, includes pCR
IRECIST = {1: "PR", 2: "SD", 3: "PD"}
METABOLIC = {0: "No", 1: "Yes"}
HISTOLOGY = {1: "LUAD", 2: "LUSC", 3: "ASC", 4: "other"}
UICC = {0: "0", 1: "IA", 2: "IA1", 3: "IA2", 4: "IA3", 5: "IB", 6: "IIA", 7: "IIB", 8: "IIIA", 9: "IIIB",
        10: "IIIC", 11: "IVA", 12: "IVB"}
UICC_TIER = {0: "0", 1: "I", 2: "I", 3: "I", 4: "I", 5: "I", 6: "II", 7: "II", 8: "III", 9: "III", 10: "III",
             11: "IV", 12: "IV"}
T_STAGE = {0: "T0", 1: "T1", 2: "T1a", 3: "T1b", 4: "T1c", 5: "T2", 6: "T2a", 7: "T2b", 8: "T3", 9: "T4"}
N_STAGE = {0: "N0", 1: "N1", 2: "N2", 3: "N3"}


def categorise(viable) -> pd.Series:
    """pCR (0%), MPR (> 0 to 10%), pPR (> 10 to < 50%) or NR (>= 50%) from the percentage of residual viable tumor."""
    v = pd.to_numeric(pd.Series(viable), errors="coerce")
    out = pd.Series(np.select([v == 0, (v > 0) & (v <= 10), (v > 10) & (v < 50), v >= 50], CATEGORIES, default=""),
                    index=v.index)
    return out.where(v.notna())     # missing stays missing


def trial() -> pd.DataFrame:
    """The treated trial patients (index `patient_id`) in `running_number` order, with coded columns as labels."""
    df = io.clinical()
    df = df[df["arm"].eq("INNWOP") & df["evaluable"].notna()].copy()
    df["evaluable"] = df["evaluable"].astype(bool)
    df["running_number"] = df["running_number"].astype(int)
    df = df.sort_values("running_number")
    df["histology"] = df["histology_basic"].map(HISTOLOGY)
    df["irecist"] = df["irecist_response"].map(IRECIST)
    df["metabolic"] = df["metabolic_response"].map(METABOLIC)
    df["uicc_post"] = df["uicc_stage_post"].map(UICC)
    df["uicc_post_tier"] = df["uicc_stage_post"].map(UICC_TIER)
    df["suv_change_pct"] = (df["suvmax_pre_surgery"] - df["suvmax_baseline"]) / df["suvmax_baseline"] * 100.0
    return df


def efficacy(df: pd.DataFrame | None = None) -> pd.DataFrame:
    """Patients evaluable for the primary endpoint, with `response4` and `mpr` (pCR or MPR) from residual viable tumor."""
    d = trial() if df is None else df
    d = d[d["evaluable"]].copy()
    d["response4"] = categorise(d["viable_tumor_pct"])
    recorded = d["mpr"].astype(int)
    d["mpr"] = d["response4"].isin(RESPONDER)
    assert (d["mpr"].astype(int) == recorded).all(), "the response categories do not reproduce the recorded endpoint"
    return d
