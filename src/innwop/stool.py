"""Stool metagenomes (T1, T3): samples, pairs, abundance tables and compositional transforms."""

from __future__ import annotations

import numpy as np
import pandas as pd

from . import io

GROUPS = ["nonMPR", "MPR"]


def samples() -> pd.DataFrame:
    """One row per stool sample (index ``sample_id``): patient, time point, response; bundle order."""
    s = io.table("stool/samples.csv")
    s["response"] = s["patient_id"].map(io.patients()["response"])
    return s.set_index("sample_id")


def pairs(s: pd.DataFrame | None = None) -> pd.DataFrame:
    """The T1 and T3 sample of every patient (index ``patient_id``), patients in the order of the sample table."""
    s = samples() if s is None else s
    wide = s.reset_index().pivot(index="patient_id", columns="timepoint", values="sample_id")
    # pivot sorts the patients; restore the sample-table order
    return wide.loc[pd.unique(s["patient_id"]), ["T1", "T3"]]


def counts(rank: str = "genus") -> pd.DataFrame:
    """Bracken read counts, taxa x samples."""
    return io.table(f"stool/{rank}_counts.csv", index_col=0)


def relabund(rank: str = "genus") -> pd.DataFrame:
    """Bracken relative abundance (fractions), taxa x samples."""
    return io.table(f"stool/{rank}_relabund.csv", index_col=0)


def lineage() -> pd.DataFrame:
    """GTDB lineage of every genus (index ``genus``)."""
    return io.table("stool/gtdb_genus_lineage.tsv").set_index("genus")


def clr(c: pd.DataFrame, pseudo: float = 0.5) -> pd.DataFrame:
    """Centered log-ratio of a count table (taxa x samples); the pseudocount is added on the count scale."""
    x = c.to_numpy(float) + pseudo
    lg = np.log(x / x.sum(axis=0, keepdims=True))
    return pd.DataFrame(lg - lg.mean(axis=0, keepdims=True), index=c.index, columns=c.columns)


def prevalent(c: pd.DataFrame, min_prev: float = 0.2) -> pd.DataFrame:
    """Taxa detected in at least ``min_prev`` of the samples handed in."""
    return c.loc[(c > 0).mean(axis=1) >= min_prev]


def core(c: pd.DataFrame) -> pd.DataFrame:
    """Taxa detected in every sample handed in."""
    return c.loc[(c > 0).all(axis=1)]
