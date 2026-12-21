"""The example slide of the data bundle, with the readers of `cohort_run/` pointed at its flat tables."""

from __future__ import annotations

import importlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from shapely.geometry import Polygon

import innwop as iw

SLIDE = "NSCLC_P38_A"
HERE = Path(__file__).resolve().parent


def table(name: str) -> pd.DataFrame:
    """A table of `precomputed/05_he_whole_slide/` in the data bundle."""
    return iw.io.read(iw.io.precomputed(f"05_he_whole_slide/{name}"))


def facts() -> pd.Series:
    """Patient, slide number, size and pixel size of the slide, the tiles and nuclei of the HistoPLUS run."""
    return table("slide.csv").iloc[0]


def image() -> Path:
    return iw.io.data_file("slides", f"{SLIDE}.svs")


def cells(detector: str) -> tuple[np.ndarray, np.ndarray]:
    """Centroids (level-0 pixels, float32) and classes of `histoplus` or `conic`, as cohort_lib reads them."""
    df = table(f"{detector}_cells.parquet")
    return df[["x", "y"]].to_numpy(np.float32), df["class"].astype(str).to_numpy()


def tissue(mask: str) -> list[Polygon]:
    """The `otsu` or `grandqc` tissue polygons of the cohort run, in their stored order."""
    t = table("tissue_polygons.parquet")
    out = []
    for _, p in t[t["mask"] == mask].groupby("polygon", sort=True):
        rings = [r[["x", "y"]].to_numpy() for _, r in p.groupby("ring", sort=True)]
        out.append(Polygon(rings[0], rings[1:]))
    return out


def tls() -> dict[str, list[np.ndarray]]:
    """Vertices of the HookNet-TLS structures (`tls`) and germinal centers (`gc`), in level-0 pixels."""
    t = table("tls_polygons.parquet")
    return {kind: [s[["x", "y"]].to_numpy() for _, s in t[t["kind"] == kind].groupby("structure", sort=True)]
            for kind in ("tls", "gc")}


def region_grid() -> dict[str, np.ndarray]:
    """Bed, margin, tissue, density and solidity on the 250 µm grid, as the cohort run computed them."""
    g = table("region_grid.parquet")
    shape = (g["row"].max() + 1, g["column"].max() + 1)
    return {c: g[c].to_numpy().reshape(shape) for c in ("bed", "margin", "tissue", "density", "solidity")}


def hp_lib():
    """`cohort_run/hp_lib.py`, the settings of the HistoPLUS run."""
    if str(HERE / "cohort_run") not in sys.path:
        sys.path.insert(0, str(HERE / "cohort_run"))
    return importlib.import_module("hp_lib")


def cohort_scripts(grandqc: list | None = None, histoplus: tuple | None = None):
    """cohort_lib, 20_cohort_region and 21_cohort_readouts reading the example slide; `grandqc`, `histoplus` replace the stored inputs."""
    hp_lib()
    cl = importlib.import_module("cohort_lib")
    f = facts()
    hp_cells = histoplus if histoplus is not None else cells("histoplus")
    run = {} if histoplus is not None else {"tissue_mm2": float(f["histoplus_tissue_mm2"]),
                                             "n_cells": int(f["histoplus_cells"])}

    def load_tissue(k, which):
        polygons = grandqc if which == "tissues_grandqc" and grandqc is not None else tissue(which.removeprefix("tissues_"))
        geom = cl.safe_union(polygons)
        return cl.shapely_to_rings(geom), geom, None

    def load_tls(k, mpp=cl.MPP_DEFAULT):
        t = tls()
        return {"TLS": [(xy, []) for xy in t["tls"] if len(xy) >= 3],
                "GC": [(xy, []) for xy in t["gc"] if len(xy) >= 3]}, cl.HOOKNET_MPP / mpp

    cl.slide_dims = lambda k: (int(f["width_px"]), int(f["height_px"]), float(f["mpp"]))
    cl.load_tissue = load_tissue
    cl.load_conic = lambda k: cells("conic")
    cl.load_histoplus = lambda k: hp_cells
    cl.load_tls = load_tls
    cl.load_artifacts = lambda k: None
    cl.load_wsi_json = lambda k: run
    return cl, importlib.import_module("20_cohort_region"), importlib.import_module("21_cohort_readouts")


def show(fig, dpi: int = 100) -> None:
    """Show a figure as a picture and close it."""
    from io import BytesIO

    import matplotlib.pyplot as plt
    from IPython.display import Image, display

    buf = BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    display(Image(buf.getvalue()))
