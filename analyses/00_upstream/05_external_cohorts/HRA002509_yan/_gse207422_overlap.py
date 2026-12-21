"""Shared cell barcodes between the BD Rhapsody libraries of Yan et al. 2025 and those of GSE207422."""
from __future__ import annotations

import os
from pathlib import Path

import anndata as ad
import pandas as pd

DATA_DIR = os.environ["INNWOP_DATA_DIR"]

YAN = Path(DATA_DIR + "/INNWOP/HRA002509/HRA002509_all.h5ad")
GSE = Path(DATA_DIR + "/INNWOP/data/GSE207422/"
           "adata_atlas_hu_combined_scanvi_cleaned_ALLGENES.h5ad")
TAB = Path(__file__).resolve().parent / "tables"
SPACE = 96 ** 3

yan = ad.read_h5ad(YAN, backed="r").obs
yan = yan[yan["platform"] == "BD"].copy()
yan["idx"] = yan.index.str.rsplit("_", n=1).str[1].astype(int)
ext = ad.read_h5ad(GSE, backed="r").obs
ext = ext[ext.index.str.endswith("-Hu_2024")].copy()
ext["idx"] = ext.index.str.split("-").str[0].str.rsplit("_", n=1).str[1].astype(int)
assert yan["idx"].max() <= SPACE and ext["idx"].max() <= SPACE, "not the 96^3 label space"

rows = []
for ylib, yg in yan.groupby("library", observed=True):
    ys = set(yg["idx"])
    for glib, gg in ext.groupby("batch", observed=True):
        gs = set(gg["idx"])
        shared = len(ys & gs)
        rows.append({
            "yan_library": ylib, "yan_patient": yg["Patient"].iloc[0],
            "yan_timepoint": yg["timepoint"].iloc[0], "yan_histology": yg["PathType"].iloc[0],
            "yan_response": yg["PathRes"].iloc[0], "yan_residual_pct": yg["residual_pct"].iloc[0],
            "gse207422_library": glib, "gse207422_patient": gg["patient_id"].iloc[0],
            "gse207422_tissue": gg["tissue_type"].iloc[0], "gse207422_histology": gg["histology"].iloc[0],
            "gse207422_viable_tumour": gg["viable_tumor_cells_pct"].iloc[0],
            "gse207422_sex": gg["sex"].iloc[0], "gse207422_age": gg["age"].iloc[0],
            "n_yan": len(ys), "n_gse207422": len(gs), "shared_barcodes": shared,
            "expected_by_chance": len(ys) * len(gs) / SPACE,
            "frac_of_smaller": shared / min(len(ys), len(gs)),
        })
res = pd.DataFrame(rows)
res["fold_over_chance"] = res["shared_barcodes"] / res["expected_by_chance"]
TAB.mkdir(exist_ok=True)
res.to_csv(TAB / "t00_gse207422_overlap.csv", index=False)

best = res.loc[res.groupby("yan_library")["shared_barcodes"].idxmax()]
pd.set_option("display.width", 250)
print(best[["yan_library", "yan_timepoint", "yan_histology", "yan_response", "gse207422_library",
            "gse207422_tissue", "gse207422_histology", "gse207422_sex", "gse207422_age",
            "n_yan", "n_gse207422", "shared_barcodes", "expected_by_chance",
            "frac_of_smaller"]].to_string(index=False))
print("\nall other pairs: max shared", int(res.drop(best.index)["shared_barcodes"].max()),
      "| median expected by chance", round(float(res["expected_by_chance"].median()), 1))
