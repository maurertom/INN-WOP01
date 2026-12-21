"""Pool the 73 states of the combined object to the 70 atlas labels, in `obs`."""
from __future__ import annotations

import os
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem, write_elem

DATA_DIR = os.environ["INNWOP_DATA_DIR"]

COMBINED = Path(DATA_DIR + "/INNWOP/data/GSE207422/adata_atlas_hu_combined_scanvi_cleaned_ALLGENES.h5ad")
ATLAS = Path(DATA_DIR + "/INNWOP/adata_final.h5ad")
POOL_MAP = {
    "NAN1": "NAN Mature",
    "NAN 2": "NAN Mature",
    "TAN 2": "TAN Angiogenic",
    "Plasma IGKC": "Plasma cells",
    "Plasma IGLC2": "Plasma cells",
}

with h5py.File(ATLAS, "r") as f:
    atlas_categories = sorted(read_elem(f["obs"]["cell_type_fine"]).categories)

with h5py.File(COMBINED, "r+") as f:
    stored = np.asarray(read_elem(f["obs/cell_type_fine"]), dtype=object)
    pooled = pd.Categorical(pd.Series(stored).replace(POOL_MAP).to_numpy())
    assert sorted(pooled.categories) == atlas_categories, "pooled labels differ from the atlas labels"
    print(f"cell_type_fine: {len(set(stored))} -> {len(pooled.categories)} categories, "
          f"{int((stored != np.asarray(pooled, dtype=object)).sum()):,} cells relabelled")
    write_elem(f["obs"], "cell_type_fine_v2", pd.Categorical(stored))
    del f["obs/cell_type_fine"]
    write_elem(f["obs"], "cell_type_fine", pooled)
    columns = list(f["obs"].attrs["column-order"])
    f["obs"].attrs["column-order"] = np.array(columns + ["cell_type_fine_v2"], dtype=object)
