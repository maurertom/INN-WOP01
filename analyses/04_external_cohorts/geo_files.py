"""The two GEO files of GSE207422 that the notebooks of this folder start from."""

from __future__ import annotations

import os
from pathlib import Path

import innwop as iw

URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE207nnn/GSE207422/suppl/"
MATRIX, SAMPLES = "GSE207422_NSCLC_scRNAseq_UMI_matrix.txt.gz", "GSE207422_NSCLC_scRNAseq_metadata.xlsx"
FILES = {MATRIX: (184_001_817, "aba15960fc7ee6a2443511bce5177e4d71b964131b6e98597e7a85d0a213ba36"),
         SAMPLES: (11_323, "d098a750c7ebc595994c929b666177f25c4da6fe3d3e38bb795269a1fb21053e")}
FOLDER = Path(os.environ.get("INNWOP_GSE207422_DIR", iw.io.data_dir() / "external" / "gse207422"))


def present(skipped: str = "skipped") -> bool:
    """Whether both files are there; if not, prints what to download."""
    missing = [name for name in FILES if not (FOLDER / name).is_file()]
    if missing:
        print(f"{' and '.join(missing)} not found: download from {URL} into external/gse207422/ of the data folder "
              f"(README of this folder); {skipped}.")
    return not missing
