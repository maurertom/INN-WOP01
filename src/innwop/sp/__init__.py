"""Spatial helpers for the Xenium sections; positions are per section, in µm."""

from ._data import CELL_TABLE, NEUTROPHIL_NICHE, NICHES, TLS, cell_table, cells, expression, pseudobulk, subset
from ._space import aggregates, distance_to, knn_composition, occupied_area
from ._units import depth_matched, paired_tests, per_unit, thin

__all__ = ["CELL_TABLE", "NEUTROPHIL_NICHE", "NICHES", "TLS", "aggregates", "cell_table", "cells", "depth_matched",
           "distance_to", "expression", "knn_composition", "occupied_area", "paired_tests", "per_unit",
           "pseudobulk", "subset", "thin"]
