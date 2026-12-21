# 02 Annotation of the single-cell atlas

Major cell types were assigned to the Leiden clusters of the integrated object, each major cell type was
re-clustered and annotated to cell states, and the labels were written back to the atlas.
[`analyses/03_annotation/`](../../03_annotation/README.md) applies the cluster names of these notebooks step by step
and ends with the atlas of the data bundle.

The data folder is read from the environment variable `INNWOP_DATA_DIR`; set it before starting Jupyter. The group's
helper package `scanpy_helpers` is imported from that folder; it is not part of this repository. The box plot of cell
fractions used by `18_Myeloid_cells` is in `annotation_plots.py` next to the notebooks.

## Notebooks in run order

All files are below the data folder. Every notebook from `11_B_cells_Plasma_cells` to
`22_Clean_and_Compare_Annotation` reads `INNWOP/adata_final.h5ad` and writes it back in place, so they must run in
this order. The numbers in the file names are not the run order.

| notebook | what it does | reads | writes |
|---|---|---|---|
| `01_Coarse_Annotation` | major cell types (`ann_coarse`) for the Leiden 2.0 clusters; unassigned cells re-clustered once; cells still unassigned and one Leiden 0.5 cluster (except eosinophils) removed | `INNWOP/adata_final_metadata.h5ad` (processing step) | `INNWOP/adata_final_metadata.h5ad` |
| `11_B_cells_Plasma_cells` | B and plasma cells; starts `cell_type` and `cell_type_fine` from `ann_coarse` | `INNWOP/adata_final_metadata.h5ad` | `INNWOP/adata_final.h5ad` |
| `12_Endothelial_Cells` | endothelial states | `INNWOP/adata_final.h5ad` | `INNWOP/adata_final.h5ad` |
| `13_Eosinophiles` | eosinophils | `INNWOP/adata_final.h5ad` | `INNWOP/adata_final.h5ad` |
| `13_NK_T_cells` | NK cells and T cell groups | `INNWOP/adata_final.h5ad`, `INNWOP/adata_nkt_temp.h5ad` (written by itself and read back) | `INNWOP/adata_nkt_temp.h5ad`, `INNWOP/adata_final.h5ad` |
| `14_CD8_T_cells` | CD8 T cell states | `INNWOP/adata_final.h5ad` | `INNWOP/adata_final.h5ad` |
| `15_CD4_T_cells` | CD4 T cell states | `INNWOP/adata_final.h5ad` | `INNWOP/adata_final.h5ad` |
| `17_Stromal_cells` | stromal states | `INNWOP/adata_final.h5ad` | `INNWOP/adata_final.h5ad` |
| `18_Myeloid_cells` | monocytes, macrophages and cDCs named by the most frequent earlier label per cluster; macrophage states | `INNWOP/adata_final.h5ad`, `INNWOP/adata_m_temp.h5ad` (written by itself and read back) | `INNWOP/adata_m_temp.h5ad`, `INNWOP/adata_final.h5ad` |
| `19_Neutrophils_Final2` | neutrophil states: normal-adjacent tissue-associated (NAN) and tumor-associated (TAN) | `INNWOP/adata_final.h5ad` | `INNWOP/adata_final.h5ad` |
| `20_Epithelial_cells` | epithelial states named by the most frequent earlier label per cluster; club and goblet cells | `INNWOP/adata_final.h5ad` | `INNWOP/adata_final.h5ad` |
| `21_Mast_cells` | mast cells; doublet clusters labeled for removal | `INNWOP/adata_final.h5ad` | `INNWOP/adata_final.h5ad` |
| `22_Clean_and_Compare_Annotation` | UMAP of all cells; doublets and unresolved labels removed; `cell_type` from `cell_type_fine`; neutrophils outside the three global neutrophil clusters removed | `INNWOP/adata_final.h5ad`, `adata.h5ad` (earlier atlas, order and colors of `cell_type` only) | `INNWOP/adata_final.h5ad`, `umap_parameter_sweep.png` |
| `20_Make_Neutrophil_Object` | neutrophil object with its own embedding (40 neighbors on scVI, UMAP `min_dist` 1.5) | `INNWOP/adata_final.h5ad` | `INNWOP/adata_n.h5ad` |

Each compartment notebook subsets the atlas, builds a neighbor graph on the scVI latent space, clusters with Leiden,
ranks markers per cluster (Wilcoxon), names the clusters and writes the names back. From `scanpy_helpers`:
`reprocess_adata_subset_scvi` (neighbors on `X_scvi`, UMAP, Leiden on a subset) and `integrate_back` (copies a label
column of a subset into the parent).

`18_Myeloid_cells` and `20_Epithelial_cells` name clusters by `cell_type_fine_old`, a label of an earlier annotation
of the same cells stored in the atlas.

## Excluded states and renamed labels

Three states are named here and stay in the atlas under their own label: `Stressed B cells`
(`11_B_cells_Plasma_cells`), `stressed T cells` (`13_NK_T_cells`) and `NAN high MT` (`19_Neutrophils_Final2`). They
are not analyzed; the list is [`tables/annotation/excluded_states.csv`](../../../tables/annotation/excluded_states.csv)
and the step that shows them is `analyses/03_annotation/07_final_labels`. The renaming and pooling of labels after
these notebooks (`NAN1` and `NAN 2` into `NAN Mature`, `TAN 2` into `TAN Angiogenic`, the spelling `Eosinophiles`
and others) has no notebook here; it is the same step of `analyses/03_annotation`, driven by `label_renames.csv` and
`neutrophil_pooling.csv`.

## Software

Jupyter on the cluster of step 01 (scanpy 1.11.3, anndata 0.11.4, leidenalg 0.10.2).
`20_Make_Neutrophil_Object.ipynb` ran on a workstation in the main environment of this repository.

## Output in the data bundle

`cell_type` and `cell_type_fine` of `objects/atlas.h5ad`; per-compartment tables under `objects/compartments/`.
