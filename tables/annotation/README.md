# Annotation tables

One table per annotation step: cluster, label, and where given the marker genes (`markers`, space-separated) and a
short description. Read by [`analyses/03_annotation/`](../../analyses/03_annotation/README.md) and applied to the
stored clusters of `precomputed/03_annotation/`; labels as given, including those of clusters removed later.
`excluded_states.csv` is read by every analysis through `iw.io.excluded_states()`.
`label_renames.csv`, `neutrophil_pooling.csv` and `cell_type_from_fine.csv` are also read by
`analyses/04_external_cohorts/01_gse207422_label_transfer`.

## Single-cell atlas

Read by `01` to `07` of `analyses/03_annotation/`. Leiden clusters on the scVI latent space (20 neighbors, per
compartment) unless said otherwise; `next` names the later clustering that took a cluster up. `*_subclusterings.csv`
and `coarse_unassigned.csv` give decisions by cluster number (`other`: every cluster not listed); the notebooks read
the resulting label per cell. The first rows of `neutrophil_subclusterings.csv` apply to `neutrophil_cluster`.
`myeloid_clusters.csv` and `epithelial_clusters.csv` name each cluster by the most frequent label of an earlier
annotation of the same cells.

| file | step | column of `atlas_clusters.parquet` |
|---|---|---|
| `coarse_clusters.csv` | major cell types, pipeline clusters at resolution 2.0 | `global_cluster` |
| `coarse_unassigned.csv` | the cells of the unknown clusters, clustered again | `unassigned_label` |
| `t_nk_clusters.csv` | T and NK cells (resolution 1.5) | `t_nk_cluster` |
| `t_nk_subclusterings.csv` | clusters 11 and 13, NK cells, CD8 and NKT cells, CD8 effector cells, the CD4 cells among them, CD4 cells, Tfh and Th1-like cells, proliferating cells | `t_nk_subcluster_label` |
| `b_cell_clusters.csv` | B cells (resolution 0.8) | `b_cell_cluster` |
| `b_plasma_subclusterings.csv` | cluster 11 of the B and plasma cells, proliferating B cells, plasma cells, mixed plasma cells | `b_plasma_subcluster_label` |
| `b_cell_refined.csv` | the B-cell labels of `cell_type_fine_b` | `b_cell_cluster` |
| `myeloid_clusters.csv` | monocytes, macrophages and cDCs (resolution 1.2) | `myeloid_cluster` |
| `myeloid_subclusterings.csv` | macrophages (resolution 1.0) | `myeloid_subcluster_label` |
| `mast_cell_clusters.csv` | mast cells (resolution 0.5) | `mast_cell_cluster` |
| `neutrophil_subclusterings.csv` | neutrophils (resolution 0.8, 40 neighbors): TAN and NAN; then TAN and NAN each clustered again (resolution 0.5) | `neutrophil_cluster`, `neutrophil_subcluster_label` |
| `epithelial_clusters.csv` | epithelial cells (resolution 1.2) | `epithelial_cluster` |
| `epithelial_subclusterings.csv` | goblet cells (resolution 0.5) | `epithelial_subcluster_label` |
| `endothelial_clusters.csv` | endothelial cells (resolution 0.6) | `endothelial_cluster` |
| `endothelial_subclusterings.csv` | the mixed endothelial cluster (resolution 0.2) | `endothelial_subcluster_label` |
| `stromal_clusters.csv` | stromal cells (resolution 0.8) | `stromal_cluster` |
| `label_renames.csv` | labels renamed after the compartment steps | |
| `neutrophil_pooling.csv` | three neutrophil states pooled into two | |
| `cell_type_from_fine.csv` | the major cell type of each fine label | |
| `excluded_states.csv` | the states that stay in the atlas but are not analyzed, with their cells and why; read through `iw.io.excluded_states()` | |
| `cd8_tex_clusters.csv` | CD8 Tex re-embedded (resolution 1.0): terminal and non-terminal | `cd8_tex_cluster` |
| `malignancy.csv` | pooled epithelial label and malignancy | |

## Xenium

Read by `21_xenium_cell_types`, `22_xenium_cell_states` and `23_xenium_niches`. The neutrophil and T-cell tables keep
the label `Neutrophils low` of the annotation; `xenium_state_renames.csv` pools it. Leiden clusters on the scVI latent
space (5 neighbors, per compartment) unless said otherwise; reclustering tables give decisions by cluster number and
the notebooks read the resulting label per cell.

| file | step | cluster column of `xenium_clusters.parquet` |
|---|---|---|
| `xenium_major_types.csv` | major cell types, all cells (resolution 0.5) | `scvi_cluster` |
| `xenium_b_cells.csv` | B cells (resolution 0.5) | `b_cell_cluster` |
| `xenium_neutrophils.csv` | neutrophils (resolution 0.5) | `neutrophil_cluster` |
| `xenium_endothelial.csv` | endothelial cells (resolution 0.5) | `endothelial_cluster` |
| `xenium_epithelial.csv` | epithelial cells (resolution 0.5) | `epithelial_cluster` |
| `xenium_epithelial_corrections.csv` | four clusters of the scVI clustering at resolution 2, relabeled at the end of the epithelial step | `scvi_cluster_resolution_2` |
| `xenium_myeloid.csv` | monocytes, macrophages and dendritic cells (resolution 0.5) | `myeloid_cluster` |
| `xenium_t_cells.csv` | T and NK cells (resolution 0.5) | `t_cell_cluster` |
| `xenium_t_cell_reclustering.csv` | second clustering of T-cell clusters 1, 2 and 5 | labels in `regulatory_t_label`, `nk_t_label` |
| `xenium_fibroblasts.csv` | fibroblasts and other stromal cells (resolution 0.6) | `fibroblast_cluster` |
| `xenium_fibroblast_reclustering.csv` | second clustering of `Fibroblast_2` and `inflammatory Fibroblast` | labels in `inflammatory_fibroblast_label` |
| `xenium_plasma_cells.csv` | plasma cells (resolution 0.5) | `plasma_cell_cluster` |
| `xenium_state_renames.csv` | states renamed or pooled after the compartment steps; `cell_type_coarse` where the cells also change major type | |
| `xenium_state_names.csv` | cell type and name harmonized with the atlas for every state; states removed from the object | |
| `xenium_macrophage_states.csv` | GPU clustering of monocytes and macrophages (resolution 0.8, 20 neighbors); clusters 4 and 7 removed | `macrophage_cluster` |
| `xenium_cd8_states.csv` | GPU clustering of CD8 and dividing T cells (resolution 0.8, 30 neighbors; `other`: every cluster not listed), then one cluster of a second clustering at 0.5 on the same graph | `cd8_cluster`, `cd8_cluster_resolution_0_5` |
| `xenium_niches.csv` | CellCharter clusters (Gaussian mixture, eight clusters) and their niche names | `cellcharter_cluster` |
