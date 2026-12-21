# 03 Annotation

Builds the two annotated objects of the data bundle, the single-cell atlas and the Xenium object, from the output of
their processing pipelines. The analyses start from the objects of the bundle; this folder is optional, and
`checks/run_all.sh` runs it only with `--build-objects`. The notebooks remove the cells the annotation removed,
normalize, apply the cluster-to-label tables of [`tables/annotation/`](../../tables/annotation/README.md) step by step
to the stored clusters (`precomputed/03_annotation/`), with marker dot plots per step, and write the object to
`results/03_annotation/`. The clusterings themselves (scVI, Leiden, CellCharter) are in
[`00_upstream/`](../00_upstream/README.md). Functions that several notebooks use (the marker dot plot, `log1pf`) are
in `annotation_helpers.py`.

Where labels change after the clustering steps: in the atlas, `07_final_labels` renames labels
(`label_renames.csv`), pools neutrophil states (`neutrophil_pooling.csv`) and assigns the major cell type
(`cell_type_from_fine.csv`), with the cells of every label before and after each step; `03_b_plasma_cells` gives the
B-cell labels of `cell_type_fine_b` (`b_cell_refined.csv`). `04_myeloid_mast_cells` keeps the upstream spelling
`Eosinophiles`, which `label_renames.csv` corrects in `07`. The three states of `excluded_states.csv` (17,275 cells)
stay in the atlas under their own label, so `cell_type_fine` has 70 labels of which 67 are analyzed; `07` shows the
step with the cells per state, and every analysis takes the list from `iw.io.excluded_states()`. In the Xenium object,
`22_xenium_cell_states` renames and pools states (`xenium_state_renames.csv`: the low-count neutrophils counted with
`Neutrophils`, the ciliated cells with `Epithelial`, `DC_cDC3` named `Epithelial_SPIB` and moved to the epithelium),
again with the cells before and after.

## Single-cell atlas

| notebook | what it does | reads | writes | run time | panels |
|---|---|---|---|---|---|
| `00_pipeline_output.ipynb` | tissue of each cell, highly variable genes, normalization, removal of the cells the annotation removed | atlas pipeline output, `precomputed/03_annotation/removed_cells.parquet`, `atlas_highly_variable_genes.parquet`, `tables/samples.csv` | `atlas.h5ad` (without labels) | 188 s | none |
| `01_major_cell_types.ipynb` | major cell types from the Leiden clusters at resolution 2.0; the cleaning filters | the object of `00`, atlas pipeline output, `atlas_clusters.parquet`, `removed_cells.parquet`, repo `annotation/coarse_*.csv` | `coarse_labels.parquet` | 17 s | none |
| `02_t_nk_cells.ipynb` | T and NK cells | the object of `00`, `atlas_clusters.parquet`, `removed_cells.parquet`, `coarse_labels.parquet`, repo `annotation/t_nk_*.csv` | `t_nk_labels.parquet` | 13 s | none |
| `03_b_plasma_cells.ipynb` | B and plasma cells; heavy-chain isotype from the counts | the object of `00`, `atlas_clusters.parquet`, `removed_cells.parquet`, `coarse_labels.parquet`, repo `annotation/b_*.csv` | `b_plasma_labels.parquet` | 19 s | none |
| `04_myeloid_mast_cells.ipynb` | monocytes, macrophages, cDCs, mast cells, pDCs, eosinophils | the object of `00`, `atlas_clusters.parquet`, `removed_cells.parquet`, `coarse_labels.parquet`, repo `annotation/myeloid_*.csv`, `annotation/mast_cell_clusters.csv` | `myeloid_mast_labels.parquet` | 19 s | none |
| `05_neutrophils.ipynb` | TAN and NAN, then the ten neutrophil states | the object of `00`, `atlas_clusters.parquet`, `removed_cells.parquet`, `coarse_labels.parquet`, repo `annotation/neutrophil_subclusterings.csv` | `neutrophil_labels.parquet` | 12 s | none |
| `06_epithelial_endothelial_stromal.ipynb` | epithelial, endothelial and stromal cells | the object of `00`, `atlas_clusters.parquet`, `removed_cells.parquet`, `coarse_labels.parquet`, repo `annotation/epithelial_*.csv`, `annotation/endothelial_*.csv`, `annotation/stromal_clusters.csv`, `marker_genes.csv` | `epithelial_endothelial_stromal_labels.parquet` | 25 s | none |
| `07_final_labels.ipynb` | renamed and pooled labels, major cell type, the states not analyzed, the CD8 Tex split, malignancy | the object of `00`, `objects/compartments/epithelial.parquet`, `atlas_clusters.parquet`, the results above, repo `annotation/label_renames.csv`, `neutrophil_pooling.csv`, `cell_type_from_fine.csv`, `excluded_states.csv`, `cd8_tex_clusters.csv`, `malignancy.csv` | `final_labels.parquet`, `label_agreement.csv` | 15 s | none |
| `08_atlas_object.ipynb` | labels, sample and patient columns, the global UMAP and the colors into the object | the object of `00`, `final_labels.parquet`, `tables/samples.csv`, `tables/clinical.csv`, `precomputed/03_annotation/atlas_umap.parquet`, `atlas_colors.csv` | `atlas.h5ad` | 5 s | none |
| `09_atlas_check.ipynb` | compares the built object with `objects/atlas.h5ad` | both objects | `atlas_check.csv` | 33 s | none |

The start is `objects/atlas_pipeline_output.h5ad`: the 841,377 cells of the merged pipeline object
(`00_upstream/01_scrna_processing_and_integration/`), with counts, the scVI latent space, the UMAP, Leiden clusters at
four resolutions and the tissue tag of each cell. The atlas keeps 769,055 of them;
`precomputed/03_annotation/removed_cells.parquet` lists the other 72,322 with the step that removed them. The
normalized matrix uses the median total count of all 841,377 cells (4,513) and the C library's `log1pf`.

Stored, not recomputed: the global UMAP (`atlas_umap.parquet`), the highly variable genes
(`atlas_highly_variable_genes.parquet`), the colors of three label columns (`atlas_colors.csv`), the clusters of the
annotation steps (`atlas_clusters.parquet`) and the scVI latent space of the pipeline output. Where a step has no
stored cluster, `atlas_clusters.parquet` holds the label the step gave (`*_label` columns); `label_as_stored` holds the
fine label of 576 cells.

Run `00` to `09` in order (main environment, about 6 minutes). `00` needs about 55 GB of memory, and the object 30 GB
of disk next to the 3 GB of the pipeline output. To use the built atlas in all other notebooks, set
`INNWOP_ATLAS=results/03_annotation/atlas.h5ad` (or `atlas_file` in `config.yml`) after running `00` to `08`.

## Xenium

| notebook | what it does | reads | writes | run time | panels |
|---|---|---|---|---|---|
| `20_xenium_pipeline_output.ipynb` | normalization, removal of the cells the annotation removed, the layout of the slides | Xenium pipeline output, `precomputed/03_annotation/xenium_removed_cells.parquet`, `tables/sections.csv` | `xenium.h5ad` (without labels) | 39 s | none |
| `21_xenium_cell_types.ipynb` | major cell types from the 16 Leiden clusters, with their markers | the object of `20`, Xenium pipeline output (obs), `xenium_clusters.parquet`, repo `annotation/xenium_major_types.csv` | `xenium_major_types.parquet`, `xenium_major_type_markers.csv` | 13 s | none |
| `22_xenium_cell_states.ipynb` | cell states compartment by compartment, the renamed and pooled states, then cell types and harmonized names | the object of `20`, `xenium_clusters.parquet`, `xenium_removed_cells.parquet`, `xenium_major_types.parquet`, repo `annotation/xenium_*.csv` | `xenium_cell_states.parquet`, `xenium_cell_state_markers.csv` | 15 s | none |
| `23_xenium_niches.ipynb` | the eight CellCharter clusters named as niches; cell types and states per niche | `xenium_clusters.parquet`, `xenium_cell_states.parquet`, repo `annotation/xenium_niches.csv` | `xenium_niches.parquet`, `xenium_niche_composition.csv` | 5 s | none |
| `24_xenium_object.ipynb` | labels and colors into the object; the cell table beside it | the object of `20`, the three label results, `precomputed/03_annotation/xenium_colors.csv`, repo `annotation/xenium_niches.csv` | `xenium.h5ad`, `xenium_cells.parquet` | 23 s | none |
| `25_xenium_check.ipynb` | compares the built object and cell table with `objects/xenium.h5ad` and `objects/xenium_cells.parquet` | both objects, both cell tables | `xenium_check.csv` | 22 s | none |

The start is `objects/xenium_pipeline_output.h5ad`: the 2,533,472 cells with at least 10 transcripts
(`00_upstream/03_xenium_object_and_niches/1_integration/`), with counts, the scVI latent space, its UMAP and the
Leiden clusters. `precomputed/03_annotation/xenium_removed_cells.parquet` lists the 151,752 cells removed during the
annotation, with the step. The log-normalized matrix uses the median total count of all 2,533,472 cells (261) and the
GNU C library's `log1pf`; `spatial_global` is laid out from the positions of all cells.

Stored, not recomputed: the scVI latent space and its UMAP, the CellCharter niche of every cell, the colors of the
label columns (`xenium_colors.csv`) and the clusters of every annotation step (`xenium_clusters.parquet`), among them
`macrophage_cluster`, `cd8_cluster` and `cd8_cluster_resolution_0_5` from
`00_upstream/03_xenium_object_and_niches/2_annotation/`. Where a step has no stored cluster, the file holds the state
the step gave (`*_label` columns).

Run `20` to `25` in order (main environment, about two minutes and 10 GB of memory). The object needs 11 GB of disk,
the pipeline output 6 GB. To use the built object in all other notebooks, set
`INNWOP_XENIUM=results/03_annotation/xenium.h5ad` and `INNWOP_XENIUM_CELLS=results/03_annotation/xenium_cells.parquet`
(or `xenium_file` and `xenium_cells_file` in `config.yml`).
