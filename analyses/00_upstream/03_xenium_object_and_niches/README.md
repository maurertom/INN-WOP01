# 03 The Xenium object and the spatial niches

The Xenium regions were imported and split into sections, the four slides were concatenated and integrated with
scVI, the cells were annotated in two passes, and spatial niches were called with CellCharter (eight niches) and
NicheCompass. The object of the data bundle is built in `analyses/03_annotation/` (`20_` to `25_xenium_*`) from the
integrated object and the cluster-to-label tables of these notebooks (`tables/annotation/xenium_*.csv`).

The data folder is read from the environment variable `INNWOP_DATA_DIR`; set it before starting Jupyter or
submitting a job. All paths below are relative to that folder. The import notebook uses the spatial helper package
`src.spatial_helpers` in `INNWOP/Xenium/src/`, and several annotation notebooks use the group's helper package
`scanpy_helpers`; neither is part of this repository. `spatial_helpers` is public in
[icbi-lab/crc-atlas](https://github.com/icbi-lab/crc-atlas/tree/main/src/spatial_helpers).

## Run order

### `0_import/`

| notebook | what it does | reads | writes |
|---|---|---|---|
| `Slide1_Region3` | one Xenium region read with spatialdata-io; cells assigned to sections by the polygons drawn in Xenium Explorer; one object per section. Run once per region; the stored version reads `Slide2_Region2` | `INNWOP_Xenium/xenium_run/innwop_xenium_slide2/Slide2_Region2/`, `.../Slide2_Region2_coordinates.csv` | `INNWOP_Xenium/samples/` |

### `1_integration/`

| notebook | what it does | reads | writes |
|---|---|---|---|
| `Integration_all_samples` | four slides concatenated with unique cell names; cells with at least 10 transcripts; counts in `layers["counts"]`, log-normalized in `layers["lognorm"]`, scaled `X`; PCA, Leiden 1.0, UMAP | `INNWOP_Xenium/processed/innwop_xenium1.zarr`, `innwop_xenium1_Slide2.zarr`, `xenium2_innwop_slide1.zarr`, `xenium2_innwop_slide2.zarr` | `INNWOP_Xenium/processed/innwop_combined_adata.h5ad` |
| `Integration_SCVI_ALL_80_Epochs` | scVI on the counts (30 latent dimensions, 1 layer, section as batch, 80 epochs, GPU); neighbors, UMAP and Leiden 0.5 on the latent space | `INNWOP_Xenium/processed/innwop_combined_adata.h5ad` (through the copy `innwop_combined_adata.fixed.h5ad`) | `INNWOP_Xenium/processed/innwop_xenium_final_integrated_80epochs.h5ad` |

### `2_annotation/`

All files are in `INNWOP_Xenium/processed/`, except the single-cell atlas `adata.h5ad`, which is in the data folder.
The step that makes `innwop_xenium_final_annotated_80epochs.h5ad` from the output of `Annotation_Coarse` is not in
this folder.

| notebook | what it does | reads | writes |
|---|---|---|---|
| `Annotation_Coarse` | major cell types for the scVI Leiden clusters (`cell_type_coarse`); labels of an earlier object joined by cell; Leiden at 1.0 and 1.5 | `innwop_xenium_final_integrated_80epochs.h5ad`, `spatial_adata.h5ad` (earlier object) | `innwop_xenium_final_integrated_80epochs.h5ad` |
| `01_Fine_Annotation_B` | B cells re-clustered (Leiden 0.5) and named | `innwop_xenium_final_annotated_80epochs.h5ad` | `innwop_xenium_final_annotated_80epochs.h5ad` |
| `02_Fine_Annotation_Neutrophils` | neutrophils re-clustered (Leiden 0.5) and named | same | same |
| `03_Fine_Annotation_Endothelial` | endothelial cells re-clustered (Leiden 0.5) and named | same | same |
| `04_Fine_Annotation_Epithelial` | epithelial cells re-clustered (Leiden 0.5) and named; some clusters moved to T cells and AT1_AT2 | same | same |
| `05_Fine_Annotation_Myeloid` | monocytes and macrophages re-clustered (Leiden 0.5) and named | same | same |
| `06_Fine_Annotation_Tcells` | T cells re-clustered (Leiden 0.5) and named; NK/T, a plasma-neutrophil doublet group and regulatory T cells re-clustered again (Leiden 0.3, 0.3, 0.35) | same | same |
| `07_Fine_Annotation_Fibroblast_Stroma` | fibroblasts and stroma re-clustered (Leiden 0.6) and named; two fibroblast groups re-clustered again (Leiden 0.35, 0.5) | same | same |
| `08_Fine_Annotation_Plasma` | plasma cells re-clustered (Leiden 0.5) and named | same | same |
| `09_Finalize_Annotation` | cell states written back to `cell_type_fine` | same | same |
| `10_Fix_cDC` | myeloid cells re-clustered (Leiden 0.5); one cluster labeled cDC2 | same | same |
| `11_Harmonize_Spatialdata` | low-quality and doublet clusters removed; names harmonized with the single-cell atlas | `innwop_xenium_final_annotated_80epochs.h5ad`, `adata.h5ad` | `innwop_xenium_final_clean.h5ad` |
| `05_Macrophages_Fine_Annotation_Rapids` | monocytes and macrophages re-clustered on a GPU (20 neighbors, Leiden 0.8) and named | `innwop_xenium_final_clean.h5ad` | `innwop_xenium_m.h5ad` |
| `06_Fine_Annotation_Tcells_Rapids` | T cells re-clustered on a GPU (20 neighbors, Leiden 1.0); CD4 T cells (15 neighbors, Leiden 1.5) and CD8 and dividing T cells (30 neighbors, Leiden 0.8 and 0.5) again, and named | `innwop_xenium_final_clean.h5ad` | `innwop_xenium_t_cells.h5ad`, `innwop_xenium_cd4.h5ad`, `innwop_xenium_cd8.h5ad` |
| `Add_Updated_Macrophage_Tcells` | the states of the two GPU notebooks added to the object | `innwop_xenium_final_clean.h5ad`, `innwop_xenium_m.h5ad`, `innwop_xenium_cd8.h5ad` | `innwop_xenium_final_updated_march.h5ad` |

### `3_niches/`

| notebook or script | what it does | reads | writes |
|---|---|---|---|
| `CellCharterFull_New` | at most 20,000 cells per section; Delaunay graph per section, longest 1 % of links removed, scVI latent aggregated over 3 neighbor layers; `ClusterAutoK` for 2 to 12 clusters (8 runs) | `INNWOP_Xenium/processed/innwop_xenium_final_clean.h5ad` | `INNWOP_Xenium/results/adata_cellcharter.h5ad` |
| `CellCharter_multiK_INNWOP` | the same graph and aggregation on all cells; one Gaussian mixture for each k from 5 to 10; composition, enrichment, neighborhood enrichment, treated against naive, shape metrics, maps per patient | `INNWOP_Xenium/processed/innwop_xenium_final_updated_march.h5ad` | `INNWOP_Xenium/results/adata_cellcharter_multiK.h5ad` |
| `Cellcharter_Finalize_Real` | the eight clusters of k = 8 named as niches from their composition (`niche`); neutrophils in the neutrophil niche per patient and per response group | `INNWOP_Xenium/results/adata_cellcharter_multiK.h5ad` | `INNWOP_Xenium/results/adata_cellcharter_k8_annotated.h5ad` |
| `patch_metrics.sh` | patches the NicheCompass metrics module once, so that missing edge probabilities count as 0.5 in the AUROC | the installed `nichecompass` package | `nichecompass/train/metrics.py` (and a backup) |
| `run_production.sh` with `run_nichecompass.py` | NicheCompass on all cells (batch job, GPU): gene programs from NicheNet and OmniPath, 50 epochs, section as covariate; neighbors, UMAP and Leiden 0.5 on its latent space | `INNWOP_Xenium/results/adata_cellcharter_all.h5ad`, `INNWOP_Xenium/nichecompass_aux/gene_programs/` | `INNWOP_Xenium/results/nichecompass_production/<run>/model/` (model and `adata.h5ad`), `.../figures/` |
| `submit_leiden_gpu.sh` with `run_leiden_gpu.py` | Leiden clustering of the NicheCompass latent graph on a GPU at resolutions 0.1 and 0.2 | `.../<run>/model/adata.h5ad` | `.../<run>/model/adata_leiden.h5ad` |
| `nichecompass_named_niches.py` | the Leiden 0.5 clusters named as niches; gene programs enriched in each niche; niche-to-niche communication of the combined programs | `.../<run>/model/` with `adata_leiden.h5ad` | `enriched_gps_per_named_niche.csv`, `gp_networks_all_combined.csv` |
| `nichecompass_export.py` | per cell the Leiden 0.5 cluster and UMAP; per cluster the mean activity of the enriched programs and the cell counts by cell type and response group | `.../<run>/model/adata_leiden.h5ad`, `enriched_gps_per_named_niche.csv` | standard output (`nichecompass_cells.npz`, `nichecompass_tables.json`) |
| `Neighboorhoods_to_adata` | the CellCharter and NicheCompass niches and their colors added to the annotated object; NicheCompass names and colors in the style of the CellCharter ones | `INNWOP_Xenium/processed/innwop_xenium_final_updated_march.h5ad`, `INNWOP_Xenium/results/adata_cellcharter_k8_annotated.h5ad`, `INNWOP_Xenium/results/adata_nichecompass.h5ad` | `INNWOP_Xenium/results/innwop_xenium_with_niches.h5ad`, `*_patched.h5ad` copies of the two niche files |

`<run>` is the time-stamped folder that `run_nichecompass.py` creates; it is set by hand in the three later scripts.

### `4_figure_pictures/`

| script | what it does | reads | writes |
|---|---|---|---|
| `xenium_figure_pictures.py` | functions that cut the H&E, stain and cell-outline pictures of the Xenium fields of Figure 4 | raw instrument output and H&E scans (not public) | the pictures |

In the bundle, sections carry `section_id` and `patient_id`. The NicheCompass export (per cell: Leiden cluster at
resolution 0.5 and UMAP; per cluster: mean activity of the 66 programs enriched in a named niche) and the two tables
of `nichecompass_named_niches.py`, matched to the 2,381,720 cells of the object, are
`precomputed/30_spatial_niches/nichecompass_*.parquet` (used by `analyses/30_spatial_niches/20_nichecompass.ipynb`).

## Renamed and pooled states

These notebooks name three states that the object of the data bundle renames or pools: `Neutrophils low`
(`02_Fine_Annotation_Neutrophils`, `06_Fine_Annotation_Tcells`) is counted with `Neutrophils`, `Ciliated`
(`04_Fine_Annotation_Epithelial`) with `Epithelial`, and `DC_cDC3` (`05_Fine_Annotation_Myeloid`) is named
`Epithelial_SPIB` and moved to the epithelium. `11_Harmonize_Spatialdata` shows the names as they were at the time.
The changes are a step of `analyses/03_annotation/22_xenium_cell_states`, driven by
[`tables/annotation/xenium_state_renames.csv`](../../../tables/annotation/xenium_state_renames.csv).

## Where it ran and software

The cluster of step 01; scVI, NicheCompass and GPU Leiden on NVIDIA A100 nodes. The pictures were cut on a
workstation in the main environment of this repository.

| software | version | recorded in |
|---|---|---|
| Xenium Onboard Analysis | 4.0.1 | instrument files |
| SpatialData, spatialdata-io, scanpy (concatenation of the slides) | 0.2.3, 0.1.5, 1.9.8 | specification file of the environment |
| scvi-tools, scanpy, PyTorch (scVI integration) | 1.1.6, 1.10.4, 2.3.1 | packages of the notebook environment |
| scanpy, squidpy, SpatialData (annotation) | 1.11.4, 1.6.5, 0.5.0 | same |
| CellCharter | 0.3.5 (with torchgmm 0.1.3, squidpy 1.6.5, scvi-tools 1.4.0) | same |
| NicheCompass | 0.3.1 (PyTorch 2.0.0) | same |

## Output in the data bundle

- `objects/xenium_pipeline_output.h5ad`: integrated object, 2,533,472 cells.
- `precomputed/03_annotation/`: annotation and CellCharter clusters.
- `objects/xenium.h5ad` (log-normalized `X`, `layers["counts"]`, cell types and states, `niche`), `objects/xenium_cells.parquet`.
- `assets/xenium/`: pictures of the Xenium fields of Figure 4; frames and outlines in `precomputed/30_spatial_niches/`.
- `objects/xenium_cell_outlines.parquet`.
