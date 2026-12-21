# 10 Treatment effect

Treated against treatment-naive tumors: composition, epithelium and malignant cells, macrophages and endothelium, in
the single-cell data and the Xenium sections. Results go to `results/10_treatment_effect/`.

| notebook | what it does | reads | writes | run time | panels |
|---|---|---|---|---|---|
| `01_composition_sccoda.ipynb` | counts per sample and state; scCODA, one fit per reference state | atlas, `precomputed/10_treatment_effect/` | `state_counts_*`, `samples_*`, `fine_counts_*`, `cell_type_counts_*`, `sccoda_*.parquet` | 6 s | Figure 2C, K, M, N; S6C, E; S22A; S23A |
| `02_epithelial_states.ipynb` | epithelial states per sample and arm | `epithelial.parquet`, `atlas_cells.parquet`, `patients.csv`, `samples.csv` | `epithelial_*.parquet` | 4 s | Figure 2E; S8B |
| `03_malignant_hypoxia.ipynb` | 3CA hypoxia score and *VEGFA* in malignant cells | atlas, `samples.csv`, gene sets | `malignant_hypoxia_*.parquet` | 18 s | Figure 2F |
| `04_macrophages.ipynb` | monocyte and macrophage states; *CXCL9*, *SPP1* | `myeloid.parquet`, `atlas_cells.parquet`, `samples.csv` | `myeloid_cells.parquet`, `macrophage_*.parquet` | 4 s | Figure 2G, H |
| `05_endothelial_states.ipynb` | endothelial states and a gene panel per patient | atlas, `endothelial.parquet`, `atlas_cells.parquet`, `patients.csv`, `samples.csv` | `endothelial_*.parquet` | 6 s | Figure 2I, J; S10C, E, F |
| `30_epithelial_markers_and_copy_number.ipynb` | lineage markers; how well the copy-number pattern score separates the malignant label per sample | atlas, `epithelial.parquet`, `epithelial_copy_number_pattern.parquet` | `epithelial_marker_stats.csv`, `epithelial_copy_number_auroc*` | 50 s | S8A |
| `31_copy_number.ipynb` | copy-number pattern score (infercnvpy), and the same with the gene positions permuted | `precomputed/.../epithelial_copy_number_pattern*.parquet`; `RECOMPUTE`: atlas, `gene_positions.parquet` | `epithelial_copy_number_pattern.parquet` | 4 s | S8A |
| `32_malignant_cells_without_integration.ipynb` | unintegrated UMAP of the malignant cells | atlas, `epithelial.parquet`, `samples.csv` | `malignant_umap.parquet` | 96 s | S8C |
| `33_malignant_de.ipynb` | DESeq2 of malignant cells, histology-adjusted; gene sets | `pseudobulk_by_compartment.h5ad`, `patients.csv`, gene sets | `malignant_de*`, `malignant_gene_sets.csv` | 13 s | S8D, E |
| `34_antigen_processing_near_cd8.ipynb` | antigen processing by distance to CD8 T cells (Xenium) | Xenium object and cells, `cell_table.parquet`, `patients.csv` | `antigen_processing_*.parquet` | 14 s | S8G |
| `35_xenium_field_antigen_processing.ipynb` | one Xenium field, outlines and transcripts | Xenium object and cells, `cell_table.parquet`, `precomputed/10_treatment_effect/` | `antigen_processing_field_*` | 9 s | S8F |
| `36_hu_cohort_malignant.ipynb` | MHC class I, *NLRC5*, hypoxia; this study and GSE207422 | atlas, `precomputed/.../gse207422_*`, gene sets | `malignant_mhc1_hypoxia_per_patient.csv` | 10 s | S11E |
| `37_metabolic_tasks.ipynb` | scCellFie task scores by arm | atlas, `precomputed/.../metabolic_task_scores.parquet` | `metabolic_task_tests.csv` | 5 s | S8H |
| `40_paired_biopsies.ipynb` | biopsy against resection, eight patients | `atlas_cells.parquet` | `paired_biopsy_*.parquet` | 4 s | S6C, D; S7A |
| `41_hu_cohort_composition.ipynb` | tumor composition, this study and GSE207422 | `precomputed/.../gse207422_joint_tumor_counts.parquet` | `hu_cohort_tumor_composition.parquet` | 3 s | S9B |
| `42_milo_treatment.ipynb` | Milo neighborhoods in tumors | `precomputed/.../milo_treatment_tumor.csv`, `atlas_cells.parquet` | `milo_treatment_*.parquet` | 4 s | S6E |
| `44_xenium_example_sections.ipynb` | two example sections | Xenium cells, `sections.csv` | `xenium_example_section*` | 7 s | S7A; S11D |
| `45_tumor_vegfa_vessel_distance.ipynb` | tumor *VEGFA* by distance to the nearest vessel (Xenium) | Xenium object and cells, `cell_table.parquet`, `patients.csv` | `tumor_vegfa_vessel_profile.parquet`, `tumor_vessel_distance_*.parquet` | 11 s | S11D |
| `50_tumor_vs_lung_composition.ipynb` | endothelial and myeloid states, tumor against adjacent lung | `atlas_cells.parquet` | `tumor_vs_lung_*` | 3 s | S9A |
| `51_hu_cohort_endothelium_and_myeloid.ipynb` | endothelial and myeloid states, three regimens | `precomputed/.../gse207422_joint_fine_counts.parquet` | `hu_cohort_*` | 4 s | S9D; S10A, D, E; S11B |
| `52_vascular_gene_score.ipynb` | vascular normalization score | atlas, `atlas_cells.parquet` | `vascular_score_*.csv` | 10 s | S11B, C |
| `53_spp1_tam_angiogenic_ec.ipynb` | SPP1+ macrophages against angiogenic EC per tumor | `atlas_cells.parquet`, `samples.csv` | `spp1_tam_angiogenic_ec*.csv` | 3 s | S9D |
| `55_angiogenic_ec_neighbors.ipynb` | 15 nearest neighbors of angiogenic EC (Xenium) | Xenium cells | `angiogenic_ec_neighbors_*.csv` | 6 s | S9C, E; S10A, B, E, F; S11A, C |
| `56_proximity_permutation.ipynb` | proximity of CXCL9+ and SPP1+ macrophages against matched cells of the same section (Xenium) | Xenium object and cells, `cell_table.parquet`, `patients.csv`, `sections.csv` | `macrophage_pole_proximity_*.csv` | 2 min | S10B |
| `57_endothelium_epithelium_field.ipynb` | endothelium and epithelium in one section | Xenium cells, `precomputed/10_treatment_effect/` | `endothelium_epithelium_field_*` | 7 s | S10E |
| `58_macrophage_cd8_distance.ipynb` | CXCL9+ and SPP1+ macrophages to CD8 T cells (Xenium) | Xenium cells | `macrophage_cd8_distance_*.csv` | 4 s | S9E |
| `60_vegfa_by_cell_state.ipynb` | *VEGFA* transcripts per tumor and cell state | atlas | `vegfa_by_cell_state.parquet` | 59 s | S9C |

Inputs: `02_atlas_overview` (per-cell table, pseudobulk) and `30_spatial_niches/01_cell_table`. The count tables of
`01` are read by `40_neutrophil_states`. Main environment; `31_copy_number` with `RECOMPUTE = True` runs in the
copy-number environment ([`envs/README.md`](../../envs/README.md)).

| notebook | `RECOMPUTE = True` | cost |
|---|---|---|
| `01_composition_sccoda.ipynb` | refits the scCODA sweep (55 models) | about 2.5 h with 10 workers |
| `31_copy_number.ipynb` | reruns infercnvpy per patient and tissue | about 6 min, 22 GB |
| `42_milo_treatment.ipynb` | refits Milo on all tumor cells | |

Otherwise the fits in `precomputed/10_treatment_effect/` are read.
