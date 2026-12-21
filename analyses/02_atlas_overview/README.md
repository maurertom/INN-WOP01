# 02 Atlas overview

The per-cell atlas table, the pseudobulk of every tumor compartment, the marker statistics of the annotation, and
Table S1 and the samples per patient. Results go to `results/02_atlas_overview/`.

| notebook | what it does | reads | writes | run time | panels |
|---|---|---|---|---|---|
| `01_cell_table.ipynb` | per-cell table of the atlas, and the neutrophils on the UMAP of their compartment | atlas, `objects/compartments/neutrophils.parquet`, repo `cell_table_genes.csv` | `atlas_cells.parquet`, `neutrophil_cells.parquet` | 12 s | Figure 2B; Figure 3A; Figure 5A, C, E; Figure 6A, B, C, E, G; S4D; S5A, C; S24D; S25A; S28A |
| `02_pseudobulk_by_compartment.ipynb` | raw counts summed per sample for every tumor compartment | atlas | `pseudobulk_by_compartment.h5ad` | 15 s | input of the differential-expression notebooks |
| `03_marker_statistics.ipynb` | marker statistics per cell state in the atlas and the Xenium data; Xenium UMAP | atlas, Xenium object, Xenium cells, `tables/sections.csv`, repo `marker_genes.csv` | `marker_stats_atlas.parquet`, `marker_stats_xenium.parquet`, `granulocyte_marker_test.csv`, `xenium_umap.parquet`, `xenium_section_cells.parquet` | 19 s | S4A; S5A, B, C; S6A, B |
| `04_table_s1.ipynb` | baseline by arm and sample inventory of the single-cell cohort | tables/patients.csv, tables/clinical.csv | table_s1_baseline.csv | 4 s | S4C |
| `05_sample_overview.ipynb` | sample types and data modalities per patient | the same tables and `tables/flow/blood.csv` | `sample_overview.csv` | 3 s | S4B |

Run `01_cell_table` and `02_pseudobulk_by_compartment` before the notebooks that read them (`01_cohort_clinical`,
`10_treatment_effect`, `20_response`, `40_neutrophil_states`, `50_neutrophil_pdl1_ifng`). Main environment.
