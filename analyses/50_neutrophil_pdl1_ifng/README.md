# 50 Neutrophil PD-L1 and IFN-gamma

Which cells carry the tumor's *CD274* (PD-L1); *CD274* in tumor-associated neutrophils against the IFN-gamma of T and NK
cells, in three external cohorts and in the Xenium sections.
Results go to `results/50_neutrophil_pdl1_ifng/`.

| notebook | what it does | reads | writes | run time | panels |
|---|---|---|---|---|---|
| `01_cd274_ifng_by_cell_state.ipynb` | *CD274* and *IFNG* per cell state and patient; *IFNG* in CD8 Tex | `02_atlas_overview/atlas_cells.parquet` | `state_expression_per_patient.parquet`, `cd274_state_ranking.csv`, `ifng_state_ranking.csv`, `cd8_tex_ifng_per_patient.csv` | 3 s | Figure 6B, G, H |
| `02_cd274_sources.ipynb` | neutrophil *CD274*; each state's share of tumor *CD274* | atlas, `precomputed/50_neutrophil_pdl1_ifng/gse207422_shared_genes.csv` | `neutrophil_cd274_per_patient.csv`, `cd274_share_by_state.csv` | 17 s | Figure 6D, E; S25C |
| `03_neutrophil_checkpoints.ipynb` | *CD274* per neutrophil state; checkpoint ligands in TANs | atlas | `neutrophil_cd274_by_state_*.csv`, `tan_checkpoints_*.csv` | 12 s | S25A; S26A |
| `04_ifng_dose.ipynb` | *CD274* in TAN MHC-II against the IFN-gamma supply | atlas, `02_atlas_overview/pseudobulk_by_compartment.h5ad` | `ifng_dose_per_patient.csv`, `ifng_dose_null.csv`, `ifng_dose_test.csv` | 6 s | Figure 6J; S26C, D |
| `05_external_cohorts.ipynb` | neutrophil *CD274* by response in three cohorts; recurrence in GSE243013 | `precomputed/50_neutrophil_pdl1_ifng/`; optional `external/` table | `external_cd274_*.csv`, `gse243013_recurrence_*.csv` | 3 s | Figure 6K |
| `06_progression.ipynb` | *CD274*+ TANs by progression after surgery | `tables/clinical.csv`, `02_atlas_overview/atlas_cells.parquet` | `cd274_tans_by_progression.csv` | 3 s | Figure 6L |
| `20_neutrophil_abundance_and_tan_mhc2.ipynb` | neutrophils per tumor; ligands and class II genes of TAN MHC-II | atlas, `02_atlas_overview/atlas_cells.parquet`, `02_atlas_overview/neutrophil_cells.parquet`, `ifng_dose_*.csv`, `tables/samples.csv` | `neutrophil_abundance_*.csv`, `tan_mhc2_*.csv` | 14 s | S25F; S28A |
| `21_cd274_by_compartment.ipynb` | *CD274* per immune compartment | atlas, `02_atlas_overview/atlas_cells.parquet` | `cd274_by_compartment_*.csv` | 13 s | S25E; S26B; S27A; S28B |
| `22_interferon_class.ipynb` | type I against type II interferon in neutrophil states | atlas, `objects/compartments/neutrophils.parquet`, `tables/samples.csv`, gene sets | `interferon_*.csv` | 11 s | S25B, D |
| `23_ifng_by_t_nk_state.ipynb` | *IFNG* in T- and NK-cell states; CD8 Tex share and supply | atlas, `02_atlas_overview/atlas_cells.parquet`, `02_atlas_overview/pseudobulk_by_compartment.h5ad` | `ifng_*t_nk_state*.csv`, `cd8_tex_share_and_supply*.csv` | 13 s | S26B |
| `24_ifng_dose_robustness.ipynb` | the dose association: by group, leave-one-out, other predictors and outputs | atlas, `02_atlas_overview/pseudobulk_by_compartment.h5ad`, `ifng_dose_*.csv` | `ifng_dose_*.csv`, `tan1_module*.csv`, `ifng_predictor_grid.csv`, `cd274_residual_*.csv` | 6 s | S26D, E; S27A |
| `25_external_cohort_sensitivity.ipynb` | GSE243013 neutrophils, dose association, recurrence; GSE207422 modules | `precomputed/50_neutrophil_pdl1_ifng/`; optional `external/` table | `gse243013_*.csv`, `gse207422_neutrophil_module*.csv` | 3 s | S28B, C |
| `26_gmcsf.ipynb` | *CD274* in TANs against delivered GM-CSF and IFN-gamma | atlas, `02_atlas_overview/pseudobulk_by_compartment.h5ad` | `gmcsf_*.csv` | 6 s | S27B |
| `27_neutrophils_near_t_cells.ipynb` | IFN-gamma response next to T cells (Xenium) | Xenium object, `30_spatial_niches/cell_table.parquet` | `xenium_gene_owners.csv`, `responder_neighbours.parquet`, `near_t_cells_*.csv` | 22 s | S27C, D, E, F |
| `28_cd274_neutrophils_in_situ.ipynb` | neighbors of *CD274*+ neutrophils; two example fields (Xenium) | `30_spatial_niches/cell_table.parquet`, `responder_neighbours.parquet`, `xenium_gene_owners.csv`, `tables/sections.csv` | `cd274_neutrophil_*.csv`, `cd274_rare_gene_null.csv`, `cd274_example_field*` | 14 s | S27C, D, E, F |

Needs `02_atlas_overview`; `27` and `28` need `30_spatial_niches`. Run `04` before `20` and `24`, and `27` before
`28`. Figure 6I and S26C are in `60_plasma_olink/07_interferon`, Figure 6F in `80_flow_if_he/03_immunofluorescence`.

Main environment, no `RECOMPUTE` switch. The external per-neutrophil tables (from `analyses/04_external_cohorts/` and
`analyses/00_upstream/05_external_cohorts/`) are in `precomputed/50_neutrophil_pdl1_ifng/`. The test of the
three response contrasts that `03`, `20`, `21` and `23` share is in `response_contrasts.py`.

`05` and `25` read recurrence-free survival and histology of GSE243013 from `1-s2.0-S0092867425002910-mmc5.csv`
(Liu et al., Cell 2025) in `external/` of the data folder when present, otherwise from the shipped columns.
