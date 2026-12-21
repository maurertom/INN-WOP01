# 01 Cohort and clinical data

Pathological response, imaging against response, the baseline table, and sex against clinical variables, tumor
composition and response read-outs. Results go to `results/01_cohort_clinical/`.

| notebook | what it does | reads | writes | run time | panels |
|---|---|---|---|---|---|
| `01_response_categories.ipynb` | pCR, MPR, pPR and NR from residual viable tumor | `tables/clinical.csv` | `response_categories.csv` | 3 s | Figure 1A, B, C, D, E |
| `02_imaging_agreement.ipynb` | iRECIST and metabolic response against MPR | `tables/clinical.csv` | `imaging_agreement.csv` | 4 s | S1E, F |
| `03_table_1.ipynb` | baseline characteristics of the treated patients | `tables/clinical.csv` | `table_1.csv`, `table_1_by_population.csv` | 3 s | Table 1 |
| `10_sex_clinical.ipynb` | women against men: baseline, stage, adverse events, imaging | `tables/clinical.csv`, `tables/patients.csv` | `sex.csv` and six `sex_*.csv` tables | 3 s | S3A, B |
| `11_sex_tumor_composition.ipynb` | tumor composition by sex | `02_atlas_overview/atlas_cells.parquet`, `sex.csv` | `sex_tumor_composition*.csv` | 6 s | S29A |
| `12_sex_response_readouts.ipynb` | response read-outs by sex; response effect within each sex | atlas, `02_atlas_overview/atlas_cells.parquet`, `02_atlas_overview/pseudobulk_by_compartment.h5ad`, `precomputed/80_flow_if_he/he_slide_readouts.csv`, `60_plasma_olink/module_eigenproteins.parquet`, `70_stool/patient_readouts.parquet`, gene sets | `sex_readouts*.csv`, `sex_stool*.csv` | 12 s | S29B, C, E |

`11` and `12` need `02_atlas_overview`; `12` also needs `60_plasma_olink/03_protein_modules` and
`70_stool/03_response`. S29D comes from `60_plasma_olink/08_sex_differences`. Main environment.
