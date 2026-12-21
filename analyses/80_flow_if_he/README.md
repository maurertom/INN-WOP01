# 80 Flow cytometry, immunofluorescence and H&E

Blood and tissue flow cytometry, immunofluorescence (vessel coverage, PD-L1 on neutrophils) and H&E (lymphocytes and
tertiary lymphoid structures, TLS). Results go to `results/80_flow_if_he/`.

| notebook | what it does | reads | writes | run time | panels |
|---|---|---|---|---|---|
| `01_blood_flow.ipynb` | CD8 and CD4 T-cell counts in blood at T1, T3 and T4 by response; leukocyte composition | `tables/flow/blood.csv`, `tables/flow/blood_composition.csv`, `tables/patients.csv` | `blood_t_cells_*.parquet`, `blood_leukocyte_composition.parquet` | 3 s | S12F; S14D, E; S16E |
| `02_tissue_flow.ipynb` | HLA-DR+ neutrophils in tumors; composition of adjacent lung and tumor; lymphoid cells against scRNA-seq | `tables/flow/tissue.csv`, `tables/flow/tissue_composition_long.csv`, `tables/patients.csv`, atlas labels | `tumor_*.parquet`, `adjacent_lung_*.parquet`, `tissue_*.parquet` | 12 s | Figure 5F; S6C; S13A, B; S24B |
| `03_immunofluorescence.ipynb` | aSMA coat of CD31+ vessels by arm; anti-PD-L1 signal on CD66b+ neutrophils by response | `tables/if/cd31_asma_compartments.csv`, `tables/if/pdl1_cd66b_readouts.csv`, `tables/patients.csv` | `cd31_asma_*.parquet`, `pdl1_cd66b_*.parquet` | 3 s | Figure 2K; Figure 6F |
| `04_he_readouts.ipynb` | lymphocytes and TLS in the tumor bed, naive against treated | tables/patients.csv, precomputed/80_flow_if_he/he_slide_readouts.csv | he_tumor_bed_per_patient.parquet, he_tumor_bed_tests.parquet | 3 s | Figure 2D |

`20_response/16_blood_vs_tumor_cd8` reads the blood table of `01`. The H&E and immunofluorescence pictures of the figures
are in `assets/he/` and `assets/if/`. The H&E read-outs come from `analyses/05_he_whole_slide/cohort_run/`. Main
environment.
