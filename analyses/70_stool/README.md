# 70 Stool

Change of the stool microbiome of the treated patients from T1 to T3, and MPR against non-MPR. The unit of every
test is the patient. Results go to `results/70_stool/`.

| notebook | what it does | reads | writes | run time | panels |
|---|---|---|---|---|---|
| `01_alpha_diversity.ipynb` | genus counts rarefied to the smallest library; Hill numbers and dominance | `tables/stool/` | `alpha_diversity.parquet` | 33 s | S17B |
| `02_treatment_change.ipynb` | T1 against T3: composition, alpha diversity, community shift, taxa, clades, co-abundance groups | `tables/stool/`, `alpha_diversity.parquet` | `genus_percent_of_reads.parquet`, `treatment_*.parquet`, `coabundance_*.parquet` | 11 s | S17A, B, C, D, E; S18A |
| `03_response.ipynb` | MPR against non-MPR: *Prevotella*-dominant stool, genera and species, community change and its direction | `tables/stool/`, `alpha_diversity.parquet` | `prevotella_*.parquet`, `response_*.parquet`, `shared_shift*.parquet`, `patient_readouts.parquet` | 6 s | Figure 3N, O; S17C, E, F; S18A, B, D |
| `04_plasma_granulopoiesis.ipynb` | Plasma granulopoiesis proteins and the stool groups | tables/olink/, prevotella_dominance.parquet | granulopoiesis_scores.parquet, granulopoiesis_proteins.parquet, granulopoiesis_tests.parquet | 3 s | S18C, D |

Run in order; `04` reads the stool groups of `03` and `tables/olink/*.csv`. Profiles come from `analyses/00_upstream/06_stool_profiling/`. Main environment.
