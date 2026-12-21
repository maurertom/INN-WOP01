# 60 Plasma proteomics

Change of the plasma proteome (Olink Reveal, 1,034 proteins) from baseline (T1) to before surgery (T3) in the
treated patients: proteins, modules and pathways, and their relation to response and sex. Results go to `results/60_plasma_olink/`.

| notebook | what it does | reads | writes | run time | panels |
|---|---|---|---|---|---|
| `01_sample_overview.ipynb` | samples per time point and response group, paired patients, present values per protein; the three plasma tables agree | `tables/olink/*.csv` | nothing | 3 s | none |
| `02_protein_change.ipynb` | paired change of every protein, T1 to T3; G-CSF and granulocyte proteins by response | `tables/olink/*.csv` | `protein_paired_change.parquet`, `granulocyte_proteins_by_response.parquet` | 3 s | Figure 2L, M; S12A, B; S24C |
| `03_protein_modules.ipynb` | co-expression modules of the proteins and the change of their eigenproteins | `tables/olink/*.csv` | `protein_modules.parquet`, `module_eigenproteins.parquet`, `module_protein_correlation.parquet`, `module_paired_change.parquet` | 6 s | Figure 2N; S12B, C; S18E; S29B, C, D |
| `05_pathway_activity.ipynb` | PROGENy, hallmark and Reactome activity per sample and its change | `tables/olink/*.csv`, gene sets | `pathway_paired_change.parquet` | 4 s | S12D; S18C |
| `06_module_change_by_response.ipynb` | module change within and between MPR and non-MPR | `module_eigenproteins.parquet` | `module_change_by_response.parquet` | 3 s | S18E |
| `07_interferon.ipynb` | plasma IFN-gamma and interferon scores by response | `tables/olink/*.csv`, gene sets | `plasma_ifng*.parquet`, `interferon_*.parquet` | 4 s | Figure 6I; S26C |
| `08_sex_differences.ipynb` | proteins at baseline and modules by sex | `tables/olink/*.csv`, `tables/clinical.csv`, `protein_modules.parquet`, `module_eigenproteins.parquet` | `protein_sex_baseline.parquet`, `module_sex.parquet` | 4 s | S29D |

Run `03` before `06` and `08`. Patients are resampled and jittered
in the `order` of `tables/olink/samples.csv`. Main environment. S12E is a picture in `assets/plasma/`.
