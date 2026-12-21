# 08 Metabolic task scores of malignant cells

Metabolic task scores per malignant cell with scCellFie, averaged per tumor sample. The arms are compared in
`analyses/10_treatment_effect/37_metabolic_tasks.ipynb` (Figure S8H).

The script reads the data folder from the environment variable `INNWOP_DATA_DIR`.

## Files

| file | what it is |
|---|---|
| `sccellfie_rerun_cluster.py` | reads the malignant cells of the tumor samples from the epithelial object (`LUAD`, `LUAD MSLN`, `LUSC`, `Neuroendocrine`; counts in `X`), runs `sccellfie.run_sccellfie_pipeline`, averages task scores per sample and writes `task_scores_per_patient.csv` with per-task tests, system counts and a label-permutation null |
| `run_parameters.json` | the run record written by the script |

The paper uses `--graph stored --min-cells 1`: one pooled call on the stored scVI neighbor graph (k = 20), smoothing
`alpha = 0.33`, every sample with at least one malignant cell (43 samples, 22,293 cells). Only the per-sample task
scores are used.

## Software

SLURM job on the cluster of step 01, one CPU node. scCellFie 0.4.8. The task database (Recon2.2-based:
`Task-Info.csv`, `Task_by_Gene.csv`, `Rxn_by_Gene.csv`, `Task_by_Rxn.csv`, `Thresholds.csv`,
`Rxn-Info-Recon2-2.json`) was downloaded from the scCellFie repository at run time; MD5 sums in `run_parameters.json`.

## Output in the data bundle

Mean task score per sample and task (218 tasks, 43 samples) with system and subsystem, in
`precomputed/10_treatment_effect/metabolic_task_scores.parquet`.
