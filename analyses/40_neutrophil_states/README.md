# 40 Neutrophil states

Tumor neutrophil states: markers, pathways, RNA velocity and pseudotime, MPR against non-MPR, and the TAN burden.
Results go to `results/40_neutrophil_states/`.

| notebook | what it does | reads | writes | run time | panels |
|---|---|---|---|---|---|
| `01_state_identity.ipynb` | marker genes and 35 pathway, regulon and gene-set scores per state | atlas, `02_atlas_overview/neutrophil_cells.parquet`, gene sets | `state_marker_genes.parquet`, `state_identity_scores.parquet`, `state_identity_summary.parquet` | 14 s | Figure 5B, D |
| `02_state_composition.ipynb` | state composition of tumor neutrophils in three denominators | atlas, `02_atlas_overview/neutrophil_cells.parquet` | `state_composition.parquet`, `state_composition_tests.csv` | 4 s | Figure 5A, E; S23B |
| `03_differential_expression.ipynb` | DESeq2 of tumor neutrophils, MPR against non-MPR | atlas, gene sets | `neutrophil_de.parquet`, `neutrophil_de_samples.csv` | 15 s | Figure 5H |
| `04_pathways.ipynb` | 84 gene sets on the Wald statistics, with matched random sets and ownership | `neutrophil_de.parquet`, `02_atlas_overview/pseudobulk_by_compartment.h5ad`, gene sets | `neutrophil_pathways.parquet` | 56 s | Figure 5I |
| `05_rna_velocity.ipynb` | steady-state and dynamical velocity; velocity-directed PAGA | `precomputed/40_neutrophil_states/` (velocity); with `RECOMPUTE`: `objects/neutrophil_velocity.h5ad` | `velocity_cells.parquet`, `velocity_genes.parquet`, `paga_transitions.csv` | 3 s | Figure 5C, E, F, G, H, I; S24D |
| `06_pseudotime.ipynb` | diffusion pseudotime and Palantir; per-sample positions and tests; heat-map genes | `objects/neutrophil_velocity.h5ad`, `precomputed/40_neutrophil_states/pseudotime_cells.parquet`, `velocity_cells.parquet`, `velocity_genes.parquet` | `pseudotime_*` | 15 s | Figure 5G; S24E |
| `20_augur.ipynb` | Augur, MPR against non-MPR, per cell type and per state | `precomputed/40_neutrophil_states/augur_*.csv`, `10_treatment_effect/fine_counts_tumor.parquet`, `10_treatment_effect/samples_tumor.parquet`; with `RECOMPUTE`: atlas | `augur_cell_types.csv`, `augur_cell_states.csv` | 3 s | S22A |
| `21_milo_response.ipynb` | Milo neighborhoods of treated tumors, MPR against non-MPR | `precomputed/40_neutrophil_states/milo_response_tumor.csv`, `02_atlas_overview/atlas_cells.parquet`, atlas labels | `milo_response_tumor.parquet`, `milo_response_by_state.parquet` | 5 s | S23A |
| `22_cycling.ipynb` | cycling neutrophils per state | atlas, `objects/compartments/neutrophils.parquet` | `cycling_by_state.csv` | 10 s | S22B |
| `23_composition_by_tissue.ipynb` | states in tumor and adjacent lung, two denominators | `10_treatment_effect/fine_counts_*`, `10_treatment_effect/samples_*` | `state_composition_by_tissue.parquet`, `state_composition_by_*` | 3 s | S22D; S24A |
| `24_tan_burden_controls.ipynb` | TAN share against tumor content and without one patient | `10_treatment_effect/fine_counts_tumor.parquet`, `10_treatment_effect/samples_tumor.parquet` | `tan_burden_*.csv`, `tan_vs_malignant_spearman.csv` | 3 s | S23B |
| `25_paired_biopsies.ipynb` | neutrophil states and *CD274* in paired biopsies and resections | `02_atlas_overview/neutrophil_cells.parquet` | `paired_biopsy_neutrophils.csv`, `paired_biopsy_composition.csv` | 3 s | S23C |
| `27_ligand_receptor.ipynb` | ligand-receptor repertoire of the states (LIANA) | `precomputed/40_neutrophil_states/liana_*`, `tables/samples.csv`; with `RECOMPUTE`: atlas | `ligand_receptor_*.parquet` | 12 s | S22C |
| `28_velocity_field_by_group.ipynb` | the projected velocity field, averaged per group | `velocity_cells.parquet`, `02_atlas_overview/neutrophil_cells.parquet` | `velocity_field_by_group.parquet` | 6 s | S24D |

Needs `02_atlas_overview`; `20`, `23` and `24` need `10_treatment_effect/01_composition_sccoda`. Run `05` before
`06` and `28`, and `03` before `04`.

| notebook | `RECOMPUTE = True` | cost |
|---|---|---|
| `05_rna_velocity.ipynb` | refits the velocity models and PAGA (velocity environment) | about 11 min |
| `06_pseudotime.ipynb` | recomputes diffusion pseudotime and Palantir (velocity environment) | about 1 min |
| `20_augur.ipynb` | reruns Augur on the treated tumors | |
| `21_milo_response.ipynb` | refits Milo on the treated tumors | |
| `27_ligand_receptor.ipynb` | reruns LIANA on every tumor sample | |

With `RECOMPUTE = False` every notebook reads `precomputed/40_neutrophil_states/` in the main environment. With
`RECOMPUTE = True`, `05` and `06` run in the velocity environment:

```bash
PYTHONPATH=src jupyter nbconvert --to notebook --execute --inplace \
    --ExecutePreprocessor.kernel_name=innwop01-velocity analyses/40_neutrophil_states/05_rna_velocity.ipynb
```

Environment and kernel: [`envs/README.md`](../../envs/README.md).
