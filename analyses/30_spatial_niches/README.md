# 30 Spatial niches

Composition of the eight CellCharter niches of the Xenium sections, niches and cell types by group, neutrophils by
niche and by distance to vessels, and lymphoid aggregates by arm. Results go to `results/30_spatial_niches/`.

| notebook | what it does | reads | writes | run time | panels |
|---|---|---|---|---|---|
| `01_cell_table.ipynb` | one row per Xenium cell: section, labels, niche, position, 183 genes | Xenium object and cells | `cell_table.parquet` | 32 s | Figure 4A, B, C, D, I |
| `02_lymphoid_aggregates.ipynb` | lymphoid aggregates: calls, grades, burden by arm, surroundings | `cell_table.parquet`, `patients.csv`, `sections.csv` | `aggregates.parquet`, `aggregate_*` | 75 s | S7C; S16G, H; S21B, C |
| `03_niche_composition.ipynb` | cell types per niche, state enrichment, shares per patient | `cell_table.parquet` | `cell_counts.parquet`, `niche_*.csv`, `share*.csv`, `neutrophils_in_niche_per_patient.csv` | 6 s | Figure 4E, F, G, L; S6C; S19C, D; S20A; S21A |
| `04_niche_pathways.ipynb` | PROGENy and hallmark activity per niche; gene ownership | Xenium object and cells, gene sets | `niche_pathway_*`, `gene_ownership.csv` | 12 s | Figure 4H; S20B |
| `05_neutrophils_by_niche.ipynb` | neutrophil markers, state signatures and NAN-to-TAN axis per niche | Xenium cells, `gene_ownership.csv`, gene sets | `neutrophil_gene*.csv`, `neutrophil_state_scores.csv`, `neutrophil_axis_*.csv` | 8 s | Figure 4I; S20B; S21A |
| `06_vessel_distance.ipynb` | neutrophil distance to the nearest vessel against the axis; surroundings of the neutrophil niche | `cell_table.parquet`, outputs of `05` | `neutrophil_vessel_distance.parquet`, `vessel_distance_by_niche.csv`, `axis_*.csv`, `neutrophil_surroundings_*.csv` | 8 s | Figure 4J, K; S19C; S20A; S21B, C |
| `20_nichecompass.ipynb` | NicheCompass niches by group and section, cell types, SPP1 communication, gene programs | `precomputed/30_spatial_niches/nichecompass_*.parquet`, `cell_table.parquet` | `nichecompass_*` | 9 s | S19A |

Run `01` first, `04` before `05`, `05` before `06`. `20` needs `01` and the NicheCompass tables of the bundle (model:
`analyses/00_upstream/03_xenium_object_and_niches/3_niches/`). `02` thins counts with one
seeded draw, sections in the `order` of `tables/sections.csv`.

Main environment; no `RECOMPUTE` switch. Pictures of Figure 4B, C and the cells of the example fields are in
`assets/xenium/` and `precomputed/30_spatial_niches/` (cut in
`analyses/00_upstream/03_xenium_object_and_niches/4_figure_pictures/`); all outlines are in `objects/`.
