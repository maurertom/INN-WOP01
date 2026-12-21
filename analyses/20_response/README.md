# 20 Response

MPR (pCR included) against non-MPR tumors in the treated patients: cell-state composition, T-cell states and
programs, B and plasma cells, and triads of mature dendritic cells and T cells and plasma cells in the Xenium
sections. Results go to
`results/20_response/`.

| notebook | what it does | reads | writes | run time | panels |
|---|---|---|---|---|---|
| `01_composition_sccoda.ipynb` | scCODA, MPR against non-MPR, one fit per reference state | atlas, `precomputed/20_response/` (scCODA fits) | `state_counts_*`, `samples_*`, `sccoda_reference_ranking.parquet`, `sccoda_response.parquet` | 6 s | Figure 3B; S13C |
| `10_tcell_composition.ipynb` | cell types and T-cell states per response group | `02_atlas_overview/atlas_cells.parquet` | `atlas_composition_by_response.csv`, `tcell_state_composition.csv`, `tcell_states_per_sample.parquet`, `tcell_states_tests.parquet` | 3 s | Figure 3A, C, D, E; S13E |
| `11_tcell_substates.ipynb` | terminal CD8 Tex and CCR8-high Tregs, on clusters of re-embeddings | `precomputed/20_response/`, `02_atlas_overview/atlas_cells.parquet`, gene sets; with `RECOMPUTE`: atlas | `tcell_umap.parquet`, `cd8_tex_cells.parquet`, `treg_cells.parquet`, `tcell_substate*` | 12 s | Figure 3C, F, G, H; S14C |
| `12_tcell_differential_expression.ipynb` | DESeq2 of tumor T cells and Tregs | atlas, `02_atlas_overview/pseudobulk_by_compartment.h5ad`, gene sets | `tcell_de.parquet`, `tcell_de_samples.csv` | 21 s | S14A |
| `13_tcell_pathways.ipynb` | gene-set activity on the T-cell Wald statistics | `tcell_de.parquet`, gene sets | `tcell_pathways.parquet`, `tcell_pathway_collections.parquet` | 25 s | S14B |
| `15_cell_states_vs_residual_tumor.ipynb` | every cell state against residual viable tumor | `02_atlas_overview/atlas_cells.parquet`, `tables/samples.csv` | `cd8_tem_vs_rvt.csv`, `cell_states_vs_rvt.parquet`, `cd8_tem_tex_vs_rvt.parquet` | 13 s | Figure 3E; S13D, E |
| `16_blood_vs_tumor_cd8.ipynb` | change of blood CD8 T cells against the tumor CD8 fraction | `80_flow_if_he/blood_t_cells_per_patient.parquet`, `02_atlas_overview/atlas_cells.parquet` | `blood_vs_tumor_cd8.parquet`, `blood_vs_tumor_cd8_stats.csv` | 3 s | S14E |
| `20_bplasma_differential_expression.ipynb` | DESeq2 of tumor B cells and plasma cells | atlas, gene sets | `bplasma_de.parquet`, `bplasma_de_samples.csv`, `bplasma_pseudobulk.h5ad` | 14 s | S15D; S16B, E, F, G, H |
| `21_bplasma_gene_sets.ipynb` | gene-set activity against matched random sets and permuted refits | `bplasma_de.parquet`, `bplasma_pseudobulk.h5ad`, `precomputed/20_response/bplasma_permutations_*`, gene sets | `bplasma_pathways.csv`, `bplasma_interferon_sets.csv` | 23 s | S16E |
| `22_bplasma_composition.ipynb` | B-lineage states, plasma cells and CD4 Tfh per tumor sample | `objects/compartments/b_plasma.parquet`, `02_atlas_overview/atlas_cells.parquet` | `bplasma_*`, `tfh_bplasma_*` | 5 s | Figure 3I, J, K |
| `23_isotype.ipynb` | isotype of plasma cells and B cells; plasma-cell *CCR10*; IgA to IgG ratio | atlas, `02_atlas_overview/atlas_cells.parquet` | `plasma_isotype_*`, `plasma_ccr10_*`, `bcell_isotype_*`, `iga_igg_ratio_*` | 36 s | Figure 3L; S16A, C, D |
| `26_interferon_per_patient.ipynb` | Type I interferon score per patient in T cells, B cells and plasma cells | atlas, bplasma_pseudobulk.h5ad, tcell_de.parquet, bplasma_de.parquet | interferon_scores_per_sample.parquet, interferon_score_tests.parquet, interferon_score_correlation.csv, interferon_score_genes.csv | 45 s | Figure 3M |
| `27_progenitor_triads.ipynb` | mature dendritic cells in a progenitor-like triad with CXCL13+ CD4 and TCF7+ CD8 T cells; CD8 T cells at triads (Xenium) | Xenium cells, `precomputed/20_response/triad_field_transcripts.parquet` | `triads_*`, `cd8_at_triads_*`, `triad_field*` | 39 s | S15A, B, C, D |
| `28_plasma_cells_in_situ.ipynb` | IgG and JCHAIN-high plasma cells per patient and around each plasma cell; two example sections (Xenium) | Xenium cells and outlines | `plasma_in_situ_*` | 6 s | S16B |

Needs `02_atlas_overview`; `16` needs `80_flow_if_he/01_blood_flow`; `26` runs after `12` and `20`; `27` and `28`
need `30_spatial_niches/01_cell_table`. S16G, H come from `30_spatial_niches`, S13A, B and S14D from
`80_flow_if_he`. Main environment.

| notebook | `RECOMPUTE = True` | cost |
|---|---|---|
| `01_composition_sccoda.ipynb` | refits the scCODA sweep (56 models) | about 1.5 h with 4 workers |
| `11_tcell_substates.ipynb` | rebuilds the two re-embeddings and their clusters | about 13 min |
| `21_bplasma_gene_sets.ipynb` | refits DESeq2 1,000 times per lineage with permuted labels | about 3 h |

With `RECOMPUTE = False` the notebooks read the shipped fits in `precomputed/20_response/`.
