# Tables

Small hand-made or frozen tables read from the repository (`iw.io.repo_table("...")`, `tl.gene_sets("...")`).

| file | content | read by |
|---|---|---|
| `marker_genes.csv` | the marker genes of the annotation dot plots, per platform (single-cell, Xenium), panel and block of cell types | `analyses/02_atlas_overview/03_marker_statistics`, `analyses/10_treatment_effect/54_endothelial_marker_genes`, `figures/supplement/annotation`, `figures/supplement/vessels_and_macrophages` |
| `cell_table_genes.csv` | the genes carried into the per-cell table of the atlas, their use and panels | `analyses/02_atlas_overview/01_cell_table` |
| `gene_sets/` | the gene sets scored in the analyses, one table per family | the analysis notebooks, through `tl.gene_sets("<file name>")` |
| [`annotation/`](annotation/README.md) | the cluster-to-label tables of the annotation, one per step, with the renamed and pooled labels (`label_renames.csv`, `neutrophil_pooling.csv`, `xenium_state_renames.csv`) and the states that are not analyzed (`excluded_states.csv`) | `analyses/03_annotation`; `excluded_states.csv` every analysis through `iw.io.excluded_states()`; three of them also `analyses/04_external_cohorts/01_gse207422_label_transfer` |
| `sccoda_tumor_references.csv` | the reference state of each scCODA contrast in tumor (treatment, response) | `analyses/10_treatment_effect/01_composition_sccoda`, `analyses/20_response/01_composition_sccoda`, `figures/figure_2/Figure_2`, `figures/figure_3/Figure_3` |
| `nichecompass_niches.csv` | the NicheCompass clusters and the niche each is named as | `analyses/30_spatial_niches/20_nichecompass` |
| `clinical/consort_screening.csv` | patients screened and the reasons for exclusion before inclusion, from the screening log of the trial | `figures/figure_1/Figure_1` (panel A) |
| `clinical/figure_1c_cases.csv` | the two example patients of Figure 1C: CT long-axis diameters measured by the radiologist on the images shown, and the reading of the FDG-PET/CT | `figures/figure_1/Figure_1` (panel C) |
| `radiomics/delta_model_cutoff.csv` | the Youden cut-off of the delta-radiomics model as fixed by the radiomics collaborators | `figures/figure_1/Figure_1` (panel E) |

## Gene sets

Every scored gene set is a frozen table in `gene_sets/`: membership tables (one row per set and gene, with a weight
where weighted) and panel tables (`*_pathway_panel.csv`, one row per set scored on a contrast, with label, block and
collection).

- public collections: MSigDB hallmarks (`hallmark.csv`), PROGENy footprints (`progeny_top500.csv`), Reactome and GO
  sets (`msigdb_selected.csv`, `msigdb_tcell.csv`, `reactome_plasma.csv`, `mhc_class_i_complex.csv`), CollecTRI
  regulons (`collectri_interferon_panel.csv`);
- published signatures: hypoxia (`hypoxia_signatures.csv`), interferon (`interferon_signatures.csv`), T cells
  (`tcell_signatures.csv`, `cd8_tex_states.csv`, `plasma_tcell_signatures.csv`), tumor microenvironment and source
  studies (`tme_signatures.csv`, `tme_signature_papers.csv`), malignant-cell contrast
  (`malignant_added_signatures.csv`);
- programs and panels declared before the response contrasts: T cells (`tcell_programs.csv`, `tcell_gene_panel.csv`,
  `tcell_pathway_panel.csv`), B and plasma cells (`bplasma_programs.csv`, `bplasma_gene_sets.csv`,
  `bplasma_pathway_panel.csv`), neutrophils (`neutrophil_programs.csv`, `neutrophil_pathway_panel.csv`,
  `neutrophil_state_identity.csv`), interferon class of the neutrophil states (`interferon_class_panel.csv`);
- derived from this atlas: neutrophil state markers (`neutrophil_state_signatures.csv`).

[`gene_sets/sources.csv`](gene_sets/sources.csv): content, source (publication, resource, version or call) and
license of every file. The gene sets of `gene_sets/` are Table S5 of the paper.
