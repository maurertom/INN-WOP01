# Figures

The figure notebooks draw from the tables in `results/` and small files of the bundle (tables, cell outlines in
`precomputed/`, pictures in `assets/`), never from the atlas or the Xenium object. Output goes to `results/figures/`.

The figure notebooks only draw. The analyses, fits and tests behind a panel are in the notebooks of `analyses/`,
which write the tables of `results/`; a figure notebook reads these tables and adds at most a summary that the panel
prints, such as a median or a test between the groups it shows. Most of the figure code places marks, labels and
keys in millimeters so that each panel matches the page of the paper, which is why it is long; it is not needed to
follow an analysis. The table below gives for every panel the result files and the notebook that writes them, and
[`docs/result_files.md`](../docs/result_files.md) lists every result file with its columns and types.

## How a figure is built

A main figure is one folder, `figure_<n>/`:

- `Figure_<n>.ipynb`: one draw function per panel; it places its axes in millimeters (`P.ax(left, top, width,
  height)`) and takes marks and sizes from `innwop.pl`, colors from `innwop.COLORS`.
- `panels.yaml`: the page (174 mm wide) and, per panel letter, its box `[left, top, width, height]` in mm from the top
  left, its title and file stem.
- `Figure_<n>_legend.md`: the legend, one paragraph per panel.

```python
import innwop as iw
from innwop import COLORS, LABELS, pl

FIG = pl.Figure()                     # reads panels.yaml and the legend beside the notebook
table = FIG.result("40_neutrophil_states/state_composition.parquet")

def draw_A(P):
    P.head("Neutrophil states")
    ax = P.ax(12, 6, 60, 30)
    ...

FIG.panel("A", draw_A)
FIG.finish()
```

A run writes to `results/figures/figure_<n>/` the page (`Figure_<n>.pdf`, `Figure_<n>.png` at 600 dpi), every panel
(`panels/Fig<n><letter>_<stem>.pdf` and `.png`) and `numbers.json`: per panel the numbers recorded with `FIG.record`,
the input files with a checksum, and the build checks (type size, text inside its panel, overlaps, page size, fonts).
`INNWOP_STRICT=1` makes a failed check stop the build. `FIG.check_legend` compares computed numbers with the legend.

| figure | subject | panels |
|---|---|---|
| [`figure_1/`](figure_1/) | pathological, metabolic and radiomic response | A-E |
| [`figure_2/`](figure_2/) | treated against treatment-naive tissue, H&E, immunofluorescence and plasma | A-N |
| [`figure_3/`](figure_3/) | MPR against non-MPR: immune cells and stool | A-O |
| [`figure_4/`](figure_4/) | spatial niches of the Xenium sections | A-L |
| [`figure_5/`](figure_5/) | neutrophil states, velocity and response | A-I |
| [`figure_6/`](figure_6/) | *CD274* in tumor neutrophils and the IFN-gamma supply | A-M |

## The supplement

1. Topic notebooks in `supplement/` (`cohort_clinical`, `annotation`, `plasma`, `response`, `niches`, ...) draw every
   panel on its own, under the id `<topic>/<name>`:

   ```python
   S = pl.PanelSet("plasma_olink")
   S.panel("granulocyte_module_by_response", draw, size_mm=(86, 70), title="Granulocyte module",
           legend="One paragraph.")
   S.finish()
   ```

   Output: `results/figures/supplement/panels/<topic>/<name>.pdf`, `.png`, `.json` (size, title, legend, numbers,
   checks) and `panels.json`. A legend refers to another panel as `{ref:<topic>/<name>}`.

2. [`supplement/supplement.yaml`](supplement/supplement.yaml) assigns panels to figures: title, main figure, page
   height and, per panel, letter, id and box in mm (`scale`, `size`, `closing`; `join: true` places a panel under the letter of the
   panel before it, an empty letter places it without one). `supplement/build_pages.ipynb`
   (`pl.compose_supplement()`) places the panels, writes letters and references, and writes
   `results/figures/supplement/Figure_S<n>.pdf` and `.png` (300 dpi), the legends
   (`results/figures/supplement/legends.md`) and `Supplementary_Figures.pdf`.
   A panel not built is a gray box with its id.

To renumber or regroup, edit `supplement.yaml` and rerun `build_pages.ipynb`.

## Which result file feeds which panel

Per panel of Figures 1 to 6 and S1 to S30: the result files its code reads and the analysis notebook (in `analyses/`) that writes them. Found by following the reads of each panel's code; a panel drawn in a section shared with its neighbors lists the files of that section. Panels not listed draw only from the bundle (pictures in `assets/`, tables in `tables/` and `precomputed/`). The README of each analysis folder gives the same link from the notebook's side.

| panel | result files | analysis notebook |
|---|---|---|
| Figure 1A | `01_cohort_clinical/response_categories.csv` | `01_cohort_clinical/01_response_categories` |
| Figure 1B | `01_cohort_clinical/response_categories.csv` | `01_cohort_clinical/01_response_categories` |
| Figure 1C | `01_cohort_clinical/response_categories.csv` | `01_cohort_clinical/01_response_categories` |
| Figure 1D | `01_cohort_clinical/response_categories.csv` | `01_cohort_clinical/01_response_categories` |
| Figure 1E | `01_cohort_clinical/response_categories.csv` | `01_cohort_clinical/01_response_categories` |
| Figure 2B | `02_atlas_overview/atlas_cells.parquet` | `02_atlas_overview/01_cell_table` |
| Figure 2C | `10_treatment_effect/samples_*.parquet`, `10_treatment_effect/sccoda_treatment.parquet`, `10_treatment_effect/state_counts_lung.parquet` | `10_treatment_effect/01_composition_sccoda` |
| Figure 2D | `80_flow_if_he/he_tumor_bed_per_patient.parquet`, `80_flow_if_he/he_tumor_bed_tests.parquet` | `80_flow_if_he/04_he_readouts` |
| Figure 2E | `10_treatment_effect/epithelial_cells.parquet` | `10_treatment_effect/02_epithelial_states` |
| Figure 2F | `10_treatment_effect/malignant_hypoxia_per_patient.parquet`, `10_treatment_effect/malignant_hypoxia_tests.parquet` | `10_treatment_effect/03_malignant_hypoxia` |
| Figure 2G | `10_treatment_effect/macrophage_state_tests.parquet`, `10_treatment_effect/myeloid_cells.parquet` | `10_treatment_effect/04_macrophages` |
| Figure 2H | `10_treatment_effect/macrophage_polarity_per_patient.parquet`, `10_treatment_effect/macrophage_polarity_tests.parquet` | `10_treatment_effect/04_macrophages` |
| Figure 2I | `10_treatment_effect/endothelial_cells.parquet`, `10_treatment_effect/endothelial_states_per_patient.parquet` | `10_treatment_effect/05_endothelial_states` |
| Figure 2J | `10_treatment_effect/endothelial_state_tests.parquet`, `10_treatment_effect/endothelial_states_per_patient.parquet` | `10_treatment_effect/05_endothelial_states` |
| Figure 2K | `10_treatment_effect/samples_*.parquet`, `10_treatment_effect/sccoda_treatment.parquet`, `80_flow_if_he/cd31_asma_per_patient.parquet`, `80_flow_if_he/cd31_asma_tests.parquet` | `10_treatment_effect/01_composition_sccoda`, `80_flow_if_he/03_immunofluorescence` |
| Figure 2L | `60_plasma_olink/protein_paired_change.parquet` | `60_plasma_olink/02_protein_change` |
| Figure 2M | `10_treatment_effect/samples_*.parquet`, `10_treatment_effect/sccoda_treatment.parquet`, `60_plasma_olink/protein_paired_change.parquet` | `10_treatment_effect/01_composition_sccoda`, `60_plasma_olink/02_protein_change` |
| Figure 2N | `10_treatment_effect/samples_*.parquet`, `10_treatment_effect/sccoda_treatment.parquet`, `60_plasma_olink/module_eigenproteins.parquet`, `60_plasma_olink/module_paired_change.parquet` | `10_treatment_effect/01_composition_sccoda`, `60_plasma_olink/03_protein_modules` |
| Figure 3A | `02_atlas_overview/atlas_cells.parquet`, `20_response/atlas_composition_by_response.csv` | `02_atlas_overview/01_cell_table`, `20_response/10_tcell_composition` |
| Figure 3B | `20_response/sccoda_response.parquet`, `20_response/state_counts_tumor.parquet` | `20_response/01_composition_sccoda` |
| Figure 3C | `20_response/tcell_state_composition.csv`, `20_response/tcell_umap.parquet` | `20_response/10_tcell_composition`, `20_response/11_tcell_substates` |
| Figure 3D | `20_response/tcell_states_per_sample.parquet`, `20_response/tcell_states_tests.parquet` | `20_response/10_tcell_composition` |
| Figure 3E | `20_response/cd8_tem_vs_rvt.csv`, `20_response/tcell_states_per_sample.parquet` | `20_response/10_tcell_composition`, `20_response/15_cell_states_vs_residual_tumor` |
| Figure 3F | `20_response/cd8_tex_cells.parquet`, `20_response/tcell_substates_per_sample.parquet`, `20_response/tcell_substates_tests.parquet` | `20_response/11_tcell_substates` |
| Figure 3G | `20_response/tcell_substates_per_sample.parquet`, `20_response/tcell_substates_tests.parquet`, `20_response/treg_cells.parquet` | `20_response/11_tcell_substates` |
| Figure 3H | `20_response/tcell_substates_per_sample.parquet` | `20_response/11_tcell_substates` |
| Figure 3I | `20_response/tfh_bplasma_correlation.csv`, `20_response/tfh_bplasma_per_sample.csv` | `20_response/22_bplasma_composition` |
| Figure 3J | `20_response/bplasma_pooled_counts.csv`, `20_response/bplasma_umap.parquet` | `20_response/22_bplasma_composition` |
| Figure 3K | `20_response/bplasma_state_tests.csv`, `20_response/bplasma_states_per_sample.csv` | `20_response/22_bplasma_composition` |
| Figure 3L | `20_response/plasma_isotype_per_sample.csv`, `20_response/plasma_isotype_tests.csv` | `20_response/23_isotype` |
| Figure 3M | `20_response/interferon_score_correlation.csv`, `20_response/interferon_score_tests.parquet`, `20_response/interferon_scores_per_sample.parquet` | `20_response/26_interferon_per_patient` |
| Figure 3N | `70_stool/prevotella_composition.parquet`, `70_stool/prevotella_dominance.parquet`, `70_stool/prevotella_dominance_test.parquet` | `70_stool/03_response` |
| Figure 3O | `70_stool/prevotella_composition.parquet`, `70_stool/shared_shift.parquet`, `70_stool/shared_shift_tests.parquet` | `70_stool/03_response` |
| Figure 4A | `30_spatial_niches/cell_table.parquet` | `30_spatial_niches/01_cell_table` |
| Figure 4B | `30_spatial_niches/cell_table.parquet` | `30_spatial_niches/01_cell_table` |
| Figure 4C | `30_spatial_niches/cell_table.parquet` | `30_spatial_niches/01_cell_table` |
| Figure 4D | `30_spatial_niches/cell_table.parquet` | `30_spatial_niches/01_cell_table` |
| Figure 4E | `30_spatial_niches/niche_composition.csv` | `30_spatial_niches/03_niche_composition` |
| Figure 4F | `30_spatial_niches/niche_state_enrichment.csv` | `30_spatial_niches/03_niche_composition` |
| Figure 4G | `30_spatial_niches/cell_counts.parquet` | `30_spatial_niches/03_niche_composition` |
| Figure 4H | `30_spatial_niches/niche_pathway_shown.csv`, `30_spatial_niches/niche_pathway_z.csv` | `30_spatial_niches/04_niche_pathways` |
| Figure 4I | `30_spatial_niches/cell_table.parquet`, `30_spatial_niches/neutrophil_genes_by_niche.csv` | `30_spatial_niches/01_cell_table`, `30_spatial_niches/05_neutrophils_by_niche` |
| Figure 4J | `30_spatial_niches/axis_by_niche.csv` | `30_spatial_niches/06_vessel_distance` |
| Figure 4K | `30_spatial_niches/axis_by_niche.csv` | `30_spatial_niches/06_vessel_distance` |
| Figure 4L | `30_spatial_niches/neutrophils_by_niche_per_patient.csv` | `30_spatial_niches/03_niche_composition` |
| Figure 5A | `02_atlas_overview/neutrophil_cells.parquet`, `40_neutrophil_states/state_composition.parquet` | `02_atlas_overview/01_cell_table`, `40_neutrophil_states/02_state_composition` |
| Figure 5B | `40_neutrophil_states/state_marker_genes.parquet` | `40_neutrophil_states/01_state_identity` |
| Figure 5C | `02_atlas_overview/neutrophil_cells.parquet`, `40_neutrophil_states/paga_transitions.csv`, `40_neutrophil_states/velocity_cells.parquet` | `02_atlas_overview/01_cell_table`, `40_neutrophil_states/05_rna_velocity` |
| Figure 5D | `40_neutrophil_states/state_identity_scores.parquet`, `40_neutrophil_states/state_identity_summary.parquet` | `40_neutrophil_states/01_state_identity` |
| Figure 5E | `02_atlas_overview/neutrophil_cells.parquet`, `40_neutrophil_states/paga_transitions.csv`, `40_neutrophil_states/state_composition.parquet` | `02_atlas_overview/01_cell_table`, `40_neutrophil_states/02_state_composition`, `40_neutrophil_states/05_rna_velocity` |
| Figure 5F | `40_neutrophil_states/paga_transitions.csv`, `80_flow_if_he/tumor_hla_dr_neutrophils_per_patient.parquet`, `80_flow_if_he/tumor_hla_dr_neutrophils_tests.parquet` | `40_neutrophil_states/05_rna_velocity`, `80_flow_if_he/02_tissue_flow` |
| Figure 5G | `40_neutrophil_states/paga_transitions.csv`, `40_neutrophil_states/pseudotime_boundary.csv`, `40_neutrophil_states/pseudotime_cells.parquet`, `40_neutrophil_states/pseudotime_heatmap.parquet` | `40_neutrophil_states/05_rna_velocity`, `40_neutrophil_states/06_pseudotime` |
| Figure 5H | `40_neutrophil_states/neutrophil_de.parquet`, `40_neutrophil_states/neutrophil_de_samples.csv`, `40_neutrophil_states/paga_transitions.csv` | `40_neutrophil_states/03_differential_expression`, `40_neutrophil_states/05_rna_velocity` |
| Figure 5I | `40_neutrophil_states/neutrophil_de_samples.csv`, `40_neutrophil_states/neutrophil_pathways.parquet`, `40_neutrophil_states/paga_transitions.csv` | `40_neutrophil_states/03_differential_expression`, `40_neutrophil_states/04_pathways`, `40_neutrophil_states/05_rna_velocity` |
| Figure 6A | `02_atlas_overview/atlas_cells.parquet` | `02_atlas_overview/01_cell_table` |
| Figure 6B | `02_atlas_overview/atlas_cells.parquet`, `50_neutrophil_pdl1_ifng/cd274_state_ranking.csv`, `50_neutrophil_pdl1_ifng/state_expression_per_patient.parquet` | `02_atlas_overview/01_cell_table`, `50_neutrophil_pdl1_ifng/01_cd274_ifng_by_cell_state` |
| Figure 6C | `02_atlas_overview/neutrophil_cells.parquet` | `02_atlas_overview/01_cell_table` |
| Figure 6D | `50_neutrophil_pdl1_ifng/neutrophil_cd274_per_patient.csv` | `50_neutrophil_pdl1_ifng/02_cd274_sources` |
| Figure 6E | `02_atlas_overview/atlas_cells.parquet`, `50_neutrophil_pdl1_ifng/cd274_share_by_state.csv` | `02_atlas_overview/01_cell_table`, `50_neutrophil_pdl1_ifng/02_cd274_sources` |
| Figure 6F | `80_flow_if_he/pdl1_cd66b_per_patient.parquet` | `80_flow_if_he/03_immunofluorescence` |
| Figure 6G | `02_atlas_overview/atlas_cells.parquet`, `50_neutrophil_pdl1_ifng/ifng_state_ranking.csv`, `50_neutrophil_pdl1_ifng/state_expression_per_patient.parquet` | `02_atlas_overview/01_cell_table`, `50_neutrophil_pdl1_ifng/01_cd274_ifng_by_cell_state` |
| Figure 6H | `50_neutrophil_pdl1_ifng/cd8_tex_ifng_per_patient.csv` | `50_neutrophil_pdl1_ifng/01_cd274_ifng_by_cell_state` |
| Figure 6I | `60_plasma_olink/plasma_ifng.parquet` | `60_plasma_olink/07_interferon` |
| Figure 6J | `50_neutrophil_pdl1_ifng/ifng_dose_per_patient.csv`, `50_neutrophil_pdl1_ifng/ifng_dose_test.csv` | `50_neutrophil_pdl1_ifng/04_ifng_dose` |
| Figure 6K | `50_neutrophil_pdl1_ifng/external_cd274_per_patient.csv`, `50_neutrophil_pdl1_ifng/external_cd274_tests.csv`, `50_neutrophil_pdl1_ifng/gse243013_recurrence_per_patient.csv`, `50_neutrophil_pdl1_ifng/gse243013_recurrence_test.csv` | `50_neutrophil_pdl1_ifng/05_external_cohorts` |
| Figure 6L | `50_neutrophil_pdl1_ifng/cd274_tans_by_progression.csv` | `50_neutrophil_pdl1_ifng/06_progression` |
| S1E | `01_cohort_clinical/imaging_agreement.csv` | `01_cohort_clinical/02_imaging_agreement` |
| S1F | `01_cohort_clinical/imaging_agreement.csv` | `01_cohort_clinical/02_imaging_agreement` |
| S3A | `01_cohort_clinical/sex_adverse_events.csv`, `01_cohort_clinical/sex_forest.csv` | `01_cohort_clinical/10_sex_clinical` |
| S3B | `01_cohort_clinical/sex_adverse_events.csv`, `01_cohort_clinical/sex_forest.csv` | `01_cohort_clinical/10_sex_clinical` |
| S4A | `02_atlas_overview/xenium_umap.parquet` | `02_atlas_overview/03_marker_statistics` |
| S4B | `02_atlas_overview/sample_overview.csv` | `02_atlas_overview/05_sample_overview` |
| S4C | `02_atlas_overview/table_s1_baseline.csv` | `02_atlas_overview/04_table_s1` |
| S4D | `02_atlas_overview/atlas_cells.parquet` | `02_atlas_overview/01_cell_table` |
| S5A | `02_atlas_overview/atlas_cells.parquet`, `02_atlas_overview/granulocyte_marker_test.csv` | `02_atlas_overview/01_cell_table`, `02_atlas_overview/03_marker_statistics` |
| S5B | `02_atlas_overview/marker_stats_atlas.parquet` | `02_atlas_overview/03_marker_statistics` |
| S5C | `02_atlas_overview/atlas_cells.parquet`, `02_atlas_overview/granulocyte_marker_test.csv` | `02_atlas_overview/01_cell_table`, `02_atlas_overview/03_marker_statistics` |
| S6A | `02_atlas_overview/xenium_umap.parquet` | `02_atlas_overview/03_marker_statistics` |
| S6B | `02_atlas_overview/xenium_section_cells.parquet`, `02_atlas_overview/xenium_umap.parquet` | `02_atlas_overview/03_marker_statistics` |
| S6C | `10_treatment_effect/cell_type_counts_tumor.parquet`, `10_treatment_effect/paired_biopsy_counts.parquet`, `10_treatment_effect/samples_tumor.parquet`, `30_spatial_niches/cell_counts.parquet`, `80_flow_if_he/tumor_flow_composition.parquet`, `80_flow_if_he/tumor_flow_composition_per_patient.parquet`, `80_flow_if_he/tumor_flow_composition_tests.parquet` | `10_treatment_effect/01_composition_sccoda`, `10_treatment_effect/40_paired_biopsies`, `30_spatial_niches/03_niche_composition`, `80_flow_if_he/02_tissue_flow` |
| S6D | `10_treatment_effect/paired_biopsy_change.parquet`, `10_treatment_effect/paired_biopsy_counts.parquet` | `10_treatment_effect/40_paired_biopsies` |
| S6E | `10_treatment_effect/milo_treatment_by_state.parquet`, `10_treatment_effect/milo_treatment_tumor.parquet`, `10_treatment_effect/samples_tumor.parquet` | `10_treatment_effect/01_composition_sccoda`, `10_treatment_effect/42_milo_treatment` |
| S7A | `10_treatment_effect/paired_biopsy_counts.parquet`, `10_treatment_effect/xenium_example_section_cells.parquet`, `10_treatment_effect/xenium_example_sections.csv` | `10_treatment_effect/40_paired_biopsies`, `10_treatment_effect/44_xenium_example_sections` |
| S7C | `30_spatial_niches/aggregate_area_per_section.csv`, `30_spatial_niches/aggregates.parquet`, `30_spatial_niches/aggregates_per_patient.parquet` | `30_spatial_niches/02_lymphoid_aggregates` |
| S8A | `10_treatment_effect/epithelial_copy_number_auroc.csv`, `10_treatment_effect/epithelial_copy_number_pattern.parquet`, `10_treatment_effect/epithelial_marker_stats.csv` | `10_treatment_effect/30_epithelial_markers_and_copy_number`, `10_treatment_effect/31_copy_number` |
| S8B | `10_treatment_effect/epithelial_composition.parquet`, `10_treatment_effect/epithelial_treatment_contrast.parquet` | `10_treatment_effect/02_epithelial_states` |
| S8C | `10_treatment_effect/malignant_umap.parquet` | `10_treatment_effect/32_malignant_cells_without_integration` |
| S8D | `10_treatment_effect/malignant_de.parquet`, `10_treatment_effect/malignant_de_samples.csv` | `10_treatment_effect/33_malignant_de` |
| S8E | `10_treatment_effect/malignant_gene_sets.csv` | `10_treatment_effect/33_malignant_de` |
| S8F | `10_treatment_effect/antigen_processing_field_cells.parquet`, `10_treatment_effect/antigen_processing_field_outlines.parquet`, `10_treatment_effect/antigen_processing_field_transcripts.parquet`, `10_treatment_effect/antigen_processing_field_window.csv` | `10_treatment_effect/35_xenium_field_antigen_processing` |
| S8G | `10_treatment_effect/antigen_processing_distance_profile.parquet`, `10_treatment_effect/antigen_processing_near_far_genes.parquet`, `10_treatment_effect/antigen_processing_near_far_partners.parquet`, `10_treatment_effect/antigen_processing_partner_tests.parquet` | `10_treatment_effect/34_antigen_processing_near_cd8` |
| S8H | `10_treatment_effect/metabolic_task_tests.csv` | `10_treatment_effect/37_metabolic_tasks` |
| S9A | `10_treatment_effect/tumor_vs_lung_compartments.parquet`, `10_treatment_effect/tumor_vs_lung_states.parquet`, `10_treatment_effect/tumor_vs_lung_tests.csv` | `10_treatment_effect/50_tumor_vs_lung_composition` |
| S9B | `10_treatment_effect/hu_cohort_tumor_composition.parquet` | `10_treatment_effect/41_hu_cohort_composition` |
| S9C | `10_treatment_effect/angiogenic_ec_neighbors_tests.csv`, `10_treatment_effect/vegfa_by_cell_state.parquet` | `10_treatment_effect/55_angiogenic_ec_neighbors`, `10_treatment_effect/60_vegfa_by_cell_state` |
| S9D | `10_treatment_effect/hu_cohort_endothelial_states.parquet`, `10_treatment_effect/hu_cohort_endothelium_share.parquet`, `10_treatment_effect/spp1_tam_angiogenic_ec.csv`, `10_treatment_effect/spp1_tam_angiogenic_ec_tests.csv` | `10_treatment_effect/51_hu_cohort_endothelium_and_myeloid`, `10_treatment_effect/53_spp1_tam_angiogenic_ec` |
| S9E | `10_treatment_effect/angiogenic_ec_neighbors_per_patient.csv`, `10_treatment_effect/angiogenic_ec_neighbors_tests.csv`, `10_treatment_effect/macrophage_cd8_distance_per_patient.csv`, `10_treatment_effect/macrophage_cd8_distance_test.csv` | `10_treatment_effect/55_angiogenic_ec_neighbors`, `10_treatment_effect/58_macrophage_cd8_distance` |
| S10A | `10_treatment_effect/angiogenic_ec_neighbors_tests.csv`, `10_treatment_effect/hu_cohort_myeloid_states.parquet`, `10_treatment_effect/hu_cohort_myeloid_tests.csv` | `10_treatment_effect/51_hu_cohort_endothelium_and_myeloid`, `10_treatment_effect/55_angiogenic_ec_neighbors` |
| S10B | `10_treatment_effect/angiogenic_ec_neighbors_tests.csv`, `10_treatment_effect/macrophage_pole_proximity_tests.csv`, `10_treatment_effect/macrophage_pole_proximity_tests_treated.csv` | `10_treatment_effect/55_angiogenic_ec_neighbors`, `10_treatment_effect/56_proximity_permutation` |
| S10C | `10_treatment_effect/endothelial_cells.parquet` | `10_treatment_effect/05_endothelial_states` |
| S10D | `10_treatment_effect/hu_cohort_endothelial_kruskal.csv`, `10_treatment_effect/hu_cohort_endothelial_pairwise.csv`, `10_treatment_effect/hu_cohort_endothelial_states.parquet`, `10_treatment_effect/hu_cohort_endothelium_share.parquet` | `10_treatment_effect/51_hu_cohort_endothelium_and_myeloid` |
| S10E | `10_treatment_effect/angiogenic_ec_neighbors_per_patient.csv`, `10_treatment_effect/angiogenic_ec_neighbors_tests.csv`, `10_treatment_effect/endothelial_cells.parquet`, `10_treatment_effect/endothelium_epithelium_field_cells.parquet`, `10_treatment_effect/endothelium_epithelium_field_outlines.parquet`, `10_treatment_effect/endothelium_epithelium_field_window.csv`, `10_treatment_effect/hu_cohort_endothelial_states.parquet`, `10_treatment_effect/hu_cohort_endothelium_share.parquet` | `10_treatment_effect/05_endothelial_states`, `10_treatment_effect/51_hu_cohort_endothelium_and_myeloid`, `10_treatment_effect/55_angiogenic_ec_neighbors`, `10_treatment_effect/57_endothelium_epithelium_field` |
| S10F | `10_treatment_effect/angiogenic_ec_neighbors_per_patient.csv`, `10_treatment_effect/angiogenic_ec_neighbors_tests.csv`, `10_treatment_effect/endothelial_gene_tests.parquet` | `10_treatment_effect/05_endothelial_states`, `10_treatment_effect/55_angiogenic_ec_neighbors` |
| S11A | `10_treatment_effect/angiogenic_ec_neighbors_per_patient.csv`, `10_treatment_effect/angiogenic_ec_neighbors_tests.csv` | `10_treatment_effect/55_angiogenic_ec_neighbors` |
| S11B | `10_treatment_effect/hu_cohort_endothelial_states.parquet`, `10_treatment_effect/hu_cohort_endothelium_share.parquet`, `10_treatment_effect/vascular_score_tumor_lung.csv`, `10_treatment_effect/vascular_score_tumor_lung_tests.csv` | `10_treatment_effect/51_hu_cohort_endothelium_and_myeloid`, `10_treatment_effect/52_vascular_gene_score` |
| S11C | `10_treatment_effect/angiogenic_ec_neighbors_per_patient.csv`, `10_treatment_effect/angiogenic_ec_neighbors_tests.csv`, `10_treatment_effect/vascular_score_vs_t_cells.csv`, `10_treatment_effect/vascular_score_vs_t_cells_tests.csv` | `10_treatment_effect/52_vascular_gene_score`, `10_treatment_effect/55_angiogenic_ec_neighbors` |
| S11D | `10_treatment_effect/tumor_vegfa_vessel_profile.parquet`, `10_treatment_effect/tumor_vessel_distance_per_patient.parquet`, `10_treatment_effect/tumor_vessel_distance_test.parquet`, `10_treatment_effect/xenium_example_sections.csv` | `10_treatment_effect/44_xenium_example_sections`, `10_treatment_effect/45_tumor_vegfa_vessel_distance` |
| S11E | `10_treatment_effect/malignant_mhc1_hypoxia_per_patient.csv` | `10_treatment_effect/36_hu_cohort_malignant` |
| S12A | `60_plasma_olink/protein_paired_change.parquet` | `60_plasma_olink/02_protein_change` |
| S12B | `60_plasma_olink/module_paired_change.parquet`, `60_plasma_olink/protein_modules.parquet`, `60_plasma_olink/protein_paired_change.parquet` | `60_plasma_olink/02_protein_change`, `60_plasma_olink/03_protein_modules` |
| S12C | `60_plasma_olink/module_paired_change.parquet`, `60_plasma_olink/module_protein_correlation.parquet`, `60_plasma_olink/protein_modules.parquet` | `60_plasma_olink/03_protein_modules` |
| S12D | `60_plasma_olink/pathway_paired_change.parquet` | `60_plasma_olink/05_pathway_activity` |
| S12F | `80_flow_if_he/blood_leukocyte_composition.parquet` | `80_flow_if_he/01_blood_flow` |
| S13A | `80_flow_if_he/tissue_cd45_pooled_composition.parquet`, `80_flow_if_he/tissue_lymphoid_per_patient.parquet`, `80_flow_if_he/tissue_lymphoid_tests.parquet`, `80_flow_if_he/tissue_lymphoid_trend.parquet` | `80_flow_if_he/02_tissue_flow` |
| S13B | `80_flow_if_he/tumor_cd8_cd4_flow_vs_scrna.parquet`, `80_flow_if_he/tumor_cd8_cd4_flow_vs_scrna_agreement.parquet`, `80_flow_if_he/tumor_cd8_cd4_flow_vs_scrna_tests.parquet` | `80_flow_if_he/02_tissue_flow` |
| S13C | `20_response/samples_*.parquet`, `20_response/sccoda_response.parquet` | `20_response/01_composition_sccoda` |
| S13D | `20_response/cell_states_vs_rvt.parquet` | `20_response/15_cell_states_vs_residual_tumor` |
| S13E | `20_response/cd8_tem_tex_vs_rvt.parquet`, `20_response/tcell_states_per_sample.parquet` | `20_response/10_tcell_composition`, `20_response/15_cell_states_vs_residual_tumor` |
| S14A | `20_response/tcell_de.parquet`, `20_response/tcell_de_samples.csv` | `20_response/12_tcell_differential_expression` |
| S14B | `20_response/tcell_pathway_collections.parquet`, `20_response/tcell_pathways.parquet` | `20_response/13_tcell_pathways` |
| S14C | `20_response/tcell_substates_per_sample.parquet`, `20_response/tcell_substates_tests.parquet`, `20_response/treg_cells.parquet` | `20_response/11_tcell_substates` |
| S14D | `80_flow_if_he/blood_t_cells_by_timepoint.parquet`, `80_flow_if_he/blood_t_cells_tests.parquet` | `80_flow_if_he/01_blood_flow` |
| S14E | `20_response/blood_vs_tumor_cd8.parquet`, `20_response/blood_vs_tumor_cd8_stats.csv`, `80_flow_if_he/blood_t_cells_per_patient.parquet`, `80_flow_if_he/blood_t_cells_tests.parquet`, `80_flow_if_he/blood_t_cells_within_patient.parquet` | `20_response/16_blood_vs_tumor_cd8`, `80_flow_if_he/01_blood_flow` |
| S15A | `20_response/triad_field.csv`, `20_response/triad_field_outlines.parquet` | `20_response/27_progenitor_triads` |
| S15B | `20_response/triad_field.csv`, `20_response/triad_field_outlines.parquet`, `20_response/triad_field_transcripts.parquet` | `20_response/27_progenitor_triads` |
| S15C | `20_response/triads_cd8_correlation.csv`, `20_response/triads_per_patient.csv`, `20_response/triads_tests.csv` | `20_response/27_progenitor_triads` |
| S15D | `20_response/bplasma_de.parquet`, `20_response/cd8_at_triads_per_patient.csv`, `20_response/cd8_at_triads_tests.csv` | `20_response/20_bplasma_differential_expression`, `20_response/27_progenitor_triads` |
| S16A | `20_response/iga_igg_ratio_per_sample.csv`, `20_response/iga_igg_ratio_tests.csv` | `20_response/23_isotype` |
| S16B | `20_response/bplasma_de.parquet`, `20_response/plasma_in_situ_cells.parquet`, `20_response/plasma_in_situ_field_outlines.parquet`, `20_response/plasma_in_situ_fields.csv`, `20_response/plasma_in_situ_neighbors.csv`, `20_response/plasma_in_situ_per_patient.csv`, `20_response/plasma_in_situ_tests.csv` | `20_response/20_bplasma_differential_expression`, `20_response/28_plasma_cells_in_situ` |
| S16C | `20_response/plasma_isotype_per_sample.csv`, `20_response/plasma_isotype_vs_rvt.csv` | `20_response/23_isotype` |
| S16D | `20_response/plasma_ccr10_per_sample.csv`, `20_response/plasma_ccr10_vs_rvt.csv` | `20_response/23_isotype` |
| S16E | `20_response/bplasma_de_samples.csv`, `20_response/bplasma_interferon_sets.csv`, `80_flow_if_he/blood_t_cells_per_patient.parquet` | `20_response/20_bplasma_differential_expression`, `20_response/21_bplasma_gene_sets`, `80_flow_if_he/01_blood_flow` |
| S16F | `20_response/bplasma_de.parquet` | `20_response/20_bplasma_differential_expression` |
| S16G | `20_response/bplasma_de.parquet`, `30_spatial_niches/aggregate_surroundings_per_patient.csv` | `20_response/20_bplasma_differential_expression`, `30_spatial_niches/02_lymphoid_aggregates` |
| S16H | `20_response/bplasma_de.parquet`, `30_spatial_niches/aggregate_surroundings_per_patient.csv` | `20_response/20_bplasma_differential_expression`, `30_spatial_niches/02_lymphoid_aggregates` |
| S17A | `70_stool/treatment_composition.parquet` | `70_stool/02_treatment_change` |
| S17B | `70_stool/alpha_diversity.parquet`, `70_stool/treatment_alpha_tests.parquet` | `70_stool/01_alpha_diversity`, `70_stool/02_treatment_change` |
| S17C | `70_stool/response_distance_test.parquet`, `70_stool/shared_shift.parquet`, `70_stool/shared_shift_tests.parquet`, `70_stool/treatment_community_tests.parquet`, `70_stool/treatment_pcoa.parquet` | `70_stool/02_treatment_change`, `70_stool/03_response` |
| S17D | `70_stool/treatment_genus_tests.parquet`, `70_stool/treatment_species_tests.parquet` | `70_stool/02_treatment_change` |
| S17E | `70_stool/bacteroides_change.parquet`, `70_stool/bacteroides_change_test.parquet`, `70_stool/treatment_genus_tests.parquet` | `70_stool/02_treatment_change`, `70_stool/03_response` |
| S17F | `70_stool/response_genus_tests.parquet` | `70_stool/03_response` |
| S18A | `70_stool/coabundance_scores.parquet`, `70_stool/coabundance_tests.parquet`, `70_stool/genus_percent_of_reads.parquet`, `70_stool/response_selected_genera.parquet`, `70_stool/response_selected_genera_tests.parquet`, `70_stool/treatment_core_genus_tests.parquet`, `70_stool/treatment_genus_tests.parquet` | `70_stool/02_treatment_change`, `70_stool/03_response` |
| S18B | `70_stool/response_species_tests.parquet` | `70_stool/03_response` |
| S18C | `60_plasma_olink/pathway_paired_change.parquet`, `70_stool/granulopoiesis_proteins.parquet`, `70_stool/granulopoiesis_scores.parquet`, `70_stool/granulopoiesis_tests.parquet` | `60_plasma_olink/05_pathway_activity`, `70_stool/04_plasma_granulopoiesis` |
| S18D | `70_stool/granulopoiesis_scores.parquet`, `70_stool/granulopoiesis_tests.parquet`, `70_stool/prevotella_dominance_test.parquet` | `70_stool/03_response`, `70_stool/04_plasma_granulopoiesis` |
| S18E | `60_plasma_olink/module_change_by_response.parquet`, `60_plasma_olink/module_eigenproteins.parquet` | `60_plasma_olink/03_protein_modules`, `60_plasma_olink/06_module_change_by_response` |
| S19A | `30_spatial_niches/nichecompass_cell_types.csv`, `30_spatial_niches/nichecompass_match.csv`, `30_spatial_niches/nichecompass_umap.parquet` | `30_spatial_niches/20_nichecompass` |
| S19C | `30_spatial_niches/neutrophil_surroundings_per_patient.csv`, `30_spatial_niches/neutrophil_surroundings_tests.csv`, `30_spatial_niches/shares_per_patient.csv` | `30_spatial_niches/03_niche_composition`, `30_spatial_niches/06_vessel_distance` |
| S19D | `30_spatial_niches/shares_per_patient.csv` | `30_spatial_niches/03_niche_composition` |
| S20A | `30_spatial_niches/neutrophil_surroundings_tests.csv`, `30_spatial_niches/share_tests.csv`, `30_spatial_niches/shares_per_patient.csv` | `30_spatial_niches/03_niche_composition`, `30_spatial_niches/06_vessel_distance` |
| S20B | `30_spatial_niches/gene_ownership.csv`, `30_spatial_niches/neutrophil_axis_genes.csv`, `30_spatial_niches/neutrophil_genes_by_niche.csv` | `30_spatial_niches/04_niche_pathways`, `30_spatial_niches/05_neutrophils_by_niche` |
| S21A | `30_spatial_niches/neutrophil_axis_genes.csv`, `30_spatial_niches/neutrophils_in_niche_per_patient.csv`, `30_spatial_niches/shares_per_patient.csv` | `30_spatial_niches/03_niche_composition`, `30_spatial_niches/05_neutrophils_by_niche` |
| S21B | `30_spatial_niches/aggregate_halo_per_patient.csv`, `30_spatial_niches/aggregate_halo_tests.csv`, `30_spatial_niches/aggregates.parquet`, `30_spatial_niches/neutrophil_surroundings_tests.csv` | `30_spatial_niches/02_lymphoid_aggregates`, `30_spatial_niches/06_vessel_distance` |
| S21C | `30_spatial_niches/aggregate_example_candidates.csv`, `30_spatial_niches/aggregate_membership.parquet`, `30_spatial_niches/neutrophil_surroundings_tests.csv` | `30_spatial_niches/02_lymphoid_aggregates`, `30_spatial_niches/06_vessel_distance` |
| S22A | `10_treatment_effect/samples_tumor.parquet`, `40_neutrophil_states/augur_cell_states.csv`, `40_neutrophil_states/augur_cell_types.csv` | `10_treatment_effect/01_composition_sccoda`, `40_neutrophil_states/20_augur` |
| S22B | `40_neutrophil_states/cycling_by_state.csv` | `40_neutrophil_states/22_cycling` |
| S22C | `40_neutrophil_states/ligand_receptor_panel.parquet` | `40_neutrophil_states/27_ligand_receptor` |
| S22D | `40_neutrophil_states/state_composition_by_group.csv`, `40_neutrophil_states/state_composition_by_tissue.parquet`, `40_neutrophil_states/state_composition_by_tissue_tests.csv` | `40_neutrophil_states/23_composition_by_tissue` |
| S23A | `10_treatment_effect/samples_tumor.parquet`, `40_neutrophil_states/milo_response_by_state.parquet`, `40_neutrophil_states/milo_response_tumor.parquet` | `10_treatment_effect/01_composition_sccoda`, `40_neutrophil_states/21_milo_response` |
| S23B | `40_neutrophil_states/state_composition_tests.csv`, `40_neutrophil_states/tan_burden_per_sample.csv`, `40_neutrophil_states/tan_burden_tests.csv`, `40_neutrophil_states/tan_vs_malignant_spearman.csv` | `40_neutrophil_states/02_state_composition`, `40_neutrophil_states/24_tan_burden_controls` |
| S23C | `40_neutrophil_states/paired_biopsy_composition.csv`, `40_neutrophil_states/paired_biopsy_neutrophils.csv` | `40_neutrophil_states/25_paired_biopsies` |
| S24A | `40_neutrophil_states/state_composition_by_group.csv` | `40_neutrophil_states/23_composition_by_tissue` |
| S24B | `80_flow_if_he/adjacent_lung_cd45_composition.parquet`, `80_flow_if_he/adjacent_lung_cd45_per_patient.parquet`, `80_flow_if_he/adjacent_lung_neutrophils_test.parquet` | `80_flow_if_he/02_tissue_flow` |
| S24C | `60_plasma_olink/granulocyte_proteins_by_response.parquet` | `60_plasma_olink/02_protein_change` |
| S24D | `02_atlas_overview/neutrophil_cells.parquet`, `40_neutrophil_states/velocity_cells.parquet`, `40_neutrophil_states/velocity_field_by_group.parquet` | `02_atlas_overview/01_cell_table`, `40_neutrophil_states/05_rna_velocity`, `40_neutrophil_states/28_velocity_field_by_group` |
| S24E | `40_neutrophil_states/pseudotime_boundary.csv`, `40_neutrophil_states/pseudotime_per_sample.csv`, `40_neutrophil_states/pseudotime_tests.csv` | `40_neutrophil_states/06_pseudotime` |
| S25A | `02_atlas_overview/neutrophil_cells.parquet`, `50_neutrophil_pdl1_ifng/tan_checkpoints_per_patient.csv`, `50_neutrophil_pdl1_ifng/tan_checkpoints_tests.csv` | `02_atlas_overview/01_cell_table`, `50_neutrophil_pdl1_ifng/03_neutrophil_checkpoints` |
| S25B | `50_neutrophil_pdl1_ifng/interferon_polarization_by_state.csv` | `50_neutrophil_pdl1_ifng/22_interferon_class` |
| S25C | `50_neutrophil_pdl1_ifng/neutrophil_cd274_per_patient.csv` | `50_neutrophil_pdl1_ifng/02_cd274_sources` |
| S25D | `50_neutrophil_pdl1_ifng/interferon_class_genes_by_state.csv`, `50_neutrophil_pdl1_ifng/interferon_class_matched.csv`, `50_neutrophil_pdl1_ifng/interferon_polarization_by_state.csv`, `50_neutrophil_pdl1_ifng/interferon_tf_activity_paired.csv` | `50_neutrophil_pdl1_ifng/22_interferon_class` |
| S25E | `50_neutrophil_pdl1_ifng/cd274_by_compartment_per_patient.csv`, `50_neutrophil_pdl1_ifng/cd274_by_compartment_tests.csv` | `50_neutrophil_pdl1_ifng/21_cd274_by_compartment` |
| S25F | `50_neutrophil_pdl1_ifng/neutrophil_abundance_per_tumor.csv`, `50_neutrophil_pdl1_ifng/neutrophil_abundance_tests.csv` | `50_neutrophil_pdl1_ifng/20_neutrophil_abundance_and_tan_mhc2` |
| S26A | `50_neutrophil_pdl1_ifng/neutrophil_cd274_by_state_per_patient.csv`, `50_neutrophil_pdl1_ifng/neutrophil_cd274_by_state_tests.csv` | `50_neutrophil_pdl1_ifng/03_neutrophil_checkpoints` |
| S26B | `50_neutrophil_pdl1_ifng/cd274_by_compartment_per_patient.csv`, `50_neutrophil_pdl1_ifng/cd274_by_compartment_tests.csv`, `50_neutrophil_pdl1_ifng/cd8_tex_share_and_supply.csv`, `50_neutrophil_pdl1_ifng/cd8_tex_share_and_supply_tests.csv`, `50_neutrophil_pdl1_ifng/ifng_by_t_nk_state_per_patient.csv`, `50_neutrophil_pdl1_ifng/ifng_by_t_nk_state_tests.csv`, `50_neutrophil_pdl1_ifng/ifng_t_nk_states.csv` | `50_neutrophil_pdl1_ifng/21_cd274_by_compartment`, `50_neutrophil_pdl1_ifng/23_ifng_by_t_nk_state` |
| S26C | `50_neutrophil_pdl1_ifng/ifng_dose_per_patient.csv`, `60_plasma_olink/interferon_protein_change.parquet`, `60_plasma_olink/interferon_score_change.parquet`, `60_plasma_olink/interferon_scores.parquet`, `60_plasma_olink/plasma_ifng.parquet` | `50_neutrophil_pdl1_ifng/04_ifng_dose`, `60_plasma_olink/07_interferon` |
| S26D | `50_neutrophil_pdl1_ifng/ifng_dose_by_group.csv`, `50_neutrophil_pdl1_ifng/ifng_dose_housekeeping.csv`, `50_neutrophil_pdl1_ifng/ifng_dose_null.csv`, `50_neutrophil_pdl1_ifng/ifng_dose_per_patient.csv`, `50_neutrophil_pdl1_ifng/ifng_dose_robustness.csv`, `50_neutrophil_pdl1_ifng/ifng_predictor_grid.csv` | `50_neutrophil_pdl1_ifng/04_ifng_dose`, `50_neutrophil_pdl1_ifng/24_ifng_dose_robustness` |
| S26E | `50_neutrophil_pdl1_ifng/ifng_dose_cascade.csv`, `50_neutrophil_pdl1_ifng/ifng_dose_housekeeping.csv`, `50_neutrophil_pdl1_ifng/tan1_module_dose.csv`, `50_neutrophil_pdl1_ifng/tan1_modules_per_patient.csv` | `50_neutrophil_pdl1_ifng/24_ifng_dose_robustness` |
| S27A | `50_neutrophil_pdl1_ifng/cd274_by_compartment_tests.csv`, `50_neutrophil_pdl1_ifng/cd274_residual_per_patient.csv`, `50_neutrophil_pdl1_ifng/cd274_residual_tests.csv` | `50_neutrophil_pdl1_ifng/21_cd274_by_compartment`, `50_neutrophil_pdl1_ifng/24_ifng_dose_robustness` |
| S27B | `50_neutrophil_pdl1_ifng/gmcsf_per_patient.csv`, `50_neutrophil_pdl1_ifng/gmcsf_supply_per_patient.csv`, `50_neutrophil_pdl1_ifng/gmcsf_tests.csv` | `50_neutrophil_pdl1_ifng/26_gmcsf` |
| S27C | `50_neutrophil_pdl1_ifng/cd274_neutrophil_matching.csv`, `50_neutrophil_pdl1_ifng/cd274_neutrophil_neighbours.csv`, `50_neutrophil_pdl1_ifng/cd274_neutrophil_neighbours_means.csv`, `50_neutrophil_pdl1_ifng/cd274_neutrophil_neighbours_per_patient.csv`, `50_neutrophil_pdl1_ifng/cd274_rare_gene_null.csv`, `50_neutrophil_pdl1_ifng/near_t_cells_design.csv`, `50_neutrophil_pdl1_ifng/near_t_cells_effects.csv`, `50_neutrophil_pdl1_ifng/near_t_cells_genes.csv`, `50_neutrophil_pdl1_ifng/near_t_cells_per_patient.csv` | `50_neutrophil_pdl1_ifng/27_neutrophils_near_t_cells`, `50_neutrophil_pdl1_ifng/28_cd274_neutrophils_in_situ` |
| S27D | `50_neutrophil_pdl1_ifng/cd274_neutrophil_matching.csv`, `50_neutrophil_pdl1_ifng/cd274_neutrophil_neighbours.csv`, `50_neutrophil_pdl1_ifng/cd274_neutrophil_neighbours_means.csv`, `50_neutrophil_pdl1_ifng/cd274_neutrophil_neighbours_per_patient.csv`, `50_neutrophil_pdl1_ifng/cd274_rare_gene_null.csv`, `50_neutrophil_pdl1_ifng/near_t_cells_per_patient.csv` | `50_neutrophil_pdl1_ifng/27_neutrophils_near_t_cells`, `50_neutrophil_pdl1_ifng/28_cd274_neutrophils_in_situ` |
| S27E | `50_neutrophil_pdl1_ifng/cd274_neutrophil_matching.csv`, `50_neutrophil_pdl1_ifng/cd274_neutrophil_neighbours.csv`, `50_neutrophil_pdl1_ifng/cd274_neutrophil_neighbours_means.csv`, `50_neutrophil_pdl1_ifng/cd274_neutrophil_neighbours_per_patient.csv`, `50_neutrophil_pdl1_ifng/cd274_rare_gene_null.csv`, `50_neutrophil_pdl1_ifng/near_t_cells_per_patient.csv` | `50_neutrophil_pdl1_ifng/27_neutrophils_near_t_cells`, `50_neutrophil_pdl1_ifng/28_cd274_neutrophils_in_situ` |
| S27F | `50_neutrophil_pdl1_ifng/cd274_example_field_cells.parquet`, `50_neutrophil_pdl1_ifng/cd274_example_fields.csv`, `50_neutrophil_pdl1_ifng/cd274_neutrophil_matching.csv`, `50_neutrophil_pdl1_ifng/cd274_neutrophil_neighbours.csv`, `50_neutrophil_pdl1_ifng/cd274_neutrophil_neighbours_means.csv`, `50_neutrophil_pdl1_ifng/cd274_neutrophil_neighbours_per_patient.csv`, `50_neutrophil_pdl1_ifng/cd274_rare_gene_null.csv`, `50_neutrophil_pdl1_ifng/near_t_cells_per_patient.csv` | `50_neutrophil_pdl1_ifng/27_neutrophils_near_t_cells`, `50_neutrophil_pdl1_ifng/28_cd274_neutrophils_in_situ` |
| S28A | `02_atlas_overview/neutrophil_cells.parquet`, `50_neutrophil_pdl1_ifng/tan_mhc2_excess_over_nan.csv`, `50_neutrophil_pdl1_ifng/tan_mhc2_gene_detection.csv` | `02_atlas_overview/01_cell_table`, `50_neutrophil_pdl1_ifng/20_neutrophil_abundance_and_tan_mhc2` |
| S28B | `50_neutrophil_pdl1_ifng/cd274_by_compartment_tests.csv`, `50_neutrophil_pdl1_ifng/gse207422_neutrophil_module_tests.csv`, `50_neutrophil_pdl1_ifng/gse207422_neutrophil_modules.csv` | `50_neutrophil_pdl1_ifng/21_cd274_by_compartment`, `50_neutrophil_pdl1_ifng/25_external_cohort_sensitivity` |
| S28C | `50_neutrophil_pdl1_ifng/gse243013_neutrophils_captured.csv`, `50_neutrophil_pdl1_ifng/gse243013_recurrence_adjusted.csv`, `50_neutrophil_pdl1_ifng/gse243013_recurrence_sweep.csv`, `50_neutrophil_pdl1_ifng/gse243013_tan1_dose_per_patient.csv`, `50_neutrophil_pdl1_ifng/gse243013_tan1_dose_test.csv` | `50_neutrophil_pdl1_ifng/25_external_cohort_sensitivity` |
| S29A | `01_cohort_clinical/sex_tumor_composition.csv`, `01_cohort_clinical/sex_tumor_composition_tests.csv` | `01_cohort_clinical/11_sex_tumor_composition` |
| S29B | `01_cohort_clinical/sex_readouts.csv`, `60_plasma_olink/protein_modules.parquet` | `01_cohort_clinical/12_sex_response_readouts`, `60_plasma_olink/03_protein_modules` |
| S29C | `01_cohort_clinical/sex_readouts.csv`, `60_plasma_olink/protein_modules.parquet` | `01_cohort_clinical/12_sex_response_readouts`, `60_plasma_olink/03_protein_modules` |
| S29D | `60_plasma_olink/module_sex.parquet`, `60_plasma_olink/protein_modules.parquet`, `60_plasma_olink/protein_sex_baseline.parquet` | `60_plasma_olink/03_protein_modules`, `60_plasma_olink/08_sex_differences` |
| S29E | `01_cohort_clinical/sex_stool.csv`, `01_cohort_clinical/sex_stool_tests.csv` | `01_cohort_clinical/12_sex_response_readouts` |

## Colors and names

`innwop.COLORS` holds one palette per variable (`COLORS.arm`, `COLORS.response`, `COLORS.cell_type`, ...), in the
order of its categories. `innwop.LABELS` maps stored labels to printed names (`LABELS.display("TAN 1")` gives "TAN
MHC-II"). `innwop.colors.show_palettes(["arm", "response"])` draws palettes;
`innwop.colors.set_scale_anndata(adata, "cell_type")` hands one to scanpy.

## Expected numbers

`expected_numbers/figure_<n>.json` and `figure_S<n>.json` (by panel letter, with the `panel_id` of
`supplement.yaml`) hold the numbers of the build behind the paper; `checks/check_numbers.py` compares a run with them.
