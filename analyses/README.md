# Analyses

Each folder writes tables to `results/<folder>/`, which the notebooks in `figures/` draw. Inside a folder the
notebooks run in the order of their numbers.

| folder | question |
|---|---|
| [`00_upstream/`](00_upstream/README.md) | how the atlas, the Xenium object and the other inputs of the bundle were made |
| [`01_cohort_clinical/`](01_cohort_clinical/README.md) | response, imaging and baseline of the trial patients; sex as a biological variable |
| [`02_atlas_overview/`](02_atlas_overview/README.md) | the per-cell tables, pseudobulk and annotation markers that the other folders start from |
| [`03_annotation/`](03_annotation/README.md) | optional: the atlas and the Xenium object built from the pipeline outputs |
| [`04_external_cohorts/`](04_external_cohorts/README.md) | the tables of GSE207422, built from its GEO files and its mapping onto the atlas |
| [`05_he_whole_slide/`](05_he_whole_slide/README.md) | one H&E slide from the image to its read-out rows; the scripts of the cohort run |
| [`10_treatment_effect/`](10_treatment_effect/README.md) | how do tumors treated with pembrolizumab plus lenvatinib differ from treatment-naive tumors |
| [`20_response/`](20_response/README.md) | how do tumors with major pathological response (MPR) differ from non-MPR tumors |
| [`30_spatial_niches/`](30_spatial_niches/README.md) | which spatial niches do the Xenium sections hold, and where are neutrophils and lymphoid aggregates |
| [`40_neutrophil_states/`](40_neutrophil_states/README.md) | which neutrophil states are in the tumors, how they relate, and how they differ by response |
| [`50_neutrophil_pdl1_ifng/`](50_neutrophil_pdl1_ifng/README.md) | which cells carry *CD274* in the tumor, and does neutrophil *CD274* follow IFN-gamma |
| [`60_plasma_olink/`](60_plasma_olink/README.md) | how does the plasma proteome change during treatment |
| [`70_stool/`](70_stool/README.md) | how does the stool microbiome change during treatment and differ by response |
| [`80_flow_if_he/`](80_flow_if_he/README.md) | flow cytometry, immunofluorescence and H&E read-outs |

## Special folders

- `00_upstream/`: processing, integration and annotation of the single-cell data, the Xenium object and its niches,
  spliced and unspliced counts, mapping of the external cohorts, stool profiles, metabolic task scores (H&E cell
  detection: `05_he_whole_slide/cohort_run/`). Ran on a cluster or GPU server; shown, not run; outputs in the bundle.
- `03_annotation/` (`--build-objects`): applies the recorded cluster names to the stored clusters, writes the atlas
  and Xenium object to `results/03_annotation/` and compares them with those of the bundle. `INNWOP_ATLAS` and
  `INNWOP_XENIUM` point the other folders at the built objects.
- `04_external_cohorts/`: reads the two GEO files of GSE207422 (in `external/gse207422/` of the data folder) and the
  stored scANVI mapping (`precomputed/04_external_cohorts/`), and compares its tables with the copies in the bundle.
  `INNWOP_GSE207422_TABLES` points the other folders at the built tables. Without the GEO files it does nothing.
- `05_he_whole_slide/`: `00` and `01` open the image (`envs/he.yml`); `02` to `04` run in the main environment.
  HistoPLUS nuclei and GrandQC tissue are stored; `02_histoplus` reruns HistoPLUS with `RECOMPUTE = True`.

## Running the numbered folders

Run `02_atlas_overview/01_cell_table` (atlas) and `30_spatial_niches/01_cell_table` (Xenium) first; most notebooks
start from them. `checks/run_all.sh` runs everything in order.

Names in the notebook tables of the folder READMEs: *atlas*, *Xenium object*, *Xenium cells* =
`objects/atlas.h5ad`, `objects/xenium.h5ad`, `objects/xenium_cells.parquet` of the bundle; *atlas pipeline output*,
*Xenium pipeline output* = `objects/atlas_pipeline_output.h5ad`, `objects/xenium_pipeline_output.h5ad`; other bundle
files by their path (`tables/...`, `precomputed/...`); *gene sets* = `tables/gene_sets/` of this repository, *repo* = its
other hand-made tables; results of another folder as `<folder>/<file>`, of the same folder by file name. Run times:
Apple-silicon workstation, 128 GB, slow steps from `precomputed/`.

Environments: all notebooks run in the main one except `05_he_whole_slide/00` and `01` (H&E). When recomputed, RNA
velocity and pseudotime (`40_neutrophil_states`) and copy number (`10_treatment_effect/31_copy_number`) need their
own ([`envs/README.md`](../envs/README.md)).
