# The data bundle

One de-identified bundle (about 16 GB): pipeline outputs, the annotated atlas and Xenium object, patient, sample and
clinical tables, the other modalities, outputs of slow and upstream steps, and pictures.

Deposited at Zenodo, together with a copy of this repository, for non-commercial academic research under a data
use agreement; the link will be added here on publication. Raw single-cell sequencing data are not public, to
protect the privacy of the trial participants. Host-depleted stool metagenome reads: European Nucleotide Archive,
accession to be added.

Unpack its four archives into one folder, `data/`, or set `INNWOP_DATA` (or `data_dir` in `config.yml`). Notebooks
read it through `innwop.io` (`iw.io.atlas()`, `iw.io.table("...")`, `iw.io.precomputed("...")`, `iw.io.asset("...")`).
`schema.yml` describes every file (keys, columns) and holds the code books of the clinical table.

## Layout

```
schema.yml          every file: description, keys, columns; code books of tables/clinical.csv
tables/
  patients.csv      one row per patient: arm, response, histology, residual viable tumor, modalities
  samples.csv       one row per single-cell library
  sections.csv      one row per Xenium section
  clinical.csv      the clinical trial table of the treated patients and the patient-level columns of the atlas
  flow/             blood and tissue flow cytometry
  if/               immunofluorescence read-outs
  olink/            plasma proteomics: the analyzed samples, long and wide tables
  radiomics/        delta-radiomics score per patient
  stool/            stool metagenomes: taxonomic counts and abundances, functional profiles, samples
objects/
  atlas.h5ad        the annotated single-cell atlas
  atlas_pipeline_output.h5ad    all cells of the single-cell pipeline, before annotation: the start of the atlas build
  xenium.h5ad       the annotated Xenium object
  xenium_cells.parquet   the Xenium cells without expression
  xenium_cell_outlines.parquet   the outline of every Xenium cell
  xenium_pipeline_output.h5ad   the Xenium cells as the integration left them: the start of the Xenium build
  compartments/     one table per compartment: UMAP and the labels that exist only there
  neutrophil_velocity.h5ad   tumor neutrophils with spliced and unspliced expression, scaled per cell
precomputed/        outputs of slow and upstream steps, one folder per analysis folder
assets/             pictures: schematics, radiology, microscopy, and pictures of analyses made elsewhere
slides/             the H&E whole-slide image of the example slide of analyses/05_he_whole_slide
external/           optional files you download yourself (see below)
```

## Keys

| key | what it is |
|---|---|
| `patient_id` | `NSCLC_P<n>` for a patient with single-cell data, `INN_<n>` for a trial patient without |
| `sample_id` | one single-cell library, `<patient_id>_s<n>`; a library that holds only a pre-treatment biopsy comes first. In the plasma, stool and blood tables a sample is `<patient_id>_T<timepoint>` |
| `section_id` | one Xenium section, the `patient_id`, followed by `_C` (core), `_M` (margin) or `_CB` (pre-treatment biopsy) where a patient has several sections |
| `cell_id` | atlas: `<sample_id>_<running number>`; Xenium: `<section_id>_<running number>` |

Missing values are empty (NaN). Clinical dates are whole days since the first day of treatment (`day_*` columns).

Columns that fix an order the results depend on:

- `order` in `tables/samples.csv`: the order of the libraries in the DESeq2 fits.
- `order` in `tables/sections.csv`: the order of the sections; fixes the random stream of the binomial thinning
  (lymphoid aggregates).
- `order` in `tables/olink/samples.csv`: the patient order of the bootstrap and the jitter of the plasma figures.
- `running_number` in `tables/patients.csv` and `tables/clinical.csv`: 1-33 for the trial patients, the patient
  label in Figure 1B and the swimmer plot; also the order of the bootstrap of the blood T-cell counts.

## Patients, samples and sections

- `tables/patients.csv`: 53 patients, the 33 treated trial patients and the treatment-naive patients of the
  single-cell cohort. Arm (that of the resection) and response of a patient come from this table.
- `tables/samples.csv`: 58 libraries of 50 patients: resection tumor (`TU`), adjacent lung (`GG`) or pre-treatment
  core biopsy (`CB`). Arm and response of a library are those of its tissue (a pre-treatment biopsy is `naive` /
  `not treated`).
- `tables/sections.csv`: 47 Xenium sections of 35 patients, two instrument runs.
- Plasma, stool and blood samples are keyed by patient and time point.

Pseudobulk and composition are built per library and tissue; statistics compare patients.

## objects/

Genes are named by their symbols (`var_names`) in every object and table; no file carries Ensembl IDs.

`atlas.h5ad`: 769,055 cells, 42,105 genes, 58 libraries of 50 patients.

- `X`: log1p of normalized counts; `layers["counts"]`: raw counts.
- `obsm`: `X_scvi` (scVI latent space), `X_umap`.
- `obs`: `patient_id`, `sample_id`, `tissue_type` (`TU` tumor, `GG` adjacent lung, `CB` pre-treatment biopsy),
  `treatment_status` (`INNWOP` treated, `naive`), `response` (`not treated`, `nMPR`, `pPR`, `MPR`),
  `response_coarse` (`not treated`, `nonMPR`, `MPR`), `histology`, `cell_type` (13 cell types), `cell_type_fine`
  (cell states), `cell_type_fine_t` (CD8 Tex split in two), `cell_type_fine_b` and `isotype` (B-cell labels),
  quality-control columns. `innwop.LABELS` maps the stored names to those of the figures.

`atlas_pipeline_output.h5ad`: the 841,377 cells of the single-cell pipeline before annotation, read with
`iw.io.pipeline_output()` by `analyses/03_annotation/00` to `09`. Counts in `X`; `obsm` `X_scvi`,
`X_scvi-global_umap`; `obs` `sample_id`, `patient_id`, `sample_tag` (`TU`, `GG`, `unknown`), Leiden clusters at four
resolutions with their entropy, CellTypist label, quality-control columns; `uns` characteristic genes and PAGA
graphs. Shared cells keep their `cell_id`; the 72,322 removed cells are `removed_<number>`
(`precomputed/03_annotation/removed_cells.parquet`).

`xenium.h5ad`: 2,381,720 cells, 5,090 genes, 47 sections of 35 patients.

- `X`: log-normalized counts; `layers["counts"]`: counts.
- `obsm`: `spatial` (per section, µm), `spatial_global` (on the slide), `X_umap`, `scvi_latent`.
- `obs`: `section_id`, `patient_id`, `run`, `tissue_origin`, `treatment_status`, `response_coarse`, `cell_type`,
  `cell_type_fine`, `cell_type_fine_harmonized` (state names of the atlas), `niche` (eight CellCharter niches),
  transcript counts, cell and nucleus area.

`xenium_cells.parquet`: the same cells without expression (section, `x`, `y` in µm, `x_global`, `y_global`, labels,
niche, counts); `iw.io.xenium_cells()`.

`xenium_cell_outlines.parquet`: the instrument's cell outlines (2,381,720 cells). One row per vertex
(`section_id`, `cell_id`, `vertex`, `x`, `y`), polygons closed. `iw.io.xenium_outlines(section_id)`.

`xenium_pipeline_output.h5ad`: the 2,533,472 cells of the integrated Xenium object before annotation, read with
`iw.io.pipeline_output("xenium")` by `analyses/03_annotation/20` to `25`. Counts in `X`; `obsm` `scvi_latent`,
`X_umap`, `spatial`; `obs` `section_id`, `scvi_cluster` (Leiden on the scVI latent space), `slide`, instrument
quality-control columns. The 151,752 removed cells are `removed_<number>`
(`precomputed/03_annotation/xenium_removed_cells.parquet`).

`compartments/`: `b_plasma`, `endothelial`, `epithelial`, `myeloid`, `neutrophils`, `t_cells`; `cell_id` and the
compartment UMAP (epithelial also `leiden`, `cell_type_fine_pooled`, `malignancy`). `iw.io.compartment("...")`, or
with the atlas labels `iw.io.compartment_cells("...")`.

`neutrophil_velocity.h5ad`: 29,151 tumor neutrophils, `layers` `spliced`, `unspliced`, `Ms`, `Mu`, `velocity`;
input of `analyses/40_neutrophil_states/05_rna_velocity` and `06_pseudotime`. `spliced` and `unspliced` hold the
spliced and unspliced counts after scVelo's per-cell scaling (the counts of a cell multiplied by one factor), so they
are floating-point values, not raw counts; `Ms` and `Mu` are their averages over neighboring cells.

## tables/

- `patients.csv`, `samples.csv`, `sections.csv`, `clinical.csv`: as above; code books of `clinical.csv` in
  `schema.yml`. `clinical.csv` holds 53 patients and 107 columns, the columns that the notebooks read; age at
  diagnosis is given in years to one decimal.
- `flow/`: blood flow cytometry per draw (counts, percentages, leukocyte composition); tissue flow cytometry of
  tumor, adjacent lung and blood per patient.
- `if/`: CD31 and aSMA per compartment of whole resection slides; CD66b and PD-L1 per patient; the fields of the
  CD66b niche figure.
- `olink/`: the 75 plasma samples of the 31 treated patients that were analyzed (T1 30, T3 31, T5 14): sample table,
  NPX long and wide. Samples of the run that did not enter the analysis are not part of the bundle; the Methods of
  the paper give the exclusions. Overview: `analyses/60_plasma_olink/01_sample_overview`.
- `radiomics/`: delta-radiomics score of the treated patients with a baseline and a preoperative CT.
- `stool/`: Bracken counts and relative abundances per species and genus, GTDB lineage per genus, HUMAnN pathway and
  KEGG ortholog abundances, the samples.

## precomputed/

Outputs of slow steps (rerun with `RECOMPUTE = True` in the notebook that reads them), of upstream steps (code in
`analyses/00_upstream/` or `analyses/05_he_whole_slide/cohort_run/`), and cuts of the Xenium instrument output for
the fields drawn in the figures.

| folder | content |
|---|---|
| `03_annotation/` | clusters of every annotation step (`atlas_clusters.parquet`, `xenium_clusters.parquet`); removed cells with step (`removed_cells.parquet`, `xenium_removed_cells.parquet`); the stored atlas UMAP, highly variable genes and colors (`atlas_umap.parquet`, `atlas_highly_variable_genes.parquet`, `atlas_colors.csv`); Xenium colors (`xenium_colors.csv`) |
| `04_external_cohorts/` | the scANVI mapping of GSE207422 (state, latent space, UMAP per cell); training labels, genes and classifier of the reference model |
| `05_he_whole_slide/` | detections of the example H&E slide: HistoPLUS and second-detector nuclei, Otsu and GrandQC tissue, HookNet-TLS structures and germinal centers; tiles and bed grids of the run; `slide.csv` |
| `10_treatment_effect/` | scCODA fits (treatment); copy-number scores and gene positions; Milo fit; scCellFie task scores of malignant cells; GSE207422 tables (cell counts, UMAP, malignant cells); outlines and transcripts of Xenium fields |
| `20_response/` | scCODA fits (response); DESeq2 refits with permuted labels (B cells, plasma cells); T-cell UMAP and re-embeddings of CD8 Tex cells and Tregs; transcripts of the Xenium field of the triads |
| `30_spatial_niches/` | cells, transcripts and frames of the Xenium fields and pictures; NicheCompass niche of every cell |
| `40_neutrophil_states/` | Augur, Milo and LIANA results; RNA velocity per cell and per gene, PAGA transitions; pseudotimes |
| `50_neutrophil_pdl1_ifng/` | per-neutrophil tables of GSE207422 and GSE243013; IFN-gamma supply and neutrophil states of GSE243013; recurrence and histology of the GSE243013 patients; outlines of two Xenium fields |
| `80_flow_if_he/` | H&E whole-slide read-outs of the cell-detection run; the three TLS of the tumor-bed example |

## slides/

`NSCLC_P38_A.svs` (2.0 GB): the H&E resection slide of NSCLC_P38 (slide 1 in `he_slide_readouts.csv`), four levels at
0.26266 µm per pixel (40x), Aperio format for OpenSlide. Read by `analyses/05_he_whole_slide/00` and `01`, and by `02`
with `RECOMPUTE = True`.

## assets/

Pictures placed in the figures as they are: schematics and imaging examples of Figures 1, 2, 3 and 6 (`figure_*`),
the blood gating strategy (`flow/`), H&E renders (`he/`), immunofluorescence fields (`if/`), H&E and segmentation
stains registered to Xenium sections (`xenium/`), and a picture of an analysis outside this repository (`plasma/`).

## External data

- Liu et al., Cell 2025 (GSE243013), `1-s2.0-S0092867425002910-mmc5.csv` from the publisher, optional, in
  `external/` of the bundle folder: `analyses/50_neutrophil_pdl1_ifng/05_external_cohorts` and
  `25_external_cohort_sensitivity` read recurrence and histology from it, else from
  `precomputed/50_neutrophil_pdl1_ifng/`.
- GSE207422 (Hu et al., 2023), `GSE207422_NSCLC_scRNAseq_UMI_matrix.txt.gz` (184,001,817 bytes) and
  `GSE207422_NSCLC_scRNAseq_metadata.xlsx` (11,323 bytes), in `external/gse207422/`: read by
  `analyses/04_external_cohorts`.
- Raw data of the other external cohorts (upstream steps only): `analyses/00_upstream/05_external_cohorts/README.md`.

## Memory

Atlas 6.0 GB on disk, Xenium object 2.3 GB; the matrices are gzip-compressed (29.5 and 11.0 GB uncompressed).
`iw.io.atlas()` and `iw.io.xenium()` open them backed (the atlas in a few seconds, under 2 GB); expression is read in
row blocks (`iw.io.iter_blocks`, `iw.io.read_rows`) or as pseudobulk sums (all tumor cells of the atlas: 2 to 6 GB).
`iw.io.atlas(load_layers=True)` reads the counts into memory (about 15 GB more). Copy-number inference, when
recomputed, needs about 22 GB.
