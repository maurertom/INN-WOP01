# INN-WOP01: neoadjuvant pembrolizumab plus lenvatinib in early-stage NSCLC

Code behind the single-cell, spatial, plasma proteomic, stool metagenomic, flow cytometry and histology analyses of
the INN-WOP01 trial (two cycles of pembrolizumab plus lenvatinib before surgery in early-stage non-small cell lung
cancer). It starts from the de-identified data bundle and rebuilds the figures and tables of the paper.

The study was conducted at the Medical University of Innsbruck; the corresponding author is Andreas Pircher (andreas.pircher@i-med.ac.at). Citation: to be added on publication.

## Study overview

![Trial design and patient disposition](docs/study_design.png)

Trial design and patient disposition (Figure 1A).

![Cohorts, sampling and profiling](docs/study_overview.png)

Cohorts, sampling time points and data types (Figure 2A).

## From the data to the figures

![Single-cell RNA-seq: from the samples to the figures](docs/workflow_single_cell.svg)

Single-cell RNA-seq. Gray, dashed: upstream (`analyses/00_upstream/`); blue: data bundle; orange: this repository.

![Spatial transcriptomics (Xenium): from the sections to the figures](docs/workflow_spatial.svg)

Xenium, same colors; orange, dashed: the optional object build (`analyses/03_annotation/`).

## What you need

- The data bundle (about 16 GB): [`data/README.md`](data/README.md).
- The conda environment `innwop01` ([`envs/README.md`](envs/README.md)); the two H&E notebooks of
  `analyses/05_he_whole_slide/` use `envs/he.yml`, and recomputing RNA velocity and copy number needs two more.

## Quick start

```bash
git clone https://github.com/maurertom/INN-WOP01.git innwop01-nsclc && cd innwop01-nsclc
conda env create -f envs/main.yml
conda activate innwop01
pip install -r envs/main.lock.txt      # the exact versions used for the paper
pip install -e .                       # the helper package in src/innwop
checks/run_all.sh                      # every notebook, in the order of checks/run_order.txt
```

Unpack the bundle into `data/` or set `INNWOP_DATA=/path/to/bundle` (or `data_dir` in `config.yml`). Output goes
to `results/` (`INNWOP_RESULTS`, or `results_dir`). Options of `checks/run_all.sh`:

- `--figures-only`: only `figures/`, from the results of a complete run (reads small files of the bundle, never
  the atlas or the Xenium object).
- `--from <notebook>`: resume, e.g. `--from 40_neutrophil_states/06_pseudotime`.
- `--list`: print what would run.
- `--recompute`: also rerun the slow steps shipped in `precomputed/`; to pick some, name them in
  `INNWOP_RECOMPUTE` (or `recompute` in `config.yml`), e.g. `INNWOP_RECOMPUTE=40_neutrophil_states/20_augur`.
- `--build-objects`: also run `analyses/03_annotation/`, which builds the atlas and the Xenium object from the
  pipeline outputs and compares them with those of the bundle (55 GB of memory, 40 GB of disk). To run the other
  notebooks on the built objects, set `INNWOP_ATLAS`, `INNWOP_XENIUM` and `INNWOP_XENIUM_CELLS` (`config.yml`).

A single notebook: `jupyter nbconvert --to notebook --execute --inplace <notebook>`. `analyses/04_external_cohorts/`
needs two GEO files of GSE207422 (see its README).

## How the repository is organized

| folder | content |
|---|---|
| [`analyses/00_upstream/`](analyses/00_upstream/README.md) | how the atlas, the Xenium object and the other inputs of the bundle were made; shown, not run |
| [`analyses/01_cohort_clinical/`](analyses/01_cohort_clinical/README.md) | response categories, imaging response, Table 1, sex as a biological variable |
| [`analyses/02_atlas_overview/`](analyses/02_atlas_overview/README.md) | per-cell tables, pseudobulk, marker statistics, Table S1, samples per patient |
| [`analyses/03_annotation/`](analyses/03_annotation/README.md) | optional: the atlas and the Xenium object built from the pipeline outputs; where cell states are renamed, pooled and excluded from the analyses (`tables/annotation/`) |
| [`analyses/04_external_cohorts/`](analyses/04_external_cohorts/README.md) | tables of GSE207422 built from its GEO files and its mapping onto the atlas |
| [`analyses/05_he_whole_slide/`](analyses/05_he_whole_slide/README.md) | one H&E slide from the image to its read-outs; the scripts of the cohort run |
| [`analyses/10_treatment_effect/`](analyses/10_treatment_effect/README.md) | treated against treatment-naive: composition, epithelium, macrophages, endothelium, Xenium |
| [`analyses/20_response/`](analyses/20_response/README.md) | MPR against non-MPR: composition, T cells, B and plasma cells, Xenium triads and plasma cells |
| [`analyses/30_spatial_niches/`](analyses/30_spatial_niches/README.md) | Xenium cell table, niches, lymphoid aggregates, neutrophils and vessels |
| [`analyses/40_neutrophil_states/`](analyses/40_neutrophil_states/README.md) | neutrophil states, RNA velocity and pseudotime, response contrasts |
| [`analyses/50_neutrophil_pdl1_ifng/`](analyses/50_neutrophil_pdl1_ifng/README.md) | *CD274* in tumor neutrophils, IFN-gamma of T and NK cells; external cohorts |
| [`analyses/60_plasma_olink/`](analyses/60_plasma_olink/README.md) | plasma proteomics (Olink Reveal) |
| [`analyses/70_stool/`](analyses/70_stool/README.md) | stool metagenomes |
| [`analyses/80_flow_if_he/`](analyses/80_flow_if_he/README.md) | flow cytometry, immunofluorescence, H&E read-outs |
| [`figures/`](figures/README.md) | one notebook per main figure; the supplement |
| `src/innwop/` | helper package: data access (`io`), colors, drawing (`pl`), pseudobulk and DESeq2 (`tl`), Xenium (`sp`), statistics, composition |
| [`tables/`](tables/README.md) | small hand-made tables and the frozen gene sets |
| [`envs/`](envs/README.md) | conda environments and the lock file |
| `checks/` | runs everything, compares the numbers of a run with the expected ones, lists the result files |
| `data/`, `results/` | the data bundle and the output (both outside git) |

## Which notebook makes which figure

Analysis folders are given without the `analyses/` prefix.

| figure | notebook | reads the results of |
|---|---|---|
| Figure 1 | `figures/figure_1/Figure_1.ipynb` | 01_cohort_clinical |
| Figure 2 | `figures/figure_2/Figure_2.ipynb` | 02_atlas_overview, 10_treatment_effect, 60_plasma_olink, 80_flow_if_he |
| Figure 3 | `figures/figure_3/Figure_3.ipynb` | 02_atlas_overview, 20_response, 70_stool |
| Figure 4 | `figures/figure_4/Figure_4.ipynb` | 30_spatial_niches |
| Figure 5 | `figures/figure_5/Figure_5.ipynb` | 02_atlas_overview, 40_neutrophil_states, 80_flow_if_he |
| Figure 6 | `figures/figure_6/Figure_6.ipynb` | 02_atlas_overview, 50_neutrophil_pdl1_ifng, 60_plasma_olink, 80_flow_if_he |
| S1, S2 | `figures/supplement/cohort_clinical.ipynb` | 01_cohort_clinical |
| S3, S4, S29 | `figures/supplement/sex_and_samples.ipynb` | 01_cohort_clinical, 02_atlas_overview, 60_plasma_olink |
| S4-S6 | `figures/supplement/annotation.ipynb` | 02_atlas_overview |
| S6, S7, S9, S11, S24 | `figures/supplement/treatment_composition.ipynb` | 10_treatment_effect, 30_spatial_niches, 80_flow_if_he |
| S7, S19 | `figures/supplement/histology.ipynb` | 30_spatial_niches, 80_flow_if_he |
| S8, S11 | `figures/supplement/epithelium.ipynb` | 10_treatment_effect |
| S9-S11 | `figures/supplement/vessels_and_macrophages.ipynb` | 10_treatment_effect |
| S12, S18, S24, S30 | `figures/supplement/plasma.ipynb` | 60_plasma_olink, 70_stool, 80_flow_if_he |
| S13-S16 | `figures/supplement/response.ipynb` | 20_response, 30_spatial_niches, 80_flow_if_he |
| S17, S18 | `figures/supplement/stool.ipynb` | 70_stool |
| S18, S22-S24 | `figures/supplement/neutrophil_states.ipynb` | 02_atlas_overview, 10_treatment_effect, 40_neutrophil_states, 60_plasma_olink |
| S19-S21 | `figures/supplement/niches.ipynb` | 30_spatial_niches |
| S25-S28 | `figures/supplement/pdl1_interferon.ipynb` | 02_atlas_overview, 50_neutrophil_pdl1_ifng, 60_plasma_olink |
| S27 | `figures/supplement/pdl1_interferon_in_situ.ipynb` | 50_neutrophil_pdl1_ifng |
| supplementary pages | `figures/supplement/build_pages.ipynb` | the panels written by the notebooks above |
| Table 1 | `analyses/01_cohort_clinical/03_table_1.ipynb` | `tables/clinical.csv` of the bundle |
| Table S1 | `analyses/02_atlas_overview/04_table_s1.ipynb` | `tables/clinical.csv` and `tables/patients.csv` of the bundle |
| Table S2 | `analyses/60_plasma_olink/03_protein_modules.ipynb` | the plasma protein modules: `protein_modules.parquet`, `module_paired_change.parquet`, `protein_paired_change.parquet` in `results/60_plasma_olink/` (the workbook itself is not built here) |
| Table S5 | `tables/gene_sets/` | the gene sets scored in the analyses ([`tables/README.md`](tables/README.md)) |

Table S3 (antibodies), Table S4 (Xenium add-on panel) and Data S1 are not produced by this repository. Tables are
written as CSV to `results/<folder>/`; the README of each analysis folder lists its panels, and
[`figures/README.md`](figures/README.md) gives for every panel the result files and the notebook behind it.
[`docs/result_files.md`](docs/result_files.md) lists every result file of a complete run with its columns and types
(`checks/list_result_files.py` writes it).

## Run times

`checks/run_all.sh` on an Apple-silicon workstation with 128 GB of memory, one notebook at a time; per notebook in
the folder READMEs.

| what | run time |
|---|---|
| figures only (`--figures-only`) | about 10 min |
| all analysis notebooks, slow steps from `precomputed/` | about 23 min (33 min with the figures) |
| `--build-objects` | about 8 min more, 55 GB of memory |
| `--recompute` | about 7 h more: scCODA sweeps (about 2.5 h with 10 worker processes), 2,000 DESeq2 permutation refits of the B- and plasma-cell contrast (about 3 h), the other slow steps |

## Reproducibility

- Shipped precomputed: the cluster and GPU steps (code in `analyses/00_upstream/` and
  `analyses/05_he_whole_slide/cohort_run/`, outputs in the bundle), UMAP coordinates and clusters, and the slow
  stochastic fits in `precomputed/` (scCODA, Milo, Augur, LIANA, DESeq2 permutations, RNA velocity and pseudotime,
  copy number, T-cell re-embeddings). `--recompute` reruns the fits from the bundle with the seeds of the notebooks.
  scCODA, the DESeq2 permutations, copy number, Augur, LIANA and the T-cell re-embeddings give the shipped tables
  again; Milo and RNA velocity give close, not identical, tables.
- Check a run: `checks/run_all.sh`, then `checks/check_numbers.py` compares the numbers with
  `figures/expected_numbers/` (relative tolerance 1e-6, `--rtol`; name figures to check only those, e.g.
  `checks/check_numbers.py 2 S15`). Run times go to `results/run_times.csv`.
- The notebooks are stored without outputs (`.gitattributes`). In a fresh clone, git lists every executed notebook
  as changed until the output filter is installed: `nbstripout --install` (nbstripout is in `envs/main.lock.txt`).

## License

The code is released under the MIT License ([`LICENSE`](LICENSE)). The license covers the code only. The two
schematics in `docs/` (`study_design.png`, `study_overview.png`) contain icons created in BioRender and are not
covered by it. The gene sets in `tables/gene_sets/` keep the license named in
[`sources.csv`](tables/gene_sets/sources.csv), and the data bundle has its own terms
([`data/README.md`](data/README.md)).

## Contact

For questions about the code, please use the issue tracker of this repository. For questions about the study,
contact the corresponding author, Andreas Pircher (Medical University of Innsbruck).
