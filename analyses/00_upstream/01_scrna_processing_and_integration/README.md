# 01 Processing and integration of the single-cell RNA-seq data

Count matrices of all samples (both cohorts; tumor, adjacent lung and pretreatment biopsies) were filtered per
sample, processed in one run of nf-core/scdownstream, and given layers, highly variable genes and patient metadata.
The output is `objects/atlas_pipeline_output.h5ad` of the data bundle.

Every notebook reads the data folder from the environment variable `INNWOP_DATA_DIR`; the paths below are relative
to it.

## Run order

| step | what it does | reads | writes |
|---|---|---|---|
| `1_Basic_Filtering.ipynb` | per-sample filter: more than 1,000 and fewer than 100,000 counts, at least 250 and fewer than 8,000 genes, less than 40% mitochondrial counts, genes in at least 10 cells; cells tagged TU or GG (all cells of an untagged sample) kept | `INNWOP/h5ad_unfiltered/h5ad_files/*.h5ad` | `INNWOP/h5ad_unfiltered/filtered_qc/<sample>_filtered.h5ad`, `sample_overview.csv`, `samplesheet_filtered.csv`, QC plots in `img/` |
| nf-core/scdownstream (`nextflow/`) | merges the samples, removes doublets, integrates with scVI, clusters, annotates with CellTypist | `samplesheet_filtered.csv` | `results_gpu_scrublet/finalized/merged.h5ad` |
| `2_First_Look_Adata_Scrublet.ipynb` | corrects sample and tissue labels, joins the clinical metadata, standardizes the column names | `results_gpu_scrublet/finalized/merged.h5ad` | `INNWOP/adata_final_metadata.h5ad` |
| `3_Normalization.ipynb` | counts in `.raw` and `layers["counts"]`; median-library-size normalization and log1p into `layers["log1p_norm"]` and `X` | `INNWOP/adata_final_metadata.h5ad` | `INNWOP/adata_final_metadata.h5ad` |
| `4_HVGs.ipynb` | flags 5,000 highly variable genes (`seurat_v3` on counts); no gene removed | `INNWOP/adata_final_metadata.h5ad` | `INNWOP/adata_final_metadata.h5ad` |
| `5_AddMetadata.ipynb` | response groups from the percentage of residual viable tumor | `INNWOP/adata_final_metadata.h5ad` | `INNWOP/adata_final_metadata.h5ad`, read by `02_scrna_annotation/01_Coarse_Annotation` |

Files of the pipeline run in `nextflow/`:

| file | what it is |
|---|---|
| `params_recorded_run.json` | run parameters as the pipeline recorded them (the reference) |
| `params_scrublet.yaml` | parameter file passed on the command line (`integration_hvgs` 5000 here, 3000 in the run) |
| `gpu_cluster.config` | executor, queues and container cache |
| `software_versions.yml` | versions per pipeline module |

## The pipeline run

```
nextflow run nf-core/scdownstream -profile apptainer,gpu -r dev -c gpu_cluster.config \
    -params-file params_scrublet.yaml --doublet_detection scrublet --doublet_rate 0.02 \
    --outdir <results> -w <work> -resume
```

Revision `566308ff6b643586c759f3a40142f46dbc85fd40` of `dev` (v0.0.1dev), Nextflow 25.04.0.

Settings: ambient RNA estimated with decontX, integration on uncorrected counts; cells with at least 200 genes, at
least 500 counts and at most 25% mitochondrial counts; Scrublet doublets (rate 0.02) removed; scVI on 3,000 variable
genes (30 latent dimensions, 128 hidden units, 2 layers, gene-wise dispersion, ZINB); Leiden at 0.2, 0.5, 1.0, 2.0
and UMAP on the scVI space; CellTypist `Human_Lung_Atlas`. The merged object holds 841,377 cells; 769,055 remain
after annotation.

## Software

| software | version | recorded in |
|---|---|---|
| BD Rhapsody WTA Analysis Pipeline (Seven Bridges) | v2.0 | Methods of the paper |
| nf-core/scdownstream | v0.0.1dev, `566308f` | Nextflow run history, `software_versions.yml` |
| Nextflow | 25.04.0 | `software_versions.yml` |
| Scrublet (through scanpy) | scanpy 1.11.2 | `software_versions.yml` |
| decontX (celda) | 1.22.0 | `software_versions.yml` |
| scvi-tools | 1.4.1 | `software_versions.yml` |
| CellTypist | 1.6.3 | `software_versions.yml` |
| scanpy (in the pipeline) | 1.11.5 | `software_versions.yml` |
| scanpy, anndata (notebooks) | 1.11.3, 0.11.4 | notebook environment |

## Output in the data bundle

`objects/atlas_pipeline_output.h5ad`: all 841,377 cells with counts, scVI latent space (`obsm["X_scvi"]`), UMAP,
Leiden clusters at four resolutions and CellTypist labels, with public sample, patient and cell names (tissue tag as
`sample_tag`). The notebook steps after the run are repeated from it in `analyses/03_annotation/00_pipeline_output`.
Patient-level columns are in `tables/clinical.csv`.
