# 04 External cohorts

The tables of GSE207422 (Hu et al., 2023; neoadjuvant anti-PD-1 plus chemotherapy), built from its two GEO files and
the stored output of its scANVI mapping onto the atlas (code in
[`00_upstream/05_external_cohorts/`](../00_upstream/05_external_cohorts/README.md), with the other external cohorts).

| notebook | what it does | reads | writes | run time | panels |
|---|---|---|---|---|---|
| `00_gse207422_counts.ipynb` | the UMI matrix as a sparse count object, the libraries with tissue, arm, response, histology and residual tumor, and the genes shared with the atlas | `external/gse207422/` of the data folder (below), atlas genes | `gse207422_counts.h5ad`, `gse207422_libraries.csv`, `gse207422_shared_genes.csv` | 84 s | none |
| `01_gse207422_label_transfer.ipynb` | stored state, latent space and UMAP position of each cell; pooled states and major cell type; the reference classifier on the stored latent space; the atlas labels at the time of the mapping. `RECOMPUTE = True` trains and maps again | the object of `00`, `precomputed/04_external_cohorts/`, repo `annotation/label_renames.csv`, `neutrophil_pooling.csv`, `cell_type_from_fine.csv`, atlas labels | `gse207422_labels.parquet`, `atlas_labels_at_mapping.parquet` | 5 s | none |
| `02_gse207422_tables.ipynb` | joint UMAP and cell counts of both cohorts, malignant cells with their counts, neutrophils with library size, *CD274*, the IFN-gamma module genes and eight housekeeping genes | the object of `00`, the results of `01`, atlas labels and UMAP | `gse207422_joint_umap.parquet`, `gse207422_joint_tumor_counts.parquet`, `gse207422_joint_fine_counts.parquet`, `gse207422_malignant_cells.csv`, `gse207422_malignant_counts.parquet`, `gse207422_neutrophils.parquet`, `gse207422_neutrophil_genes.parquet` | 10 s | none |
| `03_gse207422_check.ipynb` | compares each table of `02` and the gene list of `00` with its copy in `precomputed/10_treatment_effect/` and `precomputed/50_neutrophil_pdl1_ifng/` | both | `gse207422_check.csv` | 12 s | none |

Download `GSE207422_NSCLC_scRNAseq_UMI_matrix.txt.gz` (184,001,817 bytes) and
`GSE207422_NSCLC_scRNAseq_metadata.xlsx` (11,323 bytes) from the supplementary files of
https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE207422 into `external/gse207422/` inside the data folder
(`data/external/gse207422/` by default), or name another folder in `INNWOP_GSE207422_DIR`. Without them the notebooks
print what to download and do nothing else. Sizes and SHA-256 are in `geo_files.py`.

Stored in `precomputed/04_external_cohorts/`: the prediction, the 10-dimensional latent space and the UMAP position of
every GSE207422 cell (`gse207422_scanvi_mapping.parquet`), and from the reference model the training labels
(`scanvi_reference_labels.parquet`), its 4,000 genes (`scanvi_reference_genes.csv`) and its classifier
(`scanvi_reference_classifier.parquet`).

The model: scvi-tools 1.3.3; scVI then scANVI on all 769,055 atlas cells, 10 latent dimensions, two layers of 128,
libraries as batch; scVI for up to 200 epochs with early stopping, scANVI for 100; the 4,000 genes are the variable genes of the atlas counts (`seurat_v3`,
by library). The query was trained for 100 epochs with the reference weights frozen; the UMAP position comes from
`scanpy.tl.ingest` onto the atlas UMAP.

To read the built tables in place of the copies in `precomputed/`, set
`INNWOP_GSE207422_TABLES=results/04_external_cohorts` (or `gse207422_tables` in `config.yml`).

Run `00` to `03` in order (main environment, about 2 minutes, 6 GB of memory, 1.5 GB of disk).

`RECOMPUTE = True` in `01` trains scVI and scANVI again with the stored genes and labels, maps the counts of `00` and
writes how many cells keep their state and major cell type (`gse207422_label_agreement.csv`). It needs scvi-tools
1.3.3 with PyTorch (not in [`envs/`](../../envs/README.md)) and 30 to 40 GB of memory.
