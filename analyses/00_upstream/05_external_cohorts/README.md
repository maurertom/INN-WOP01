# 05 External cohorts

How three public single-cell data sets were obtained, turned into objects and cut into the tables that the analyses
read. The tables are part of the data bundle; the original files are downloaded from the repositories below, and
supplementary tables of the publications from the publisher. The GSE207422 tables are built in
[`analyses/04_external_cohorts/`](../../04_external_cohorts/README.md).

Every notebook and script reads the data folder from the environment variable `INNWOP_DATA_DIR`; the paths below are
relative to it.

| cohort | accession | publication | files here |
|---|---|---|---|
| NSCLC, neoadjuvant anti-PD-1 plus chemotherapy | GEO GSE207422 | Hu et al., 2023 | `GSE207422_hu/` |
| NSCLC, anti-PD-1 treated, immune cells | GEO GSE243013 | Liu et al., Cell 2025 | `GSE243013_liu/` |
| NSCLC, neoadjuvant immunochemotherapy | GSA-Human HRA002509 (raw); Zenodo 13901289 (processed, restricted access) | Yan et al., Nat Genet 2025 | `HRA002509_yan/` |

## GSE207422: reference mapping to the atlas with scANVI

Run in this order. `GSE207422/` stands for `INNWOP/data/GSE207422/`. The model folder `models/INNWOP_Model/` is
relative to the working folder, so `SCANVI_NEW` and `SCANVI_UMAP_NEW` run from the same folder. `Ingest_to_Refer`
and `SCANVI_NEW` do not depend on each other.

| step | what it does | reads | writes |
|---|---|---|---|
| `Ingest_to_Refer.ipynb` | builds the count object from the GEO matrix and the sample table | `GSE207422/GSE207422_NSCLC_scRNAseq_UMI_matrix.txt.gz`, `GSE207422/GSE207422_NSCLC_scRNAseq_metadata.xlsx` | `GSE207422/adata_hu_raw.h5ad` |
| `SCANVI_NEW.ipynb` | trains scVI and scANVI on the atlas (4,000 variable genes, `batch` as batch key, `cell_type_fine` as label) | `INNWOP/adata_final.h5ad` | `models/INNWOP_Model/` |
| `SCANVI_UMAP_NEW.ipynb` | maps the cohort onto the reference model, predicts cell states, places the cells in the atlas UMAP | `INNWOP/adata_final.h5ad`, `models/INNWOP_Model/`, `GSE207422/adata_hu_raw.h5ad` | `INNWOP/adata_hu_new.h5ad` |
| `Basic_Preprocessing_hu.ipynb` | takes over the predicted labels, derives major cell types, harmonizes the clinical columns, combines the cohort with the atlas on the shared genes | `INNWOP/adata_hu_new.h5ad`, `INNWOP/adata_final.h5ad` | `GSE207422/adata_atlas_hu_combined_scanvi_cleaned.h5ad` |
| `Reconstruct_Full_Gene_Notebook.ipynb` | restores all genes shared by both cohorts in the combined object | `GSE207422/adata_atlas_hu_combined_scanvi_cleaned.h5ad`, `INNWOP/adata_final.h5ad`, `GSE207422/adata_hu_raw.h5ad` | `GSE207422/adata_atlas_hu_combined_scanvi_cleaned_ALLGENES.h5ad` |
| `_pool_labels.py` | pools the 73 states of the reference model to the 70 labels of the atlas (`POOL_MAP`: the neutrophil and plasma-cell states that the atlas pools), in `obs` of the file | `GSE207422/adata_atlas_hu_combined_scanvi_cleaned_ALLGENES.h5ad`, `INNWOP/adata_final.h5ad` | `GSE207422/adata_atlas_hu_combined_scanvi_cleaned_ALLGENES.h5ad` (in place) |

In `Basic_Preprocessing_hu.ipynb` the stored read assigns the object to `adata_hu_h`, while the next cells use
`adata_hu`; the step between the two names is not in the stored notebook.

## GSE243013: neutrophils of the immune atlas

`_download.sh` fetches the supplementary files; `_build_h5ad.py` builds one object and writes the neutrophils as a
separate object. `_technical_clusters.py` re-embeds and clusters the neutrophils and removes the clusters whose top
markers are quality-control, doublet or ambient genes. `_neutrophil_states.py` re-embeds and clusters the remaining
cells and gives each cluster one of the eight neutrophil states of the atlas by their marker genes.

## Tables cut from the objects

Both scripts write to `precomputed/50_neutrophil_pdl1_ifng/`.

| script | writes | read by |
|---|---|---|
| `neutrophil_tables.py` | one row per neutrophil of GSE243013 and HRA002509 (library, labels, library size, *CD274* count, technical or contamination flag); only the GSE243013 table is part of the data bundle | `analyses/50_neutrophil_pdl1_ifng/05_external_cohorts` (Figure 6K, GSE243013 only) |
| `gse243013_ifng_supply.py` | per GSE243013 patient, *IFNG* counts of T and NK cells and library size; the state of every neutrophil (`gse243013_ifng_supply.csv`, `gse243013_neutrophil_states.parquet`) | `analyses/50_neutrophil_pdl1_ifng/25_external_cohort_sensitivity` (Figure S28C) |

Recurrence-free survival and histology of the GSE243013 patients are shipped beside them
(`gse243013_recurrence.csv`, `gse243013_histology.csv`).

## HRA002509: processed object of the authors

`_export_rds.R` exports the processed Seurat object to plain files; `_build_h5ad.py` rebuilds them as an AnnData
object with the layout of the atlas; `_gse207422_overlap.py` lists the libraries shared with GSE207422, which are
left out.

## Software

scANVI: GPU node, scvi-tools 1.3.3. All other scripts: the main environment of this repository; the Seurat export in R
with SeuratObject.
