# Upstream steps

How the data bundle was made: the pipeline outputs and tables from which `analyses/03_annotation/` builds the
single-cell atlas (`objects/atlas.h5ad`) and the Xenium object (`objects/xenium.h5ad`), and the annotation notebooks
whose decisions it applies. Most steps ran on a GPU cluster; nothing here is re-run from this repository.

The notebooks and scripts are the code that was run, with outputs cleared, patient identifiers removed, a short note
before every code cell and the imports at the top. The data folder is read from the environment variable
`INNWOP_DATA_DIR` (set it before starting Jupyter or a script); paths below it are as they were. A cell that held a
sample-to-patient table or internal file names is replaced by a one-line comment. Several notebooks import the
group's helper package `scanpy_helpers` or `src.spatial_helpers`, which are not part of this repository, so the
notebooks cannot run from here as they are. `spatial_helpers` is public in
[icbi-lab/crc-atlas](https://github.com/icbi-lab/crc-atlas/tree/main/src/spatial_helpers). Each folder README gives
the run order with the files each step reads and writes.

Three cell states that these notebooks name are kept in the atlas but not analyzed (`stressed T cells`,
`Stressed B cells`, `NAN high MT`), and several labels were renamed or pooled after these notebooks, in the atlas
and in the Xenium object. Neither step is in this folder: both are runnable steps of
[`analyses/03_annotation/`](../03_annotation/README.md), driven by `tables/annotation/excluded_states.csv`,
`label_renames.csv`, `neutrophil_pooling.csv` and `xenium_state_renames.csv`.

| step | where it ran | tool and version | output in the data bundle |
|---|---|---|---|
| [01 processing and integration](01_scrna_processing_and_integration/) | SLURM cluster, Apptainer, A100 GPU nodes | nf-core/scdownstream v0.0.1dev (`566308f`), Nextflow 25.04.0; Scrublet via scanpy 1.11.2, decontX (celda 1.22.0), scvi-tools 1.4.1, CellTypist 1.6.3 | `objects/atlas_pipeline_output.h5ad` |
| [02 annotation](02_scrna_annotation/) | Jupyter on the same cluster; neutrophil object on a workstation | scanpy 1.11.3, leidenalg 0.10.2 | `cell_type`, `cell_type_fine` of `objects/atlas.h5ad`; `objects/compartments/` |
| [03 Xenium object and niches](03_xenium_object_and_niches/) | same cluster, A100 GPU nodes; Figure 4 pictures on a workstation | Xenium Onboard Analysis 4.0.1; SpatialData 0.2.3 and 0.5.0; scvi-tools 1.1.6; CellCharter 0.3.5; NicheCompass 0.3.1 | `objects/xenium.h5ad`, `objects/xenium_cells.parquet`; pictures of the Xenium fields of Figure 4 (`assets/xenium/`, `precomputed/30_spatial_niches/`) |
| [04 RNA velocity counting](04_rna_velocity_counting/) | merging on the cluster; transfer on a workstation | velocyto 0.17.17; scVelo 0.3.3, loompy 3.0.8 (merge); scVelo 0.3.4 (transfer) | `objects/neutrophil_velocity.h5ad` |
| [05 external cohorts](05_external_cohorts/) | scANVI on the cluster; other builds on a workstation | scvi-tools 1.3.3 (scANVI); Seurat export in R | `precomputed/04_external_cohorts/`; GSE207422 and GSE243013 tables under `precomputed/10_treatment_effect/` and `precomputed/50_neutrophil_pdl1_ifng/` |
| [06 stool profiling](06_stool_profiling/) | sequencing laboratory; count tables on the cluster | Kraken2 and Bracken with a HumGut index; HUMAnN v4.0.0.alpha.1 | `tables/stool/` |
| [07 H&E cell detection](../05_he_whole_slide/README.md) | GPU server; CPU cluster for HookNet-TLS | LazySlide 0.12.0 with HistoPLUS (40x); TIAToolbox 2.1.3 (KongNet, CoNIC classes); HookNet-TLS | `precomputed/80_flow_if_he/he_slide_readouts.csv`; `precomputed/05_he_whole_slide/` |
| [08 metabolic tasks](08_metabolic_tasks/) | cluster of step 01, CPU node | scCellFie 0.4.8, Recon2.2 task database | `precomputed/` |

The bundle layout is in `data/README.md`; its `schema.yml` lists every file.
