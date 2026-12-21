# 04 Spliced and unspliced counts for RNA velocity

Spliced and unspliced reads were counted with velocyto from the BD Rhapsody BAM files, the loom files were merged
onto the atlas cells, and the neutrophil counts were carried over to the neutrophil object. The tumor neutrophil
counts are `objects/neutrophil_velocity.h5ad` of the data bundle.

The data folder is read from the environment variable `INNWOP_DATA_DIR`; set it before starting Jupyter or the
script.

## Notebooks and script in run order

All files are below the data folder, except `barcodes_by_batch/`, which is written to the working folder.

| notebook or script | what it does | reads | writes |
|---|---|---|---|
| `Get_Barcodes_for_velocito` | cell barcodes of the atlas per sample, the input of velocyto | `INNWOP/adata_final.h5ad` (annotation step) | `barcodes_by_batch/batches.txt`, `barcodes_by_batch/<sample>_barcodes.tsv` |
| (velocyto run) | spliced and unspliced counts per sample | BAM files, barcode files | loom files in `INNWOP/LOOM/` and `INNWOP/LOOM_2/` |
| `Merge_Loom_Files` | first batch of loom files: each loom file matched to its sample by barcode overlap, cells renamed to atlas names, spliced and unspliced layers merged into the atlas; duplicate and two-sample loom files listed by hand | `INNWOP/adata_final.h5ad`, `INNWOP/LOOM/*.loom` | `INNWOP/adata_with_velocity.h5ad` |
| `Merge_Loom_Files_LOOM2` | the same for the second batch; duplicate and two-sample loom files found from the overlap table | `INNWOP/adata_final.h5ad`, `INNWOP/LOOM_2/*.loom` | `INNWOP/adata_with_velocity_LOOM2.h5ad` |
| `paga_velocity_by_condition_allTissue` | neutrophils of all tissues from both merged objects (second batch only for samples not in the first); moments and velocities with scVelo (`mode="stochastic"`); PAGA per `response_coarse` group | `INNWOP/adata_with_velocity.h5ad`, `INNWOP/adata_with_velocity_LOOM2.h5ad` | `INNWOP/adata_neutrophils_velocity_all_samples.h5ad`, `INNWOP/paga_velocity_by_condition_allTissue.pdf` |
| `_prep_transfer.py` | spliced, unspliced, moment and velocity layers transferred onto the neutrophil object by cell name (tumor; `NAN high MT` dropped) | `INNWOP/adata_n.h5ad` (annotation step), `INNWOP/adata_neutrophils_velocity_all_samples.h5ad` | `neutrophil_velocity/adata_neu_velocity_TU.h5ad`, `neutrophil_velocity/prep_summary.json` |

Loom files: 56 (32 and 24), velocyto 0.17.17, counting logic `Default`, loom specification 3.0.0. BAM files were
preprocessed with samtools as in Salcher et al. (2022).

In `Merge_Loom_Files` the cell that listed the excluded and two-sample loom files by their internal library codes is
not shown, so `MULTI_SAMPLE_LOOMS` is not defined in the stored notebook; the list must be filled in before it is run.

`_prep_transfer.py` drops `NAN high MT`, one of the three states that are not analyzed
([`tables/annotation/excluded_states.csv`](../../../tables/annotation/excluded_states.csv)).

## Software

Merging and the first velocity run: Jupyter on the cluster of step 01. Transfer: a workstation, in the velocity
environment of this repository.

| software | version | recorded in |
|---|---|---|
| velocyto | 0.17.17 | loom file attributes |
| scVelo, loompy, scanpy (merge, first velocity run) | 0.3.3, 3.0.8, 1.11.4 | notebook environment |
| scVelo (transfer and velocity analyses of the paper) | 0.3.4 | environment file of this repository |

## Output in the data bundle

Spliced and unspliced counts of the tumor neutrophils, with moments and the first velocity layer, in
`objects/neutrophil_velocity.h5ad`, the start of `analyses/40_neutrophil_states/05_rna_velocity`.
