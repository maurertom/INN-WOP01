# 05 H&E whole slide

The H&E read-outs (lymphocytes and tertiary lymphoid structures, TLS, in the tumor bed;
`precomputed/80_flow_if_he/he_slide_readouts.csv`) come from a cohort run on 51 whole-slide images; its scripts are in
[`cohort_run/`](cohort_run/), shown and not run. The notebooks follow one slide, the resection of NSCLC_P38 (treated,
MPR), from the image to its three rows of the table and its three TLS. Results go to `results/05_he_whole_slide/`.

| notebook | what it does | reads | writes | run time | panels |
|---|---|---|---|---|---|
| `00_example_slide.ipynb` | opens the image, lists the levels; the slide with its tissue outline and the two fields of `02` | `slides/NSCLC_P38_A.svs`, `precomputed/05_he_whole_slide/slide.csv`, `tissue_polygons.parquet`, `fields.csv`, `field_*.png` | `slide_levels.csv` | 6 s | none |
| `01_tissue_and_tiles.ipynb` | tissue by Otsu's method, the 560 px tiles and tissue by GrandQC; the bed with the new GrandQC tissue | the image, `slide.csv`, `tissue_polygons.parquet`, `tiles_40x.parquet`, `region_grid.parquet` | `tissue_otsu.parquet`, `tissue_grandqc.parquet`, `tiles_40x.parquet`, `tissue_and_tiles_check.csv` | 20 s | none |
| `02_histoplus.ipynb` | HistoPLUS nuclei as outlines on two 300 µm fields; with `RECOMPUTE = True` HistoPLUS on a window or the whole slide | `histoplus_cells.parquet`, `slide.csv`, `fields.csv`, `field_*.png`, `field_outlines.parquet`, `tissue_polygons.parquet`, `region_grid.parquet`; with `RECOMPUTE` also the image and `he_slide_readouts.csv` | `histoplus_fields.png`; with `RECOMPUTE`: `histoplus_recomputed.parquet`, `histoplus_agreement.csv`, `histoplus_agreement_by_class.csv` | 6 s; window 17 min | none |
| `03_tumor_bed.ipynb` | tumor bed and 500 µm margin by `cohort_run/20_cohort_region.py` | `conic_cells.parquet`, `tissue_polygons.parquet`, `slide.csv`, `region_grid.parquet`, `he_slide_readouts.csv` | `NSCLC_P38_A_region.npz`, `NSCLC_P38_A_region.json`, `tumor_bed_check.csv` | 5 s | none |
| `04_slide_readouts.ipynb` | the slide's read-out rows by `cohort_run/21_cohort_readouts.py`; the score and numbers of the three example TLS | the region of `03`, `histoplus_cells.parquet`, `conic_cells.parquet`, `tissue_polygons.parquet`, `tls_polygons.parquet`, `slide.csv`, `he_slide_readouts.csv`, `tls_bed_example.csv` | `slide_readouts.csv`, `slide_readouts_check.csv`, `tls_candidates.csv`, `tls_example.csv` | 9 s | none |

`example_slide.py` points the readers of `cohort_run/cohort_lib.py` at the flat tables of the bundle, so that the two
cohort scripts run here unchanged.

## Stored inputs (`precomputed/05_he_whole_slide/`)

- `histoplus_cells.parquet`: HistoPLUS nuclei (centroids and classes);
- `tissue_polygons.parquet`: Otsu and GrandQC tissue;
- `conic_cells.parquet`: nuclei of the second detector (KongNet, six CoNIC classes, TIAToolbox), the cellularity
  signal of the bed;
- `tls_polygons.parquet`: TLS and germinal centers of HookNet-TLS;
- `field_tumor_bed.png`, `field_lymphoid_aggregate.png`, `field_outlines.parquet`: two 300 µm fields cut from level 0
  and the outlines of their HistoPLUS nuclei;
- `tiles_40x.parquet`, `region_grid.parquet`: tiles and region grids of the cohort run.

The tumor bed was delineated automatically from cell density and tissue solidity and reviewed by a pathologist;
read-outs use the automated outline. The outline drawn in Figure 2D and S7B is extended to the tissue edge.

## The image

`slides/NSCLC_P38_A.svs` (1.97 GB): the four levels of the scan (level 0: 107,134 x 85,235 pixels at 0.26266 µm per
pixel, 40x), JPEG tiles of 256 pixels; OpenSlide reads it as an Aperio file. Its SHA-256 is in `slide.csv`.

## Model weights

None of the weights is part of the data bundle.

| model | used in | weights | licence | what a reader must do |
|---|---|---|---|---|
| HistoPLUS, 40x | `02` with `RECOMPUTE`; the cohort run | Hugging Face `Owkin-Bioptimus/histoplus`, gated | CC BY-NC-ND 4.0 | request access, `hf auth login` |
| GrandQC tissue (and artifacts) | `01`; the cohort run | Hugging Face `RendeiroLab/LazySlide-models` | GrandQC code CC BY-NC-SA 4.0 | nothing; downloaded on first use |
| KongNet, CoNIC classes (`KongNet_CoNIC_1`) | the cohort run only | TIAToolbox pretrained weights, Hugging Face `TIACentre/TIAToolbox_pretrained_weights` | that of its training data (CoNIC) | nothing; downloaded by TIAToolbox |
| HookNet-TLS | the cohort run only | Zenodo record 10614942 (`weights.h5`) | weights CC BY-NC 4.0, code MIT | download; build the container (Linux, Apptainer or Docker) |

## The cohort run (shown, not run)

51 slides (50 resections and one pre-treatment biopsy of 49 patients) scanned at 40x (0.26266 µm per pixel), each
step once per slide. Machine paths are `/path/to/data` (`DATA_DIR`), the cluster partition `GPU_PARTITION`.

| file | what it does |
|---|---|
| `cohort_run/hp_lib.py` | settings of the HistoPLUS run (40x model, 560 px tiles, overlap 0.2, no size filter) |
| `cohort_run/01_run_histoplus.py` | tissue by Otsu's method, tiling and HistoPLUS on one slide through LazySlide |
| `cohort_run/04_tissue_artifact.py` | Otsu and GrandQC tissue and the GrandQC artifacts of one slide (the cohort run used `--models otsu,grandqc`) |
| `cohort_run/run_histoplus.sbatch`, `run_qc.sbatch` | the batch jobs of the two scripts above, one per slide, on an H200 GPU |
| `cohort_run/run_tia_wsi.py`, `run_tia.sbatch` | the second detector (`KongNet_CoNIC_1`, TIAToolbox) on one slide, and its batch job |
| `cohort_run/cohort_lib.py` | readers of the three detection outputs; rasterization |
| `cohort_run/20_cohort_region.py` | tumor bed and 500 µm margin on a 250 µm grid from cellularity (nuclei of the second detector per mm2) and solidity (Otsu over GrandQC tissue), each thresholded per slide with Otsu's method |
| `cohort_run/21_cohort_readouts.py` | per-slide read-outs in bed, margin and whole tissue: cell and lymphocyte densities and fractions, TLS and germinal centers |

| software | version | where |
|---|---|---|
| LazySlide, lazyslide-models, wsidata | 0.12.0, 0.0.4, 0.11.0 | GPU server, with torch 2.11.0 (CUDA 12.8); HistoPLUS, Otsu and GrandQC |
| HistoPLUS | 40x model (`histoplus_cellvit_segmentor_40x`) | GPU server |
| TIAToolbox | 2.1.3, Python 3.12.14, torch 2.11.0 and torchvision 0.26.0 (CUDA 12.8), timm 1.0.27, numpy 2.4.3, openslide-python 1.4.3 | GPU server; second detector |
| HookNet-TLS | DIAGNijmegen/pathology-hooknet-tls at 0.52532 µm per pixel, weights of Zenodo 10614942 | CPU cluster, Apptainer container |
| region and read-out scripts | numpy, scipy, scikit-image and OpenCV of the GPU server's environment | GPU server, next to the detection outputs |

## Running

`00`, `01` and `02` with `RECOMPUTE = True` need `envs/he.yml` (LazySlide, OpenSlide; see `envs/README.md`); `02` to
`04` run in the main environment. Run `00` to `04` in order. `checks/run_all.sh` runs `00` and `01` with the kernel
`innwop01-he` when it is installed. About a minute and at most 5 GB of memory; image 2 GB, stored detections 41 MB.
No other folder reads these results; `80_flow_if_he/04_he_readouts` reads the shipped read-out table.
