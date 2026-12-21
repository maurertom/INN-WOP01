# Environments

| environment | files | needed for |
|---|---|---|
| `innwop01` (main) | `main.yml`, `main.lock.txt` | every analysis and figure notebook except `analyses/05_he_whole_slide/00` and `01` |
| `innwop01-velocity` | `velocity.yml` | `analyses/40_neutrophil_states/05_rna_velocity` and `06_pseudotime` with `RECOMPUTE = True` |
| `innwop01-cnv` | `cnv.yml` | `analyses/10_treatment_effect/31_copy_number` with `RECOMPUTE = True` |
| `innwop01-he` | `he.yml` | `analyses/05_he_whole_slide/00_example_slide` and `01_tissue_and_tiles`; `02_histoplus` with `RECOMPUTE = True` (also a GPU and the HistoPLUS weights) |

`checks/run_all.sh --recompute` runs the velocity and copy-number notebooks with the kernel of their environment;
`analyses/05_he_whole_slide/00` and `01` always run with `innwop01-he`. The commands below run one notebook by hand.
The scANVI training in `analyses/04_external_cohorts/01_gse207422_label_transfer` (`RECOMPUTE`) needs scvi-tools
1.3.3 with PyTorch; see that folder's README.

## Main

```bash
conda env create -f envs/main.yml
conda activate innwop01
pip install -r envs/main.lock.txt
pip install -e .
```

Python 3.12.13 from conda, every package from pip at the versions of `main.lock.txt` (written on macOS, Apple
silicon). `pip install -e .` installs the helper package `innwop` from `src/`.

## Velocity

```bash
CONDA_SUBDIR=osx-arm64 conda env create -f envs/velocity.yml      # CONDA_SUBDIR only on Apple silicon
conda activate innwop01-velocity
python -m ipykernel install --user --name innwop01-velocity
INNWOP_RECOMPUTE=40_neutrophil_states/05_rna_velocity PYTHONPATH=$PWD/src jupyter nbconvert --to notebook \
    --execute --inplace --ExecutePreprocessor.kernel_name=innwop01-velocity \
    analyses/40_neutrophil_states/05_rna_velocity.ipynb
```

scVelo 0.3.4 with numpy below 2 and pandas below 3, Python 3.11, CellRank 2.0.7, Palantir from pip; pinned in
`velocity.yml`.

## Copy number

```bash
conda env create -f envs/cnv.yml
conda activate innwop01-cnv
pip install -e .
pip install ipykernel && python -m ipykernel install --user --name innwop01-cnv
conda activate innwop01                # Jupyter of the main environment, kernel of this one
INNWOP_RECOMPUTE=10_treatment_effect/31_copy_number jupyter nbconvert --to notebook --execute --inplace \
    --ExecutePreprocessor.kernel_name=innwop01-cnv analyses/10_treatment_effect/31_copy_number.ipynb
```

infercnvpy 0.6.1, Python 3.12; pinned in `cnv.yml`. About 6 min and 22 GB of memory.

## H&E whole slide

```bash
conda env create -f envs/he.yml
conda activate innwop01-he
python -m ipykernel install --user --name innwop01-he
for nb in 00_example_slide 01_tissue_and_tiles 02_histoplus 03_tumor_bed 04_slide_readouts; do
    PYTHONPATH=$PWD/src jupyter nbconvert --to notebook --execute --inplace \
        --ExecutePreprocessor.kernel_name=innwop01-he analyses/05_he_whole_slide/$nb.ipynb
done
```

LazySlide 0.12.0, lazyslide-models 0.0.4, wsidata 0.11.0, torch 2.13.0, OpenSlide 4.0.1, OpenCV, Python 3.12.14,
pandas 3; pinned in `he.yml`. GrandQC weights download on first use; the HistoPLUS weights are gated. Without
`RECOMPUTE` the five notebooks take about a minute and at most 5 GB.
