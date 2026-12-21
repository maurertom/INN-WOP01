#!/bin/bash
# HistoPLUS on one whole slide with the settings of hp_lib.py, one job per slide: sbatch run_histoplus.sbatch <slide>
#SBATCH -p GPU_PARTITION
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=16
#SBATCH -t 8:00:00
#SBATCH -o /path/to/data/cohort/logs/%x_%j.out
#SBATCH -e /path/to/data/cohort/logs/%x_%j.out
DATA_DIR=/path/to/data
export HP_SLIDE_DIRS=$DATA_DIR/cohort/slides
export HP_ZARR_DIR=$DATA_DIR/cohort/zarr
export HF_HOME=$DATA_DIR/hf_cache
export PYTHONNOUSERSITE=1 OMP_NUM_THREADS=8
cd $DATA_DIR/cohort/kit
exec $DATA_DIR/micromamba/envs/lazyslide/bin/python 01_run_histoplus.py \
     --slide "$1" --model histoplus --tile-px 560 --whole-slide --device cuda
