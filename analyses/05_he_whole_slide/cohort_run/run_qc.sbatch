#!/bin/bash
# Otsu and GrandQC tissue and the GrandQC artifacts of one slide (04_tissue_artifact.py): sbatch run_qc.sbatch <slide>
#SBATCH -p GPU_PARTITION
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=16
#SBATCH --mem=120G
#SBATCH -t 4:00:00
#SBATCH -o /path/to/data/cohort/logs/%x_%j.out
#SBATCH -e /path/to/data/cohort/logs/%x_%j.out
DATA_DIR=/path/to/data
export HP_SLIDE_DIRS=$DATA_DIR/cohort/slides
export HP_ZARR_DIR=$DATA_DIR/cohort/zarr
export HF_HOME=$DATA_DIR/hf_cache
export PYTHONNOUSERSITE=1 OMP_NUM_THREADS=8
cd $DATA_DIR/cohort/kit
exec $DATA_DIR/micromamba/envs/lazyslide/bin/python 04_tissue_artifact.py \
     --slide "$1" --models otsu,grandqc --device cuda
