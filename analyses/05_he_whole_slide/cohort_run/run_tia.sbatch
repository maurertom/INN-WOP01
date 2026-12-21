#!/bin/bash
# The second detector on one whole slide (run_tia_wsi.py): sbatch run_tia.sbatch <slide> KongNet_CoNIC_1
#SBATCH -p GPU_PARTITION
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=32
#SBATCH -t 12:00:00
#SBATCH -o /path/to/data/cohort/logs/%x_%j.out
#SBATCH -e /path/to/data/cohort/logs/%x_%j.err
DATA_DIR=/path/to/data
export HF_HOME=$DATA_DIR/tiabench/cache/hf
export TIATOOLBOX_HOME=$DATA_DIR/tiabench/cache/tiatoolbox
cd $DATA_DIR/tiabench
exec $DATA_DIR/micromamba/envs/tiabench/bin/python -u run_tia_wsi.py \
  --slide $DATA_DIR/cohort/slides/$1.svs --model "$2" \
  --out $DATA_DIR/cohort/results --batch 32 --workers 8
