#!/bin/bash
#SBATCH --job-name=leiden_gpu
#SBATCH --output=logs/leiden_gpu_output_%j.txt
#SBATCH --error=logs/leiden_gpu_error_%j.txt
#SBATCH --account=<project>
#SBATCH --partition=zen3_0512_a100x2
#SBATCH --qos=zen3_0512_a100x2
#SBATCH --gres=gpu:1
#SBATCH --time=4:00:00
DATA_DIR="$INNWOP_DATA_DIR"

source ~/.bashrc
conda activate scvi_gpu_env
export LD_LIBRARY_PATH="$DATA_DIR/.conda_envs/scvi_gpu_env/lib:$LD_LIBRARY_PATH"
export OMNIPATH_AUTOLOAD=false
mkdir -p logs

echo "GPU Leiden clustering, started $(date)"
echo "Node: $(hostname)"
echo "GPU: $(nvidia-smi --query-gpu=name --format=csv,noheader)"

python run_leiden_gpu.py

echo "Finished: $(date)"
