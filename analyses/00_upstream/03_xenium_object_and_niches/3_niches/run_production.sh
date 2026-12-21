#!/bin/bash
#SBATCH --job-name=nc_full
#SBATCH --output=logs/nc_output_%j.txt
#SBATCH --error=logs/nc_error_%j.txt
#SBATCH --account=<project>
#SBATCH --partition=zen3_0512_a100x2
#SBATCH --qos=zen3_0512_a100x2
#SBATCH -N 1
#SBATCH --gres=gpu:2
#SBATCH --time=48:00:00
DATA_DIR="$INNWOP_DATA_DIR"

source ~/.bashrc
conda activate nichecompass
export LD_LIBRARY_PATH="$DATA_DIR/.conda_envs/nichecompass/lib:$LD_LIBRARY_PATH"
export OMNIPATH_AUTOLOAD=false
mkdir -p logs

echo "NicheCompass production run, started $(date)"
python run_nichecompass.py
echo "Finished: $(date)"