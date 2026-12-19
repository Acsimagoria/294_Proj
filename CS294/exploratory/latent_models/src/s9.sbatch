#!/bin/bash
#SBATCH --job-name=s9
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=./logs/s9_%j.log
cd .
python -I src/s9_crossplatform.py out/ccle out/ccle_fold out/s1 out/rna out/s9
echo "=== S9 DONE ==="
