#!/bin/bash
#SBATCH --job-name=s11
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=./logs/s11_%j.log
cd .
python -I src/s11_matched_power.py out/ccle out/s5fold out/ccle_fold out/s1 out/rna out/s11
echo "=== S11 DONE ==="
