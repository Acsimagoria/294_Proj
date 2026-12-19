#!/bin/bash
#SBATCH --job-name=s15ood
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=./logs/s15_%j.log
cd .
python -I src/s15_ood.py out/s1 out/ccle out/s4 ${S15_OUT:-out/s15}
echo "=== S15 DONE ==="
