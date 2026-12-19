#!/bin/bash
#SBATCH --job-name=s26dump
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=./logs/s26dump_%j.log
cd .
export S15_DUMP=1 S15_N_LINEAGE=4
python -I src/s15_ood.py out/s1 out/ccle out/s4 out/s26
echo "=== EXIT $? ==="
