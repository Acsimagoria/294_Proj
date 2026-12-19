#!/bin/bash
#SBATCH --job-name=s7
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=./logs/s7_%j.log
cd .
python -I src/s7_leakfree.py out/s5fold out/s1 out/rna out/s7 5
echo "=== S7 DONE ==="
