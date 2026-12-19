#!/bin/bash
#SBATCH --job-name=scvi
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=./logs/scvi_%j.log
cd .
python -I src/s3_scvi.py out/rna out/rna 32 4000
echo "=== SCVI DONE ==="
