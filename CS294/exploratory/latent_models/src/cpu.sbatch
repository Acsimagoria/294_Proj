#!/bin/bash
#SBATCH --cpus-per-task=8
#SBATCH --mem=20G
#SBATCH --time=03:00:00
#SBATCH --output=./logs/%x_%j.log
cd .
python -I "$@"; echo "=== EXIT $? ==="
