#!/bin/bash
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:30:00
#SBATCH --output=./logs/%x_%j.log
cd .
python -I "$@"; echo "=== EXIT $? ==="
