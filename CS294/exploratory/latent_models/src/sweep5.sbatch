#!/bin/bash
#SBATCH --job-name=pfold
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=./logs/sweep5_%j.log
cd .
for K in 0 1 2 3 4; do
  python -I src/train_v4.py --outdir out/s5fold --name pf$K --likelihood studentt \
    --detection selfmask --latent 64 --protein_fold $K --n_protein_folds 5 || echo "FAILED $K"
done
echo "===PFOLD DONE"
