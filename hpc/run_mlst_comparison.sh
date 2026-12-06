#!/bin/bash
#SBATCH --job-name=mlst_cmp
#SBATCH --output=/home/lshlt19/CNVRock/logs/mlst_cmp_%j.out
#SBATCH --error=/home/lshlt19/CNVRock/logs/mlst_cmp_%j.err
#SBATCH --time=02:00:00
#SBATCH --mem=48G
#SBATCH --cpus-per-task=4
#SBATCH --partition=normal

# The reviewer's MLST-locus normalisation vs the VAE baseline, scored on
# S. aureus mecA presence against AMRFinder+ plus a spike-in recovery test.
#
# Re-run after correcting two of the seven MLST coordinates (arcC was off by
# 2.7 Mb, yqiL by 137 kb). Coordinates now come from assets/mlst_loci.tsv.
#
# Usage:
#   sbatch hpc/run_mlst_comparison.sh

set -eo pipefail
REPO=/home/lshlt19/CNVRock
cd "$REPO"

PY="$HOME/miniconda3/envs/cnvrock/bin/python"

echo "== S. aureus MLST coordinates in use =="
grep -E '^(organism|saureus)' "$REPO/assets/mlst_loci.tsv" | column -t || true
echo

"$PY" analysis/mlst_normalisation_comparison.py
