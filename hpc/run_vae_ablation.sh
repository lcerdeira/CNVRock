#!/bin/bash
#SBATCH --job-name=vae_ablation
#SBATCH --output=/home/lshlt19/CNVRock/logs/vae_ablation_%j.out
#SBATCH --error=/home/lshlt19/CNVRock/logs/vae_ablation_%j.err
#SBATCH --time=06:00:00
#SBATCH --mem=96G
#SBATCH --cpus-per-task=8
#SBATCH --partition=normal

# VAE-baseline ablation across all three organisms with a chromosomal store:
# simple median vs the reviewer's 7-locus MLST denominator vs the VAE.
#
# Previously this script passed --meta, --cabbage and --kleborate, which
# analysis/vae_ablation.py has never accepted, so the job died on argparse
# before doing any work; the committed results were produced by hand instead.
# The arguments are gone and the organism defaults now live in the Python.
#
# Memory: the spike-in loop copies the depth matrix once per replicate. The
# KpSC 10k store is the large one (~10k x 5.3k float32); 96G leaves headroom
# for the four baselines held simultaneously.
#
# Usage:
#   sbatch hpc/run_vae_ablation.sh                 # all three organisms
#   sbatch hpc/run_vae_ablation.sh ecoli saureus   # only these

set -eo pipefail
REPO=/home/lshlt19/CNVRock
cd "$REPO"

PY="$HOME/miniconda3/envs/cnvrock/bin/python"

# Each positional argument becomes a --organism flag; none means all three.
ORG_ARGS=()
for o in "$@"; do ORG_ARGS+=(--organism "$o"); done

echo "== MLST coordinates in use =="
column -t "$REPO/assets/mlst_loci.tsv" || cat "$REPO/assets/mlst_loci.tsv"
echo

"$PY" analysis/vae_ablation.py \
    --repo    "$REPO" \
    --out-dir "$REPO/data/results/vae_ablation" \
    "${ORG_ARGS[@]}"
