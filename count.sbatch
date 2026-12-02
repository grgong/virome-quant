#!/usr/bin/env bash
#SBATCH --job-name=vq_count
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
# Count reads per vOTU across all mapped libraries with CoverM:
#   sbatch count.sbatch samples.tsv panel_dir outdir
set -euo pipefail
SAMPLES=$1; PANEL=$2; OUT=$3
python3 count.py "$SAMPLES" "$PANEL" "$OUT"
