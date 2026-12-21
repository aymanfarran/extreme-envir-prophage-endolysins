#!/bin/bash
#SBATCH --job-name=eemc_vs2
#SBATCH --partition=batch
#SBATCH --array=0-73%20
#SBATCH --time=16:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=logs/%x_%A_%a.out
set -uo pipefail
OLD=${PL_PROJECT_ROOT:?set PL_PROJECT_ROOT to the Pink Lake project directory}
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
DB=$OLD/db/virsorter2_db_20260804
export PATH=$OLD/envs/virsorter2/bin:${CONDA_BASE:?set CONDA_BASE to your conda installation}/bin:$PATH
mapfile -t ALL < <(ls "$P"/genomes/*.fna | sort)
PER=10; START=$((SLURM_ARRAY_TASK_ID * PER))
for i in $(seq $START $((START + PER - 1))); do
  f=${ALL[$i]:-}; [ -z "$f" ] && break
  acc=$(basename "$f" .fna); out="$P/results/virsorter2/$acc"
  [ -s "$out/final-viral-score.tsv" ] && { echo "skip $acc"; continue; }
  mkdir -p "$out"; echo "=== $acc"
  virsorter run -w "$out" -i "$f" -j "$SLURM_CPUS_PER_TASK" --db-dir "$DB" \
    --include-groups dsDNAphage,ssDNA --min-length 1500 --min-score 0.5 \
    --provirus-off all >/dev/null 2>&1 || echo "FAILED $acc"
done
