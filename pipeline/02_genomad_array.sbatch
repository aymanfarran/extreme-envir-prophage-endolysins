#!/bin/bash
#SBATCH --job-name=eemc_genomad
#SBATCH --partition=batch
#SBATCH --array=0-73%20
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
# 734 genomes / 74 array tasks = 10 genomes per task
set -uo pipefail
OLD=${PL_PROJECT_ROOT:?set PL_PROJECT_ROOT to the Pink Lake project directory}
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
GENOMAD=$OLD/envs/genomad/bin/genomad
DB=${GENOMAD_DB:?set GENOMAD_DB to the geNomad database directory}
export PATH=$OLD/envs/genomad/bin:$PATH
export TF_USE_LEGACY_KERAS=1

mapfile -t ALL < <(ls "$P"/genomes/*.fna | sort)
PER=10; START=$((SLURM_ARRAY_TASK_ID * PER))
for i in $(seq $START $((START + PER - 1))); do
  f=${ALL[$i]:-}; [ -z "$f" ] && break
  acc=$(basename "$f" .fna)
  out="$P/results/genomad/$acc"
  [ -s "$out/${acc}_summary/${acc}_virus_summary.tsv" ] && { echo "skip $acc"; continue; }
  mkdir -p "$out"
  echo "=== $acc"
  "$GENOMAD" end-to-end --threads "$SLURM_CPUS_PER_TASK" "$f" "$out" "$DB" \
    || echo "FAILED $acc"
done
