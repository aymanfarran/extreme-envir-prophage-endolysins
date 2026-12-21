#!/bin/bash
#SBATCH --job-name=eemc_endo
#SBATCH --partition=batch
#SBATCH --array=0-82%25
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=logs/%x_%A_%a.out
# Tier B: predict proteins for every hypersaline genome and scan them against
# Pfam-A. Domain evidence needs no prophage boundary, so this runs on all 8250.
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH
PFAM=$P/db/pfam/Pfam-A.hmm
mkdir -p "$P/results/proteins" "$P/results/pfam"

mapfile -t ALL < "$P/inputs/tier_b_all.txt"
PER=100
START=$(( SLURM_ARRAY_TASK_ID * PER ))
for i in $(seq $START $(( START + PER - 1 ))); do
  f=${ALL[$i]:-}; [ -z "$f" ] && break
  acc=$(basename "$f" .fna)
  faa="$P/results/proteins/$acc.faa"
  tbl="$P/results/pfam/$acc.domtbl"
  [ -s "$faa" ] || prodigal -i "$f" -a "$faa" -p meta -q -o /dev/null 2>/dev/null
  [ -s "$faa" ] || { echo "NOPROT $acc"; continue; }
  [ -s "$tbl" ] && continue
  hmmsearch --cut_ga --cpu "$SLURM_CPUS_PER_TASK" --domtblout "$tbl" \
            "$PFAM" "$faa" >/dev/null 2>&1 || echo "HMMFAIL $acc"
done
echo "task $SLURM_ARRAY_TASK_ID done"
