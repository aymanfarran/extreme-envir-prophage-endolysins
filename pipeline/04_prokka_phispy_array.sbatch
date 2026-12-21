#!/bin/bash
#SBATCH --job-name=eemc_phispy
#SBATCH --partition=batch
#SBATCH --array=0-73%20
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --output=logs/%x_%A_%a.out
set -uo pipefail
OLD=${PL_PROJECT_ROOT:?set PL_PROJECT_ROOT to the Pink Lake project directory}
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
PHISPY=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phispy/bin/PhiSpy.py
export PATH=$OLD/envs/prokka/bin:$PATH
mapfile -t ALL < <(ls "$P"/genomes/*.fna | sort)
PER=10; START=$((SLURM_ARRAY_TASK_ID * PER))
for i in $(seq $START $((START + PER - 1))); do
  f=${ALL[$i]:-}; [ -z "$f" ] && break
  acc=$(basename "$f" .fna)
  gbk="$P/results/prokka/$acc/$acc.gbk"
  [ -s "$gbk" ] || prokka --outdir "$P/results/prokka/$acc" --prefix "$acc" \
      --kingdom Bacteria --cpus "$SLURM_CPUS_PER_TASK" --force "$f" >/dev/null 2>&1
  out="$P/results/phispy/$acc"
  [ -s "$out/prophage_coordinates.tsv" ] && continue
  mkdir -p "$out"
  python "$PHISPY" "$gbk" -o "$out" --threads "$SLURM_CPUS_PER_TASK" \
      --output_choice 511 --include_all_repeats >/dev/null 2>&1 || echo "FAILED $acc"
done
