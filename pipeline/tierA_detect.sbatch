#!/bin/bash
#SBATCH --job-name=eemc_tierA
#SBATCH --partition=batch
#SBATCH --array=0-24%12
#SBATCH --time=20:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=logs/%x_%A_%a.out
# Tier A: the remaining three callers on the 1210 high-quality genomes.
# geNomad already ran on the 734 REFs, so it is skipped where output exists.
set -uo pipefail
OLD=${PL_PROJECT_ROOT:?set PL_PROJECT_ROOT to the Pink Lake project directory}
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export TF_USE_LEGACY_KERAS=1
mapfile -t ALL < "$P/inputs/tier_a_highquality.txt"
PER=49
START=$(( SLURM_ARRAY_TASK_ID * PER ))

for i in $(seq $START $(( START + PER - 1 ))); do
  f=${ALL[$i]:-}; [ -z "$f" ] && break
  acc=$(basename "$f" .fna)

  # 1. geNomad
  if [ ! -s "$P/results/genomad/$acc/${acc}_summary/${acc}_virus_summary.tsv" ]; then
    ( export PATH=$OLD/envs/genomad/bin:$PATH
      $OLD/envs/genomad/bin/genomad end-to-end --threads "$SLURM_CPUS_PER_TASK" \
        "$f" "$P/results/genomad/$acc" \
        ${GENOMAD_DB:?set GENOMAD_DB to the geNomad database directory} ) >/dev/null 2>&1 \
      || echo "GENOMAD_FAIL $acc"
  fi

  # 2. VirSorter2
  if [ ! -s "$P/results/virsorter2/$acc/final-viral-score.tsv" ]; then
    ( export PATH=$OLD/envs/virsorter2/bin:${CONDA_BASE:?set CONDA_BASE to your conda installation}/bin:$PATH
      virsorter run -w "$P/results/virsorter2/$acc" -i "$f" -j "$SLURM_CPUS_PER_TASK" \
        --db-dir "$OLD/db/virsorter2_db_20260804" --include-groups dsDNAphage,ssDNA \
        --min-length 1500 --min-score 0.5 --provirus-off all ) >/dev/null 2>&1 \
      || echo "VS2_FAIL $acc"
  fi

  # 3. Prokka -> PhiSpy
  gbk="$P/results/prokka/$acc/$acc.gbk"
  if [ ! -s "$gbk" ]; then
    ( export PATH=$OLD/envs/prokka/bin:$PATH
      prokka --outdir "$P/results/prokka/$acc" --prefix "$acc" --kingdom Bacteria \
        --cpus "$SLURM_CPUS_PER_TASK" --force "$f" ) >/dev/null 2>&1 || echo "PROKKA_FAIL $acc"
  fi
  if [ -s "$gbk" ] && [ ! -s "$P/results/phispy/$acc/prophage_coordinates.tsv" ]; then
    mkdir -p "$P/results/phispy/$acc"
    ${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phispy/bin/python \
      ${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phispy/bin/PhiSpy.py "$gbk" \
      -o "$P/results/phispy/$acc" --threads "$SLURM_CPUS_PER_TASK" \
      --output_choice 511 --include_all_repeats >/dev/null 2>&1 || echo "PHISPY_FAIL $acc"
  fi
done
echo "task $SLURM_ARRAY_TASK_ID done"
