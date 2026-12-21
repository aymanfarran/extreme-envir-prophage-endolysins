#!/bin/bash
#SBATCH --job-name=eemc_vs2p
#SBATCH --partition=batch
#SBATCH --array=0-24%12
#SBATCH --time=20:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=logs/%x_%A_%a.out
# Re-run VirSorter2 WITH provirus detection. The earlier --provirus-off run only
# emits contig-level "||full" calls with no coordinates, so it cannot contribute
# to a reciprocal-overlap consensus. Full-contig predictions are kept in the raw
# table but excluded from the consensus, matching the published method.
set -uo pipefail
OLD=${PL_PROJECT_ROOT:?set PL_PROJECT_ROOT to the Pink Lake project directory}
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export PATH=$OLD/envs/virsorter2/bin:${CONDA_BASE:?set CONDA_BASE to your conda installation}/bin:$PATH
mapfile -t ALL < "$P/inputs/tier_a_highquality.txt"
PER=49
START=$(( SLURM_ARRAY_TASK_ID * PER ))
for i in $(seq $START $(( START + PER - 1 ))); do
  f=${ALL[$i]:-}; [ -z "$f" ] && break
  acc=$(basename "$f" .fna)
  out="$P/results/virsorter2_provirus/$acc"
  [ -s "$out/final-viral-boundary.tsv" ] && continue
  mkdir -p "$out"
  virsorter run -w "$out" -i "$f" -j "$SLURM_CPUS_PER_TASK" \
    --db-dir "$OLD/db/virsorter2_db_20260804" --include-groups dsDNAphage,ssDNA \
    --min-length 1500 --min-score 0.5 >/dev/null 2>&1 || echo "VS2_FAIL $acc"
done
echo "task $SLURM_ARRAY_TASK_ID done"
