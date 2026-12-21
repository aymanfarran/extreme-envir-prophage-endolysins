#!/bin/bash
#SBATCH --job-name=pl10_gnmd
#SBATCH --time=4:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=logs/%x_%j.out
# Reproduce the PL10 geNomad failure with stderr kept, not discarded.
set -uo pipefail
OLD=${PL_PROJECT_ROOT:?set PL_PROJECT_ROOT to the Pink Lake project directory}
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export TF_USE_LEGACY_KERAS=1
mkdir -p "$P/results/genomad"
export PATH=$OLD/envs/genomad/bin:$PATH
"$OLD/envs/genomad/bin/genomad" end-to-end --threads "$SLURM_CPUS_PER_TASK" \
  "$P/genomes_pl/PL10.fna" "$P/results/genomad/PL10" \
  ${GENOMAD_DB:?set GENOMAD_DB to the geNomad database directory}
echo "EXIT=$?"
