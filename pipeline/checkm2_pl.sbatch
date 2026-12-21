#!/bin/bash
#SBATCH --job-name=checkm2_pl
#SBATCH --partition=batch
#SBATCH --cpus-per-task=16
#SBATCH --mem=72G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out
set -o pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
set +u
source /etc/profile
module load checkm2/1.1.0
set -u
echo "checkm2: $(command -v checkm2)"
checkm2 --version
echo "db: ${CHECKM2DB:-unset}"
IN=$P/genomes_pl
OUT=$P/results/checkm2_pl
rm -rf "$OUT"; mkdir -p "$OUT"
checkm2 predict --threads "$SLURM_CPUS_PER_TASK" \
  --input "$IN" -x fna --output-directory "$OUT" \
  --database_path "$CHECKM2DB" --force 2>&1 | tail -15
echo "---- quality_report ----"
cat "$OUT/quality_report.tsv"
