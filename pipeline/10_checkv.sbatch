#!/bin/bash
#SBATCH --job-name=eemc_checkv
#SBATCH --partition=batch
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
# checkv+diamond live in phage_asm; prodigal only in prophage. Both on PATH.
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phage_asm/bin:${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH
python3 ${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}/scripts/extract_loci.py
for t in hmmsearch prodigal diamond; do printf "  %-10s %s\n" "$t" "$(command -v $t || echo MISSING)"; done
checkv end_to_end ${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}/results/consensus/prophage_loci.fna ${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}/results/checkv    -d ${CHECKV_DB:?set CHECKV_DB to the checkv-db-v1.5 directory} -t "$SLURM_CPUS_PER_TASK" 2>&1 | tail -6
echo "=== quality tiers:"
awk -F"\t" "NR>1{print \$8}" ${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}/results/checkv/quality_summary.tsv 2>/dev/null | sort | uniq -c | sort -rn
