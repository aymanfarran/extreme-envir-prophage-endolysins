#!/bin/bash
#SBATCH --job-name=checkv_pl
#SBATCH --partition=batch
#SBATCH --time=4:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phage_asm/bin:${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH
rm -rf $P/results/checkv_pl
checkv end_to_end $P/results/consensus_pl/prophage_loci.fna $P/results/checkv_pl \
   -d ${CHECKV_DB:?set CHECKV_DB to the checkv-db-v1.5 directory} -t "$SLURM_CPUS_PER_TASK" 2>&1 | tail -4
echo "=== input: $(grep -c '^>' $P/results/consensus_pl/prophage_loci.fna)"
echo "=== tiers:"; awk -F'\t' 'NR>1{print $8}' $P/results/checkv_pl/quality_summary.tsv | sort | uniq -c | sort -rn
echo "=== host present:"; awk -F'\t' 'NR>1 && $6=="Yes"' $P/results/checkv_pl/contamination.tsv | wc -l
