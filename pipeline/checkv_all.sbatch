#!/bin/bash
#SBATCH --job-name=eemc_checkv
#SBATCH --partition=batch
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phage_asm/bin:${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH
python3 $P/scripts/extract_loci.py
# CheckV caches gene calls under <out>/tmp and silently skips new sequences if
# that directory survives from a previous, smaller run - which is exactly what
# made 7,484 loci come back "Not-determined". Always start from clean.
rm -rf $P/results/checkv
checkv end_to_end $P/results/consensus/prophage_loci.fna $P/results/checkv \
   -d ${CHECKV_DB:?set CHECKV_DB to the checkv-db-v1.5 directory} -t "$SLURM_CPUS_PER_TASK" 2>&1 | tail -6
echo "=== input loci: $(grep -c '^>' $P/results/consensus/prophage_loci.fna)"
echo "=== proteins called: $(grep -c '^>' $P/results/checkv/tmp/proteins.faa 2>/dev/null)"
echo "=== quality tiers:"
awk -F'\t' 'NR>1{print $8}' $P/results/checkv/quality_summary.tsv 2>/dev/null | sort | uniq -c | sort -rn
