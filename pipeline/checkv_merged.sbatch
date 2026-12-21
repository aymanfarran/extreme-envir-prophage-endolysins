#!/bin/bash
#SBATCH --job-name=checkv_all
#SBATCH --partition=batch
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phage_asm/bin:${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH
# Quality metrics recomputed on the trimmed sequences, so completeness and
# contamination describe what actually goes into the catalogue. Written to a
# separate directory: the untrimmed results stay intact until this is checked.
# CheckV caches gene calls in <out>/tmp and skips sequences it thinks it has
# already seen, so the directory must not survive from a previous run.
rm -rf $P/results/checkv_all
checkv end_to_end $P/results/consensus/prophage_loci_trimmed_all.fna $P/results/checkv_all \
   -d ${CHECKV_DB:?set CHECKV_DB to the checkv-db-v1.5 directory} -t "$SLURM_CPUS_PER_TASK" 2>&1 | tail -6
echo "=== input: $(grep -c '^>' $P/results/consensus/prophage_loci_trimmed_all.fna)"
echo "=== quality tiers:"
awk -F'\t' 'NR>1{print $8}' $P/results/checkv_all/quality_summary.tsv 2>/dev/null | sort | uniq -c | sort -rn
echo "=== residual contamination (should be ~0):"
awk -F'\t' 'NR>1{s+=$12; n++} END{printf "  mean %.3f%%  over %d loci\n", s/n, n}' \
    $P/results/checkv_all/quality_summary.tsv 2>/dev/null
