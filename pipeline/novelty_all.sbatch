#!/bin/bash
#SBATCH --job-name=novelty_all
#SBATCH --partition=batch
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
# Protein-level novelty only. Kept apart from annot_all so that re-running it
# cannot wipe the MMseqs clustering that shares that output directory, and with
# diamond's own environment on PATH - it lives in phage_asm, not prophage.
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phage_asm/bin:${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH
E=$P/results/endolysin_all; mkdir -p "$E"; cd "$E"
Q=$P/results/candidates_all.faa
command -v diamond >/dev/null || { echo "FATAL diamond not on PATH"; exit 1; }
echo "candidates: $(grep -c '^>' $Q)"
for ref in refseq_viral inphared; do
  db=$P/db/${ref}/${ref}_prot.dmnd
  [ -s "$db" ] || { echo "FATAL missing $db"; exit 1; }
  diamond blastp -q "$Q" -d "$db" -o "dmnd_${ref}.tsv" --very-sensitive \
      -f 6 qseqid sseqid pident length evalue bitscore qcovhsp scovhsp \
      --max-target-seqs 5 -p "$SLURM_CPUS_PER_TASK" --quiet || { echo "FATAL diamond $ref"; exit 1; }
  echo "$ref hits: $(wc -l < dmnd_${ref}.tsv)  queries with a hit: $(cut -f1 dmnd_${ref}.tsv | sort -u | wc -l)"
done
