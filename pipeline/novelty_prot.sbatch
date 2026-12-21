#!/bin/bash
#SBATCH --job-name=novelty_prot
#SBATCH --partition=batch
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
# diamond lives in phage_asm, not prophage - the earlier run assumed otherwise
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phage_asm/bin:${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH
E=$P/results/endolysin_all; cd "$E"
Q=$P/results/candidates_all.faa
command -v diamond || { echo "diamond still not on PATH"; exit 1; }

for ref in refseq_viral inphared; do
  db=$P/db/${ref}/${ref}_prot.dmnd
  [ -s "$db" ] || { echo "SKIP $ref (missing $db)"; continue; }
  diamond blastp -q "$Q" -d "$db" -o "dmnd_${ref}.tsv" --very-sensitive \
      -f 6 qseqid sseqid pident length evalue bitscore qcovhsp scovhsp \
      --max-target-seqs 5 -p "$SLURM_CPUS_PER_TASK" --quiet
  echo "$ref: $(wc -l < dmnd_${ref}.tsv) hits, $(cut -f1 dmnd_${ref}.tsv | sort -u | wc -l) of $(grep -c '^>' $Q) queries matched"
done
