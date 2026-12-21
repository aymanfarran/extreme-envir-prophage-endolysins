#!/bin/bash
#SBATCH --job-name=annot_all
#SBATCH --partition=batch
#SBATCH --time=16:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
MMSEQS=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/pharokka/bin/mmseqs
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phage_asm/bin:$PATH
E=$P/results/endolysin_all; rm -rf "$E"; mkdir -p "$E/tmp"; cd "$E"
Q=$P/results/candidates_all.faa
echo "candidates: $(grep -c '^>' $Q)"

# Protein clustering at the two thresholds used for the source paper's gene
# catalogue, so our family counts are comparable with theirs.
for id in 95 70; do
  $MMSEQS easy-linclust "$Q" "clust${id}" tmp --min-seq-id 0.${id} -c 0.8 \
      --threads "$SLURM_CPUS_PER_TASK" >/dev/null 2>&1
  echo "clusters at ${id}%: $(wc -l < clust${id}_cluster.tsv | awk '{print $1}') pairs, \
$(grep -c '^>' clust${id}_rep_seq.fasta) representatives"
done

# Novelty at the protein level, against the same two viral reference sets used
# for the nucleotide comparison.
for ref in refseq_viral inphared; do
  db=$P/db/${ref}/${ref}_prot.dmnd
  [ "$ref" = "inphared" ] && db=$P/db/inphared/inphared_prot.dmnd
  if [ -s "$db" ]; then
    diamond blastp -q "$Q" -d "$db" -o "dmnd_${ref}.tsv" --very-sensitive \
        -f 6 qseqid sseqid pident length evalue bitscore qcovhsp scovhsp \
        --max-target-seqs 5 -p "$SLURM_CPUS_PER_TASK" --quiet
    echo "$ref hits: $(wc -l < dmnd_${ref}.tsv)  queries with a hit: $(cut -f1 dmnd_${ref}.tsv | sort -u | wc -l)"
  else
    echo "SKIP $ref (no $db)"
  fi
done
