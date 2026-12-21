#!/bin/bash
#SBATCH --job-name=ssn
#SBATCH --partition=batch
#SBATCH --time=4:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
MMSEQS=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/pharokka/bin/mmseqs
S=$P/results/ssn; rm -rf "$S"; mkdir -p "$S/tmp"; cd "$S"
Q=$P/results/candidates_all.faa

# All-against-all for a sequence-similarity network. Unlike a tree this needs no
# multiple alignment, so unrelated catalytic folds can share one panel.
$MMSEQS easy-search "$Q" "$Q" hits.tsv tmp -s 7.5 --max-seqs 4000 -e 1e-3 \
    --threads "$SLURM_CPUS_PER_TASK" \
    --format-output "query,target,fident,alnlen,evalue,bits,qcov,tcov" >/dev/null 2>&1
echo "hits: $(wc -l < hits.tsv)"
awk -F'\t' '$1!=$2 && $3>=0.30 && $7>=0.60 && $8>=0.60' hits.tsv > edges.tsv
echo "edges (>=30% id, >=60% cov both ways): $(wc -l < edges.tsv)"
cut -f1,2 edges.tsv | tr '\t' '\n' | sort -u | wc -l | xargs echo "nodes with an edge:"
