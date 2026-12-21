#!/bin/bash
#SBATCH --job-name=foldseek_all
#SBATCH --partition=batch
#SBATCH --time=20:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
F=$P/bin/foldseek/bin/foldseek
S=$P/results/structure_all; rm -rf "$S"; mkdir -p "$S/tmp"; cd "$S"
Q=$P/results/candidates_all.faa
echo "candidates: $(grep -c '^>' $Q)"
# Same settings as the Pink Lake candidates: ProstT5 predicts the 3Di alphabet
# from sequence, --alignment-type 2 is 3Di+AA Gotoh-SW.
"$F" easy-search "$Q" "$P/db/foldseek/pdb" hits.tsv tmp \
    --prostt5-model "$P/db/foldseek/prostt5" \
    --alignment-type 2 --max-seqs 100 -e 10 --threads "$SLURM_CPUS_PER_TASK" \
    --format-output "query,target,fident,alnlen,evalue,bits,qcov,tcov" 2>&1 | tail -5
echo "hits: $(wc -l < hits.tsv)  queries with a hit: $(cut -f1 hits.tsv | sort -u | wc -l)"
