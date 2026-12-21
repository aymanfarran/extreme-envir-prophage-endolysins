#!/bin/bash
#SBATCH --job-name=finalise
#SBATCH --partition=batch
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --output=logs/%x_%j.out
# Scoring and the derived tables, once every annotation the score reads is in place.
set -euo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
cd $P
for f in results/endolysin_all/clust95_cluster.tsv results/endolysin_all/dmnd_refseq_viral.tsv \
         results/catalytic_all/catalytic_integrity.tsv results/structure_all/hits.tsv; do
  [ -s "$f" ] || { echo "MISSING INPUT: $f"; exit 1; }
done
echo "== rank_all";     python3 scripts/rank_all.py     2>&1 | tail -12
echo "== dedup_leads";  python3 scripts/dedup_leads.py  2>&1 | tail -8
echo "== protein_sets"; python3 scripts/protein_sets.py 2>&1 | tail -8
echo "== venn_by_class"; python3 scripts/venn_by_class.py 2>&1 | tail -10
