#!/bin/bash
#SBATCH --job-name=census_rerun
#SBATCH --partition=batch
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
# Re-run the Tier-B domain census now that every genome in the metadata has a
# Pfam scan. The previous run predated both the Pink Lake merge and the thirty-six
# genomes filled in by fill36.sbatch, so it covered 16,034 of 16,083 genomes.
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
echo "domtbl files present: $(ls $P/results/pfam/*.domtbl | wc -l)"
echo "genomes in metadata : $(( $(wc -l < $P/inputs/genome_meta_all.tsv) - 1 ))"
python3 $P/scripts/census_all.py
