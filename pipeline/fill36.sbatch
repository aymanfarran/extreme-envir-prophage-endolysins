#!/bin/bash
#SBATCH --job-name=fill36
#SBATCH --partition=batch
#SBATCH --array=0-35%18
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --output=logs/%x_%A_%a.out
# Thirty-six high-quality genomes carry prophage predictions but were never
# protein-called or Pfam-scanned, so they are absent from the domain census.
# Same tools and settings as tierA_all7.sbatch, so the output is comparable.
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH

mapfile -t ROWS < "$P/inputs/missing36_fasta.tsv"
row=${ROWS[$SLURM_ARRAY_TASK_ID]:-}
[ -z "$row" ] && { echo "no row for task $SLURM_ARRAY_TASK_ID"; exit 0; }
acc=$(echo "$row" | cut -f1)
f=$P/$(echo "$row" | cut -f2)
[ -s "$f" ] || { echo "MISSING_FASTA $acc $f"; exit 1; }

faa="$P/results/proteins/$acc.faa"; tbl="$P/results/pfam/$acc.domtbl"
mkdir -p "$P/results/proteins" "$P/results/pfam"

[ -s "$faa" ] || prodigal -i "$f" -a "$faa" -p meta -q -o /dev/null 2>/dev/null
[ -s "$faa" ] || { echo "PRODIGAL_FAIL $acc"; exit 1; }

[ -s "$tbl" ] || hmmsearch --cut_ga --cpu "$SLURM_CPUS_PER_TASK" \
    --domtblout "$tbl" "$P/db/pfam/Pfam-A.hmm" "$faa" >/dev/null 2>&1
[ -s "$tbl" ] || { echo "HMMSEARCH_FAIL $acc"; exit 1; }

echo "OK $acc proteins=$(grep -c '^>' "$faa") domtbl_lines=$(grep -vc '^#' "$tbl")"
