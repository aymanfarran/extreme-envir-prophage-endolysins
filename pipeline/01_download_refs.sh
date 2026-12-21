#!/bin/bash
#SBATCH --job-name=eemc_dl
#SBATCH --partition=batch
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
cd "$P"
mkdir -p genomes zips
split -l 50 inputs/hypersaline_refs_accessions.txt zips/batch_
n=0; fail=0
for b in zips/batch_*; do
  n=$((n+1)); out="zips/$(basename "$b").zip"
  [ -s "$out" ] && continue
  for try in 1 2 3 4 5; do
    ./datasets download genome accession --inputfile "$b" --include genome \
        --filename "$out" --no-progressbar >/dev/null 2>&1 && break
    echo "  batch $(basename "$b") attempt $try failed; backing off ${try}0s"
    sleep $((try*10)); rm -f "$out"
  done
  [ -s "$out" ] || { echo "GIVE UP $(basename "$b")"; fail=$((fail+1)); }
done
echo "batches=$n failed=$fail"
# unpack every genome FASTA into one flat directory, named by accession
for z in zips/*.zip; do unzip -qo "$z" -d zips/tmp 2>/dev/null || continue
  find zips/tmp -name "*_genomic.fna" | while read f; do
    acc=$(basename "$(dirname "$f")")
    [ -s "genomes/${acc}.fna" ] || cp "$f" "genomes/${acc}.fna"
  done
  rm -rf zips/tmp
done
echo "genomes downloaded: $(ls genomes/*.fna 2>/dev/null | wc -l) / $(wc -l < inputs/hypersaline_refs_accessions.txt)"
