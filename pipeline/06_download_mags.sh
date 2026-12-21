#!/bin/bash
#SBATCH --job-name=eemc_mags
#SBATCH --partition=batch
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
TIER=${1:-all}
LIST=$P/inputs/hypersaline_mag_urls_${TIER}.txt
OUT=$P/genomes_mag; mkdir -p "$OUT"
n=0; got=0
while read -r u; do
  n=$((n+1)); f=$(basename "$u" .gz); base=${f%.fasta}
  [ -s "$OUT/$base.fna" ] && { got=$((got+1)); continue; }
  curl -sS --retry 5 --retry-delay 3 --max-time 120 "$u" 2>/dev/null | gunzip -c > "$OUT/$base.fna" 2>/dev/null
  if [ -s "$OUT/$base.fna" ]; then got=$((got+1)); else rm -f "$OUT/$base.fna"; fi
  [ $((n % 250)) -eq 0 ] && echo "  $n attempted, $got ok"
done < "$LIST"
echo "MAGs downloaded: $got / $n"
