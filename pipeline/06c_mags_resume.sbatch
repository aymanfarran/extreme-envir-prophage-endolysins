#!/bin/bash
#SBATCH --job-name=eemc_mags3
#SBATCH --partition=batch
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=12
#SBATCH --mem=16G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
OUT=${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}/genomes_mag; export OUT
fetch() {
  u="$1"; base=$(basename "$u" .fasta.gz)
  [ -s "$OUT/$base.fna" ] && return 0
  for t in 1 2 3 4 5 6; do
    curl -sS --retry 3 --retry-delay 2 --max-time 120 "$u" 2>/dev/null | gunzip -c > "$OUT/$base.fna" 2>/dev/null
    [ -s "$OUT/$base.fna" ] && return 0
    rm -f "$OUT/$base.fna"; sleep $((t*3))
  done
}
export -f fetch
# 10 concurrent (24 tripped server-side throttling: 2803 of 7516 failed)
xargs -a ${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}/inputs/hypersaline_mag_urls_all.txt -P 10 -I{} bash -c "fetch {}"
echo "MAGs: $(ls $OUT/*.fna 2>/dev/null | wc -l) / $(wc -l < ${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}/inputs/hypersaline_mag_urls_all.txt)"
