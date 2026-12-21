#!/bin/bash
#SBATCH --job-name=eemc_mags2
#SBATCH --partition=batch
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
OUT=$P/genomes_mag; mkdir -p "$OUT"
export OUT
fetch() {
  u="$1"; base=$(basename "$u" .fasta.gz)
  [ -s "$OUT/$base.fna" ] && return 0
  curl -sS --retry 4 --retry-delay 2 --max-time 90 "$u" 2>/dev/null | gunzip -c > "$OUT/$base.fna" 2>/dev/null
  [ -s "$OUT/$base.fna" ] || rm -f "$OUT/$base.fna"
}
export -f fetch
# 24 concurrent transfers: the bottleneck is per-request latency, not bandwidth
xargs -a $P/inputs/hypersaline_mag_urls_all.txt -P 24 -I{} bash -c "fetch {}"
echo "MAGs: $(ls $OUT/*.fna 2>/dev/null | wc -l) / $(wc -l < $P/inputs/hypersaline_mag_urls_all.txt)"
