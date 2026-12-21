#!/bin/bash
#SBATCH --job-name=eemc_hqdl
#SBATCH --partition=batch
#SBATCH --array=0-5
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=12
#SBATCH --mem=16G
#SBATCH --output=logs/%x_%A_%a.out
# One task per remaining habitat (hypersaline already on disk).
# 10 concurrent transfers: 24 tripped CNGBdb throttling on the first attempt.
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
HABS=(cryosphere deep-sea hyperacid hyperarid subsurface terrestrial_geothermal)
H=${HABS[$SLURM_ARRAY_TASK_ID]}
OUT=$P/genomes_hq/$H; mkdir -p "$OUT"; export OUT

fetch() {
  u="$1"; base=$(basename "$u" .fasta.gz)
  [ -s "$OUT/$base.fna" ] && return 0
  for t in 1 2 3 4 5; do
    curl -sS --retry 3 --retry-delay 2 --max-time 120 "$u" 2>/dev/null | gunzip -c > "$OUT/$base.fna" 2>/dev/null
    [ -s "$OUT/$base.fna" ] && return 0
    rm -f "$OUT/$base.fna"; sleep $((t*3))
  done
}
export -f fetch
xargs -a "$P/inputs/hq_lists/${H}_mag_urls.txt" -P 10 -I{} bash -c "fetch {}"
echo "[$H] MAGs: $(ls $OUT/*.fna 2>/dev/null | wc -l) / $(grep -c . $P/inputs/hq_lists/${H}_mag_urls.txt)"

# REFs from NCBI, in batches of 50 with retry
cd "$P"; mkdir -p zips_$H
split -l 50 "$P/inputs/hq_lists/${H}_ref_accessions.txt" zips_$H/b_
for b in zips_$H/b_*; do
  z="$b.zip"; [ -s "$z" ] && continue
  for t in 1 2 3 4 5; do
    ./datasets download genome accession --inputfile "$b" --include genome \
      --filename "$z" --no-progressbar >/dev/null 2>&1 && break
    sleep $((t*10)); rm -f "$z"
  done
  [ -s "$z" ] && { unzip -qo "$z" -d zips_$H/tmp 2>/dev/null
    find zips_$H/tmp -name "*_genomic.fna" | while read f; do
      a=$(basename "$(dirname "$f")"); [ -s "$OUT/$a.fna" ] || cp "$f" "$OUT/$a.fna"; done
    rm -rf zips_$H/tmp; }
done
echo "[$H] TOTAL: $(ls $OUT/*.fna 2>/dev/null | wc -l) genomes"
