#!/bin/bash
# Fold the Pink Lake results into the catalogue: metadata, trimmed sequences and
# the trimmed locus map. Guarded so a second run is a no-op rather than a
# duplicate.
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
cd "$P"

if grep -q $'\tPL\t' inputs/genome_meta_all.tsv; then
  echo "metadata: Pink Lake rows already present, skipping"
else
  cat $P/inputs/pl_meta.tsv >> inputs/genome_meta_all.tsv
  echo "metadata: appended 13 rows -> $(( $(wc -l < inputs/genome_meta_all.tsv) - 1 )) genomes"
fi

ALL=results/consensus/prophage_loci_trimmed_all.fna
MAP=results/consensus/trimmed_locus_map_all.tsv
cat results/consensus/prophage_loci_trimmed.fna \
    results/consensus_pl/prophage_loci_trimmed.fna > "$ALL"
head -1 results/consensus/trimmed_locus_map.tsv > "$MAP"
tail -n +2 results/consensus/trimmed_locus_map.tsv    >> "$MAP"
tail -n +2 results/consensus_pl/trimmed_locus_map.tsv >> "$MAP"

echo "trimmed catalogue : $(grep -c '^>' "$ALL") sequences"
echo "locus map rows    : $(( $(wc -l < "$MAP") - 1 ))"
echo "  of which Pink Lake: $(awk -F'\t' 'NR>1 && $3 ~ /^PL/' "$MAP" | wc -l)"
echo "duplicate ids     : $(grep '^>' "$ALL" | sort | uniq -d | wc -l)"
