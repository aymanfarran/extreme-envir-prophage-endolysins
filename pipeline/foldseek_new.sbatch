#!/bin/bash
#SBATCH --job-name=eemc_fsnew
#SBATCH --partition=batch
#SBATCH --time=10:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
S=$P/db/foldseek; mkdir -p "$S/tmp"; cd "$S"

# The conda build (2.8bd520, 2023) points at database URLs that have moved and
# predates ProstT5. The official static binary is self-contained - no solver.
if [ ! -x "$P/bin/foldseek/bin/foldseek" ]; then
  mkdir -p "$P/bin"; cd "$P/bin"
  curl -sSL --retry 5 --max-time 900 -o foldseek-linux-avx2.tar.gz \
    https://mmseqs.com/foldseek/foldseek-linux-avx2.tar.gz || { echo "DOWNLOAD_FAILED"; exit 1; }
  tar xzf foldseek-linux-avx2.tar.gz && rm -f foldseek-linux-avx2.tar.gz
  cd "$S"
fi
F=$P/bin/foldseek/bin/foldseek
echo "=== version:"; "$F" version 2>&1 | head -1
echo "=== databases offered by this build:"; "$F" databases 2>&1 | grep -E "^- " | head -10

for db in PDB ProstT5; do
  out=$(echo "$db" | tr 'A-Z' 'a-z')
  [ -s "${out}.dbtype" ] || [ -d "$out" ] && { echo "have $db"; continue; }
  echo "=== fetching $db"
  "$F" databases "$db" "$out" tmp --threads "$SLURM_CPUS_PER_TASK" 2>&1 | tail -4 \
    || echo "FAILED $db"
done
echo "=== result:"; du -sh "$S" 2>/dev/null; ls "$S" | head -12
