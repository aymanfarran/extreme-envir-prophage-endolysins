#!/bin/bash
#SBATCH --job-name=eemc_refdb
#SBATCH --partition=batch
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
DB=$P/db/refseq_viral; mkdir -p "$DB"; cd "$DB"
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phage_asm/bin:${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH

BASE=https://ftp.ncbi.nlm.nih.gov/refseq/release/viral
# Discover the numbered release files rather than assuming how many there are
mapfile -t FILES < <(curl -s --max-time 60 "$BASE/" \
  | grep -oE 'viral\.[0-9]+\.(genomic\.fna|protein\.faa)\.gz' | sort -u)
echo "release files found: ${#FILES[@]}"
for f in "${FILES[@]}"; do
  [ -s "$f" ] || curl -sSL --retry 5 --max-time 900 -O "$BASE/$f" || echo "FAILED $f"
done

zcat viral.*.genomic.fna.gz > refseq_viral_genomic.fna 2>/dev/null
zcat viral.*.protein.faa.gz > refseq_viral_protein.faa 2>/dev/null
echo "genomes : $(grep -c '^>' refseq_viral_genomic.fna)"
echo "proteins: $(grep -c '^>' refseq_viral_protein.faa)"

# Nucleotide DB for prophage novelty (BLASTn), protein DB for endolysin novelty
makeblastdb -in refseq_viral_genomic.fna -dbtype nucl -out refseq_viral_nucl >/dev/null 2>&1 \
  && echo "  makeblastdb nucl ok"
makeblastdb -in refseq_viral_protein.faa -dbtype prot -out refseq_viral_prot >/dev/null 2>&1 \
  && echo "  makeblastdb prot ok"
diamond makedb --in refseq_viral_protein.faa -d refseq_viral_prot --threads "$SLURM_CPUS_PER_TASK" \
  >/dev/null 2>&1 && echo "  diamond db ok"
du -sh "$DB"
