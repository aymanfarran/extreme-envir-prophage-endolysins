#!/bin/bash
#SBATCH --job-name=eemc_refnucl
#SBATCH --partition=batch
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
D=$P/db/refseq_viral; cd "$D"
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phage_asm/bin:${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH
BASE=https://ftp.ncbi.nlm.nih.gov/refseq/release/viral

# NCBI ships viral genomic sequence as GenBank flatfile (.gbff.gz), not FASTA -
# there is no viral.N.genomic.fna.gz, which is why the first attempt got 0 genomes.
mapfile -t GB < <(curl -s --max-time 60 "$BASE/" | grep -oE 'viral\.[0-9]+\.genomic\.gbff\.gz' | sort -u)
echo "gbff files: ${#GB[@]}"
for f in "${GB[@]}"; do [ -s "$f" ] || curl -sSL --retry 5 --max-time 1800 -O "$BASE/$f" || echo "FAILED $f"; done

python3 - <<'PY'
import glob, gzip
from Bio import SeqIO
n = 0
with open("$P/db/refseq_viral/refseq_viral_genomic.fna", "w") as out:
    for g in sorted(glob.glob("$P/db/refseq_viral/viral.*.genomic.gbff.gz")):
        with gzip.open(g, "rt") as fh:
            for rec in SeqIO.parse(fh, "genbank"):
                out.write(f">{rec.id} {rec.description}\n{rec.seq}\n")
                n += 1
print(f"genomes written: {n:,}")
PY

makeblastdb -in refseq_viral_genomic.fna -dbtype nucl -out refseq_viral_nucl >/dev/null 2>&1 \
  && echo "  makeblastdb nucl ok"
echo "genomes: $(grep -c '^>' refseq_viral_genomic.fna)"
du -sh "$D"
