#!/bin/bash
#SBATCH --job-name=eemc_refnucl2
#SBATCH --partition=batch
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
D=$P/db/refseq_viral; cd "$D"
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phage_asm/bin:$PATH

python3 - <<'PY'
import glob, gzip
from Bio import SeqIO
from Bio.Seq import UndefinedSequenceError
D = "$P/db/refseq_viral"
kept = skipped = 0
with open(f"{D}/refseq_viral_genomic.fna", "w") as out:
    for g in sorted(glob.glob(f"{D}/viral.*.genomic.gbff.gz")):
        with gzip.open(g, "rt") as fh:
            for rec in SeqIO.parse(fh, "genbank"):
                # Some RefSeq records are CONTIG-only stubs with no sequence;
                # touching .seq raises, so skip them instead of aborting the file.
                try:
                    s = str(rec.seq)
                except UndefinedSequenceError:
                    skipped += 1
                    continue
                if not s:
                    skipped += 1
                    continue
                out.write(f">{rec.id} {rec.description}\n{s}\n")
                kept += 1
print(f"genomes written: {kept:,}   skipped (no sequence): {skipped:,}")
PY

makeblastdb -in refseq_viral_genomic.fna -dbtype nucl -out refseq_viral_nucl >/dev/null 2>&1 \
  && echo "  makeblastdb ok"
echo "final genomes: $(grep -c '^>' refseq_viral_genomic.fna)"
