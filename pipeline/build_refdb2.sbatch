#!/bin/bash
#SBATCH --job-name=eemc_refdb2
#SBATCH --partition=batch
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phage_asm/bin:${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH

# --- INPHARED (phage-specific catalogue). The "excluding_refseq" set is used so
# novelty against INPHARED is genuinely independent of novelty against RefSeq.
I=$P/db/inphared; mkdir -p "$I"; cd "$I"
B=https://s3.climb.ac.uk/millardlab-inphared/2026
for f in 7Apr2026_genomes.fa.gz 7Apr2026_genomes_excluding_refseq.fa.gz \
         7Apr2026_vConTACT2_proteins.faa.gz 7Apr2026_millardlab_website_table.txt.gz; do
  [ -s "$f" ] || curl -sSL --retry 5 --max-time 1200 -O "$B/$f" || echo "FAILED $f"
done
gunzip -kf 7Apr2026_genomes_excluding_refseq.fa.gz 2>/dev/null
gunzip -kf 7Apr2026_vConTACT2_proteins.faa.gz 2>/dev/null
echo "INPHARED genomes (excl refseq): $(grep -c '^>' 7Apr2026_genomes_excluding_refseq.fa 2>/dev/null)"
echo "INPHARED proteins            : $(grep -c '^>' 7Apr2026_vConTACT2_proteins.faa 2>/dev/null)"
makeblastdb -in 7Apr2026_genomes_excluding_refseq.fa -dbtype nucl -out inphared_nucl >/dev/null 2>&1 && echo "  blastdb ok"
diamond makedb --in 7Apr2026_vConTACT2_proteins.faa -d inphared_prot --threads "$SLURM_CPUS_PER_TASK" >/dev/null 2>&1 && echo "  diamond ok"

# --- ICTV VMR (taxonomy reference for genus-level assignment)
V=$P/db/ictv; mkdir -p "$V"; cd "$V"
[ -s VMR_latest.xlsx ] || curl -sSL --retry 5 --max-time 300 \
  -o VMR_latest.xlsx "https://ictv.global/sites/default/files/VMR/VMR_MSL41.v1.20260729.xlsx" \
  || echo "FAILED vmr"
ls -la VMR_latest.xlsx 2>/dev/null | awk '{print "  VMR:", $5, "bytes"}'
echo "=== sizes:"; du -sh "$I" "$V" 2>/dev/null
