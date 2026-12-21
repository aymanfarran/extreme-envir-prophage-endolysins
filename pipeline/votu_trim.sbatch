#!/bin/bash
#SBATCH --job-name=votu_trim
#SBATCH --partition=batch
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phage_asm/bin:${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH
C=$P/results/votu_trim; rm -rf "$C"; mkdir -p "$C"; cd "$C"
IN=$P/results/consensus/prophage_loci_trimmed.fna
# Re-clustered on trimmed sequences: host flank inflates length and so distorts
# the 85% alignment-fraction test that defines a viral species.
makeblastdb -in "$IN" -dbtype nucl -out loci_db >/dev/null 2>&1
blastn -query "$IN" -db loci_db -outfmt '6 std qlen slen' -max_target_seqs 10000 \
       -num_threads "$SLURM_CPUS_PER_TASK" -evalue 1e-5 -out blast.tsv
echo "blast hits: $(wc -l < blast.tsv)"
anicalc -i blast.tsv -o ani.tsv
aniclust --fna "$IN" --ani ani.tsv --out clusters.tsv --min_ani 95 --min_tcov 85 --min_qcov 0
echo "vOTUs: $(wc -l < clusters.tsv)  from $(grep -c '^>' $IN) loci"
