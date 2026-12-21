#!/bin/bash
#SBATCH --job-name=eemc_pfam
#SBATCH --partition=batch
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH
mkdir -p $P/db/pfam && cd $P/db/pfam
for f in Pfam-A.hmm.gz Pfam-A.hmm.dat.gz relnotes.txt; do
  [ -s "${f%.gz}" ] || [ -s "$f" ] || curl -sSL -O --retry 5 \
    "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/$f" || echo "FAILED $f"
done
[ -s Pfam-A.hmm ] || gunzip -f Pfam-A.hmm.gz
[ -s Pfam-A.hmm.h3i ] || hmmpress Pfam-A.hmm
grep -c "^NAME" Pfam-A.hmm | xargs echo "Pfam families:"
head -3 relnotes.txt 2>/dev/null
