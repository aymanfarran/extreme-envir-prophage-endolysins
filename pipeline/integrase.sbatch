#!/bin/bash
#SBATCH --job-name=integrase
#SBATCH --partition=batch
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=logs/%x_%j.out
# Temperate phages integrate and so encode a recombinase; lytic ones generally do
# not. Annotation text is patchy across INPHARED, so the call is made from the
# domains themselves: tyrosine recombinases (Phage_integrase and its SAM-domain
# relatives) and serine recombinases (Resolvase, Recombinase).
#
# Fetch by NAME, not accession: Pfam-A carries versioned accessions (PF00589.25)
# that a bare accession never matches, and hmmfetch reports success either way.
set -euo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH
W=$P/results/integrase; rm -rf "$W"; mkdir -p "$W"; cd "$W"

printf "%s\n" Phage_integrase Phage_int_SAM_1 Phage_int_SAM_3 Phage_int_SAM_4 \
              Phage_int_SAM_5 Resolvase Recombinase > names.txt
hmmfetch -f "$P/db/pfam/Pfam-A.hmm" names.txt > int.hmm 2> hmmfetch.err
n=$(grep -c '^NAME' int.hmm || true)
echo "integrase HMMs fetched: $n"
[ "$n" -ge 5 ] || { echo "FATAL profile fetch failed"; head -3 hmmfetch.err; exit 1; }
hmmpress -f int.hmm >/dev/null

hmmsearch --cut_ga --cpu "$SLURM_CPUS_PER_TASK" --domtblout int.domtbl \
    int.hmm "$P/db/inphared/7Apr2026_vConTACT2_proteins.faa" >/dev/null
echo "domtbl rows: $(grep -vc '^#' int.domtbl || true)"
awk '!/^#/{acc=$1; sub(/_[0-9]+$/,"",acc); print acc}' int.domtbl | sort -u > temperate_hmm.txt
echo "genomes with a recombinase domain: $(wc -l < temperate_hmm.txt)"
