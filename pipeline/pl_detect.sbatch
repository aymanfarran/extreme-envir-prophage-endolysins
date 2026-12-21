#!/bin/bash
#SBATCH --job-name=pl_detect
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=logs/%x_%j.out
# The 13 Pink Lake isolates through the identical Tier A + Tier B path used for
# the 9,030 catalogue genomes, so thresholds and callers match exactly.
set -uo pipefail
OLD=${PL_PROJECT_ROOT:?set PL_PROJECT_ROOT to the Pink Lake project directory}
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export TF_USE_LEGACY_KERAS=1

for f in "$P"/genomes_pl/*.fna; do
  acc=$(basename "$f" .fna)

  if [ ! -s "$P/results/genomad/$acc/${acc}_summary/${acc}_virus_summary.tsv" ]; then
    ( export PATH=$OLD/envs/genomad/bin:$PATH
      $OLD/envs/genomad/bin/genomad end-to-end --threads "$SLURM_CPUS_PER_TASK" \
        "$f" "$P/results/genomad/$acc" \
        ${GENOMAD_DB:?set GENOMAD_DB to the geNomad database directory} ) >/dev/null 2>&1 \
      || echo "GENOMAD_FAIL $acc"
  fi

  if [ ! -s "$P/results/virsorter2_provirus/$acc/final-viral-boundary.tsv" ]; then
    ( export PATH=$OLD/envs/virsorter2/bin:${CONDA_BASE:?set CONDA_BASE to your conda installation}/bin:$PATH
      virsorter run -w "$P/results/virsorter2_provirus/$acc" -i "$f" -j "$SLURM_CPUS_PER_TASK" \
        --db-dir "$OLD/db/virsorter2_db_20260804" --include-groups dsDNAphage,ssDNA \
        --min-length 1500 --min-score 0.5 ) >/dev/null 2>&1 || echo "VS2_FAIL $acc"
  fi

  gbk="$P/results/prokka/$acc/$acc.gbk"
  if [ ! -s "$gbk" ]; then
    ( export PATH=$OLD/envs/prokka/bin:$PATH
      prokka --outdir "$P/results/prokka/$acc" --prefix "$acc" --kingdom Bacteria \
        --cpus "$SLURM_CPUS_PER_TASK" --force "$f" ) >/dev/null 2>&1 || echo "PROKKA_FAIL $acc"
  fi
  if [ -s "$gbk" ] && [ ! -s "$P/results/phispy/$acc/prophage_coordinates.tsv" ]; then
    mkdir -p "$P/results/phispy/$acc"
    ${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phispy/bin/python \
      ${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phispy/bin/PhiSpy.py "$gbk" \
      -o "$P/results/phispy/$acc" --threads "$SLURM_CPUS_PER_TASK" \
      --output_choice 511 --include_all_repeats >/dev/null 2>&1 || echo "PHISPY_FAIL $acc"
  fi

  faa="$P/results/proteins/$acc.faa"; tbl="$P/results/pfam/$acc.domtbl"
  export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH
  [ -s "$faa" ] || prodigal -i "$f" -a "$faa" -p meta -q -o /dev/null 2>/dev/null
  [ -s "$tbl" ] || [ ! -s "$faa" ] || hmmsearch --cut_ga --cpu "$SLURM_CPUS_PER_TASK" \
      --domtblout "$tbl" "$P/db/pfam/Pfam-A.hmm" "$faa" >/dev/null 2>&1
  echo "done $acc"
done
