#!/bin/bash
#SBATCH --job-name=cat_trees_all
#SBATCH --partition=batch
#SBATCH --time=20:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH

# Both steps skip work whose output already exists, which is what makes them
# resumable - and what makes them silently reuse results keyed to the previous
# protein ids. Clear both directories so the run reflects the current ids.
rm -rf "$P/results/catalytic_all" "$P/results/trees_all"

echo "=== catalytic-residue integrity"
python3 $P/scripts/catalytic_check_all.py 2>&1 | tail -8

echo
echo "=== per-family trees"
sed -e 's|results/consensus/endolysin_candidates.tsv|results/candidates_all.tsv|' \
    -e 's|c\["catalytic"\]|c["catalytic_families"]|' \
    -e 's|results/endolysin/candidates.faa|results/candidates_all.faa|' \
    -e 's|results/trees|results/trees_all|g' \
    $P/scripts/endolysin_trees.sbatch > $P/scripts/endolysin_trees_all.sh
bash $P/scripts/endolysin_trees_all.sh 2>&1 | tail -8

echo
echo "=== id check"
head -2 "$P/results/catalytic_all/catalytic_integrity.tsv" | cut -f1
