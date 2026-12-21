#!/bin/bash
#SBATCH --job-name=postproc
#SBATCH --partition=batch
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --output=logs/%x_%j.out
# structure_best.tsv had no script of its own - it was reduced from the Foldseek
# hits by hand. Doing it here means the supplementary tables can be rebuilt from
# the pipeline without a manual step in the middle.
set -euo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
H=$P/results/structure_all/hits.tsv
[ -s "$H" ] || { echo "FATAL missing $H"; exit 1; }

python3 - <<'PY'
import csv
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
best={}
with open(f"{P}/results/structure_all/hits.tsv") as fh:
    for line in fh:
        q=line.rstrip("\n").split("\t")
        if len(q)<8: continue
        try: ev=float(q[4])
        except ValueError: continue
        if q[0] not in best or ev < best[q[0]][0]:
            best[q[0]]=(ev,q)
cols=["protein_id","best_pdb","evalue","fident","bits","qcov","tcov"]
with open(f"{P}/results/structure_best.tsv","w",newline="") as fh:
    w=csv.writer(fh,delimiter="\t"); w.writerow(cols)
    for pid,(ev,q) in sorted(best.items()):
        w.writerow([q[0],q[1],q[4],q[2],q[5],q[6],q[7]])
print(f"structure_best.tsv: {len(best):,} proteins with a structural match")
PY

echo "== build_suppdata"
python3 $P/scripts/build_suppdata.py 2>&1 | tail -20
