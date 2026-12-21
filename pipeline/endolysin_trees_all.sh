#!/bin/bash
#SBATCH --job-name=eemc_trees
#SBATCH --partition=batch
#SBATCH --time=20:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
ENV=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/iqtree/bin
FT=${PL_PROJECT_ROOT:?set PL_PROJECT_ROOT to the Pink Lake project directory}/envs/host_phylogeny/bin/FastTree
T=$P/results/trees_all; mkdir -p "$T"; cd "$T"

# Split candidates by catalytic family. Families are unrelated folds, so a single
# alignment across all of them is meaningless - one tree per family, as in the
# Pink Lake paper.
python3 - <<'PY'
import csv, os
from collections import defaultdict
P = "$P"
fam = {}
for c in csv.DictReader(open(f"{P}/results/candidates_all.tsv"), delimiter="\t"):
    f = c["catalytic_families"].split(";")[0]
    fam[c["protein_id"]] = f
seqs, name, buf = {}, None, []
for line in open(f"{P}/results/candidates_all.faa"):
    if line.startswith(">"):
        if name: seqs[name] = "".join(buf)
        name, buf = line[1:].split()[0], []
    else: buf.append(line.strip())
if name: seqs[name] = "".join(buf)
groups = defaultdict(list)
for pid, f in fam.items():
    if pid in seqs: groups[f].append(pid)
os.makedirs(f"{P}/results/trees_all/fam", exist_ok=True)
kept = 0
for f, ids in sorted(groups.items(), key=lambda x: -len(x[1])):
    if len(ids) < 4:            # too few tips for a meaningful tree
        continue
    safe = f.replace("/", "_").replace(" ", "_")
    with open(f"{P}/results/trees_all/fam/{safe}.faa", "w") as fh:
        for i in ids: fh.write(f">{i}\n{seqs[i]}\n")
    print(f"  {len(ids):5,}  {f}")
    kept += 1
print(f"families with >=4 members: {kept}")
PY

# MAFFT -> trimAl -> tree. FastTree for the large families (IQ-TREE would take
# days at these sizes), IQ-TREE with 1000 UFBoot where the family is small enough.
for f in fam/*.faa; do
  b=$(basename "$f" .faa)
  n=$(grep -c '^>' "$f")
  [ -s "fam/${b}.treefile" ] || [ -s "fam/${b}.nwk" ] || {
    "$ENV/mafft" --auto --thread "$SLURM_CPUS_PER_TASK" "$f" > "fam/${b}.aln" 2>/dev/null
    "$ENV/trimal" -in "fam/${b}.aln" -out "fam/${b}.trim" -gt 0.5 2>/dev/null
    if [ "$n" -le 250 ]; then
      "$ENV/iqtree" -s "fam/${b}.trim" -m MFP -B 1000 -T "$SLURM_CPUS_PER_TASK" \
                    -pre "fam/${b}" --quiet 2>/dev/null || echo "IQTREE_FAIL $b"
    else
      "$FT" -lg "fam/${b}.trim" > "fam/${b}.nwk" 2>/dev/null || echo "FASTTREE_FAIL $b"
    fi
    echo "  built $b (n=$n)"
  }
done
echo "=== trees produced:"; ls fam/*.treefile fam/*.nwk 2>/dev/null | wc -l
