#!/bin/bash
#SBATCH --job-name=eemc_endoclust
#SBATCH --partition=batch
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
MMSEQS=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/pharokka/bin/mmseqs
E=$P/results/endolysin; mkdir -p "$E/tmp"; cd "$E"

# 1. pull the candidate sequences out of the per-genome proteomes
python3 - <<'PY'
import csv, os
from collections import defaultdict
P = "$P"
cand = list(csv.DictReader(open(f"{P}/results/consensus/endolysin_candidates.tsv"), delimiter="\t"))
by_genome = defaultdict(set)
for c in cand:
    by_genome[c["genome"]].add(c["protein_id"])
out, n = open(f"{P}/results/endolysin/candidates.faa", "w"), 0
for g, ids in by_genome.items():
    f = f"{P}/results/proteins/{g}.faa"
    if not os.path.exists(f):
        continue
    keep = False
    for line in open(f):
        if line.startswith(">"):
            keep = line[1:].split()[0] in ids
            if keep:
                n += 1
        if keep:
            w = line.split("#")[0].rstrip() + "\n" if line.startswith(">") else line
            out.write(w)
out.close()
print(f"candidates in table : {len(cand):,}")
print(f"sequences extracted : {n:,}")
PY

# 2. cluster at EEMC's two settings: 95/80 for near-identical, 70/80 for families
for s in "95:0.95" "70:0.70"; do
  tag=${s%%:*}; id=${s##*:}
  [ -s "clust${tag}_cluster.tsv" ] && continue
  "$MMSEQS" easy-linclust candidates.faa "clust${tag}" tmp \
     -e 0.001 --min-seq-id "$id" -c 0.80 --threads "$SLURM_CPUS_PER_TASK" \
     >/dev/null 2>&1 || echo "MMSEQS_FAIL $tag"
done

# 3. novelty of the candidates against known viral proteins
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phage_asm/bin:$PATH
for r in refseq_viral inphared; do
  db=$(ls $P/db/$r/*_prot.dmnd 2>/dev/null | head -1)
  [ -z "$db" ] && { echo "no dmnd for $r"; continue; }
  [ -s "dmnd_${r}.tsv" ] && continue
  diamond blastp -q candidates.faa -d "$db" -o "dmnd_${r}.tsv" \
    --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore \
    --max-target-seqs 5 --evalue 1e-5 --threads "$SLURM_CPUS_PER_TASK" \
    --quiet 2>/dev/null || echo "DIAMOND_FAIL $r"
done

python3 - <<'PY'
import csv, os
from collections import Counter, defaultdict
E = "$P/results/endolysin"
tot = sum(1 for l in open(f"{E}/candidates.faa") if l.startswith(">"))
for tag in ("95", "70"):
    f = f"{E}/clust{tag}_cluster.tsv"
    if not os.path.exists(f):
        continue
    reps = Counter()
    for line in open(f):
        reps[line.split("\t")[0]] += 1
    print(f"  {tag}% identity / 80% cov -> {len(reps):,} clusters "
          f"(largest {max(reps.values())}, singletons {sum(1 for v in reps.values() if v==1):,})")
print()
best = defaultdict(dict)
for r in ("refseq_viral", "inphared"):
    f = f"{E}/dmnd_{r}.tsv"
    if not os.path.exists(f):
        continue
    top = {}
    for line in open(f):
        p = line.split("\t")
        q, pid, ln, qlen = p[0], float(p[2]), int(p[3]), int(p[4])
        cov = 100 * ln / qlen
        if q not in top or pid > top[q][0]:
            top[q] = (pid, cov)
    # a candidate counts as "known" only at high identity over most of its length
    known = sum(1 for pid, cov in top.values() if pid >= 95 and cov >= 80)
    print(f"  vs {r:14} hits {len(top):,}/{tot:,}   known(>=95% id, >=80% cov) {known:,}"
          f"   NOVEL {tot-known:,} ({(tot-known)/tot:.2%})")
    for q, v in top.items():
        best[q][r] = v
allknown = sum(1 for q, d in best.items()
               if any(pid >= 95 and cov >= 80 for pid, cov in d.values()))
print(f"\n  {tot-allknown:,} ({(tot-allknown)/tot:.2%}) candidates not matched in any reference")
PY
