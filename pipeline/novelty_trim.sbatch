#!/bin/bash
#SBATCH --job-name=novelty_trim
#SBATCH --partition=batch
#SBATCH --time=16:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phage_asm/bin:${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH
N=$P/results/novelty_trim; rm -rf "$N"; mkdir -p "$N"; cd "$N"

# Novelty on trimmed representatives. The untrimmed run compared sequences that
# were 28% host by mass; host DNA cannot match a viral database, so absence of a
# hit was partly an artefact of the flank rather than evidence of a new virus.
python3 - <<'PY'
import csv
P = "$P"
reps = set()
for line in open(f"{P}/results/votu_trim/clusters.tsv"):
    reps.add(line.split("\t")[0])
keep, name = [], None
out = open(f"{P}/results/novelty_trim/votu_reps.fna", "w")
w = False
for line in open(f"{P}/results/consensus/prophage_loci_trimmed.fna"):
    if line.startswith(">"):
        w = line[1:].split()[0] in reps
    if w:
        out.write(line)
out.close()
print(f"representatives written: {len(reps):,}")
PY

for ref in refseq_viral:refseq_viral/refseq_viral_nucl inphared:inphared/inphared_nucl; do
  name=${ref%%:*}; db=$P/db/${ref##*:}
  [ -s "${db}.nin" ] || { echo "SKIP $name (db not built)"; continue; }
  echo "=== blastn vs $name"
  blastn -query votu_reps.fna -db "$db" -outfmt '6 std qlen slen' \
         -max_target_seqs 25 -evalue 1e-5 -num_threads "$SLURM_CPUS_PER_TASK" \
         -out "hits_${name}.tsv"
  anicalc -i "hits_${name}.tsv" -o "ani_${name}.tsv"
  echo "  hits: $(wc -l < hits_${name}.tsv)"
done

python3 - <<'PY'
import csv, os
P = "$P"
N = f"{P}/results/novelty_trim"
reps = {line.split("\t")[0] for line in open(f"{P}/results/votu_trim/clusters.tsv")}
total = len(reps)
matched_any = set()
print(f"\nvOTUs assessed: {total:,}\n")
for name in ("refseq_viral", "inphared"):
    f = f"{N}/ani_{name}.tsv"
    if not os.path.exists(f):
        print(f"  {name}: no result"); continue
    hit = set()
    for r in csv.DictReader(open(f), delimiter="\t"):
        if r["qname"] == r["tname"]:
            continue
        try:
            if float(r["pid"]) >= 95 and float(r["tcov"]) >= 85:
                hit.add(r["qname"])
        except (KeyError, ValueError):
            continue
    matched_any |= hit
    novel = total - len(hit)
    print(f"  vs {name:14} matched {len(hit):,}   NOVEL {novel:,} ({novel/total:.2%})")
novel_all = total - len(matched_any)
print(f"\n  {novel_all:,} ({novel_all/total:.2%}) vOTUs not mapped to any reference")
PY
