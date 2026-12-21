#!/bin/bash
#SBATCH --job-name=votu_all
#SBATCH --partition=batch
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phage_asm/bin:${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH
C=$P/results/votu_all; rm -rf "$C"; mkdir -p "$C"; cd "$C"
IN=$P/results/consensus/prophage_loci_trimmed_all.fna
# Re-clustered on trimmed sequences: host flank inflates length and so distorts
# the 85% alignment-fraction test that defines a viral species.
makeblastdb -in "$IN" -dbtype nucl -out loci_db >/dev/null 2>&1
blastn -query "$IN" -db loci_db -outfmt '6 std qlen slen' -max_target_seqs 10000 \
       -num_threads "$SLURM_CPUS_PER_TASK" -evalue 1e-5 -out blast.tsv
echo "blast hits: $(wc -l < blast.tsv)"
anicalc -i blast.tsv -o ani.tsv
aniclust --fna "$IN" --ani ani.tsv --out clusters.tsv --min_ani 95 --min_tcov 85 --min_qcov 0
echo "vOTUs: $(wc -l < clusters.tsv)  from $(grep -c '^>' $IN) loci"

# Novelty follows in the same job so it always runs on these representatives.
N=$P/results/novelty_all; rm -rf "$N"; mkdir -p "$N"; cd "$N"
python3 - <<'PY'
P = "$P"
reps = {l.split("\t")[0] for l in open(f"{P}/results/votu_all/clusters.tsv")}
out, w = open(f"{P}/results/novelty_all/votu_reps.fna", "w"), False
for line in open(f"{P}/results/consensus/prophage_loci_trimmed_all.fna"):
    if line.startswith(">"):
        w = line[1:].split()[0] in reps
    if w:
        out.write(line)
out.close()
print(f"representatives: {len(reps):,}")
PY
for ref in refseq_viral:refseq_viral/refseq_viral_nucl inphared:inphared/inphared_nucl; do
  name=${ref%%:*}; db=$P/db/${ref##*:}
  [ -s "${db}.nin" ] || { echo "SKIP $name"; continue; }
  blastn -query votu_reps.fna -db "$db" -outfmt '6 std qlen slen' \
         -max_target_seqs 25 -evalue 1e-5 -num_threads "$SLURM_CPUS_PER_TASK" \
         -out "hits_${name}.tsv"
  anicalc -i "hits_${name}.tsv" -o "ani_${name}.tsv"
  echo "  $name hits: $(wc -l < hits_${name}.tsv)"
done
python3 - <<'PY'
import csv, os
P = "$P"
reps = {l.split("\t")[0] for l in open(f"{P}/results/votu_all/clusters.tsv")}
tot, hit_any = len(reps), set()
print(f"\nvOTUs assessed: {tot:,}\n")
for name in ("refseq_viral", "inphared"):
    f = f"{P}/results/novelty_all/ani_{name}.tsv"
    if not os.path.exists(f):
        continue
    h = set()
    for r in csv.DictReader(open(f), delimiter="\t"):
        if r["qname"] != r["tname"] and float(r["pid"]) >= 95 and float(r["tcov"]) >= 85:
            h.add(r["qname"])
    hit_any |= h
    print(f"  vs {name:14} matched {len(h):,}   NOVEL {tot-len(h):,} ({(tot-len(h))/tot:.2%})")
n = tot - len(hit_any)
print(f"\n  {n:,} ({n/tot:.2%}) vOTUs not mapped to any reference")
pl = {r for r in reps if r.startswith("PL")}
print(f"\n  Pink Lake representatives: {len(pl)}  novel: {len(pl - hit_any)}")
PY
