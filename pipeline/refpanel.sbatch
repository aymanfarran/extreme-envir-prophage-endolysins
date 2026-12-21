#!/bin/bash
#SBATCH --job-name=refpanel
#SBATCH --partition=batch
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
MMSEQS=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/pharokka/bin/mmseqs
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH
R=$P/results/refpanel; rm -rf "$R"; mkdir -p "$R/tmp"; cd "$R"

# Only the 52 panel families are needed here, so search those HMMs rather than
# all of Pfam-A: the full profile set against 1.4 M reference proteins was
# running at hours per proteome for hits we would immediately discard.
# Fetch by NAME, not accession: Pfam-A carries versioned accessions
# (PF00959.22) that bare panel accessions never match, and hmmfetch reports
# nothing when a key misses - the first attempt produced an empty profile file
# and every downstream count silently came back as "ours only".
cut -f2 "$P/inputs/pg_hydrolase_panel.tsv" | tail -n +2 > panel_names.txt
[ -s "$P/db/pfam/Pfam-A.hmm.ssi" ] || hmmfetch --index "$P/db/pfam/Pfam-A.hmm" >/dev/null 2>&1
hmmfetch -f "$P/db/pfam/Pfam-A.hmm" panel_names.txt > panel.hmm 2> hmmfetch.err
n=$(grep -c '^NAME' panel.hmm)
echo "panel HMMs fetched: $n of $(wc -l < panel_names.txt)"
[ "$n" -ge 40 ] || { echo "FATAL: profile fetch failed"; head -3 hmmfetch.err; exit 1; }
hmmpress -f panel.hmm >/dev/null 2>&1

for src in "refseq_viral:$P/db/refseq_viral/refseq_viral_protein.faa" \
           "inphared:$P/db/inphared/7Apr2026_vConTACT2_proteins.faa"; do
  name=${src%%:*}; faa=${src#*:}
  [ -s "$faa" ] || { echo "MISSING $faa"; continue; }
  hmmsearch --cut_ga --cpu "$SLURM_CPUS_PER_TASK" \
      --domtblout "${name}.domtbl" panel.hmm "$faa" >/dev/null 2>&1
  echo "$name: $(grep -vc '^#' ${name}.domtbl) domain rows"
done

python3 - <<'PY'
import csv, os
P = "$P"; R = f"{P}/results/refpanel"
panel = {r["pfam_name"] for r in
         csv.DictReader(open(f"{P}/inputs/pg_hydrolase_panel.tsv"), delimiter="\t")
         if r["role"] == "catalytic"}
for name, faa in (("refseq_viral", f"{P}/db/refseq_viral/refseq_viral_protein.faa"),
                  ("inphared", f"{P}/db/inphared/7Apr2026_vConTACT2_proteins.faa")):
    dom = f"{R}/{name}.domtbl"
    if not os.path.exists(dom):
        continue
    keep = {p[0] for p in (l.split() for l in open(dom) if not l.startswith("#"))
            if len(p) >= 23 and p[3] in panel}
    out, w = open(f"{R}/{name}_pg.faa", "w"), False
    for line in open(faa):
        if line.startswith(">"):
            w = line[1:].split()[0] in keep
            if w:
                out.write(f">{name}|{line[1:].split()[0]}\n")
        elif w:
            out.write(line)
    out.close()
    print(f"{name}: {len(keep):,} PG-hydrolase proteins")
PY

sed 's/^>/>ours|/' "$P/results/candidates_all.faa" > ours_pg.faa
cat ours_pg.faa refseq_viral_pg.faa inphared_pg.faa > all_three.faa
echo "combined: $(grep -c '^>' all_three.faa)"
$MMSEQS easy-linclust all_three.faa three tmp --min-seq-id 0.70 -c 0.8 \
    --threads "$SLURM_CPUS_PER_TASK" >/dev/null 2>&1
echo "clusters: $(grep -c '^>' three_rep_seq.fasta)"

python3 - <<'PY'
import csv
from collections import defaultdict, Counter
R = "$P/results/refpanel"
src = defaultdict(set)
for line in open(f"{R}/three_cluster.tsv"):
    rep, mem = line.rstrip("\n").split("\t")[:2]
    src[rep].add(mem.split("|")[0])
c = Counter(frozenset(v) for v in src.values())
print(f"\nclusters: {len(src):,}")
for k, v in sorted(c.items(), key=lambda kv: -kv[1]):
    print(f"  {'+'.join(sorted(k)):40s} {v:6,}")
with open(f"{R}/venn_counts.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["sets", "n_clusters"])
    for k, v in sorted(c.items(), key=lambda kv: -kv[1]):
        w.writerow(["+".join(sorted(k)), v])
PY
