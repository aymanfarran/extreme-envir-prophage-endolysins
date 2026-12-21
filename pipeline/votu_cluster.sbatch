#!/bin/bash
#SBATCH --job-name=eemc_votu
#SBATCH --partition=batch
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
P="${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}"
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/phage_asm/bin:${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH
C=$P/results/votu; mkdir -p "$C"; cd "$C"
IN=$P/results/consensus/prophage_loci.fna

# MIUViG species definition for viral sequences: 95% ANI over 85% of the shorter
# sequence. dRep (EEMC's choice) is built for bacterial genomes; anicalc/aniclust
# ship with CheckV and implement the accepted viral equivalent.
if [ ! -s blast.tsv ]; then
  makeblastdb -in "$IN" -dbtype nucl -out loci_db >/dev/null 2>&1
  blastn -query "$IN" -db loci_db -outfmt '6 std qlen slen' -max_target_seqs 10000 \
         -num_threads "$SLURM_CPUS_PER_TASK" -evalue 1e-5 -out blast.tsv
fi
echo "blast hits: $(wc -l < blast.tsv)"

anicalc -i blast.tsv -o ani.tsv
aniclust --fna "$IN" --ani ani.tsv --out clusters.tsv --min_ani 95 --min_tcov 85 --min_qcov 0
echo "vOTU clusters: $(wc -l < clusters.tsv)"

python3 - <<'PY'
import csv, collections
P = "$P"
loci = {r["locus_id"]: r for r in csv.DictReader(open(f"{P}/results/consensus/prophage_loci.tsv"), delimiter="\t")}
qual = {}
try:
    for r in csv.DictReader(open(f"{P}/results/checkv/quality_summary.tsv"), delimiter="\t"):
        qual[r["contig_id"]] = r["checkv_quality"]
except FileNotFoundError:
    pass
rows, sizes = [], []
for line in open(f"{P}/results/votu/clusters.tsv"):
    rep, members = line.rstrip("\n").split("\t")[:2]
    m = members.split(",")
    sizes.append(len(m))
    rows.append({"votu_id": rep, "n_members": len(m),
                 "checkv_quality": qual.get(rep, "NA"),
                 "n_tools": loci.get(rep, {}).get("n_tools", "NA"),
                 "members": members})
with open(f"{P}/results/votu/votu_table.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)
print(f"\nloci clustered      : {sum(sizes):,}")
print(f"vOTUs (species)     : {len(rows):,}")
print(f"singletons          : {sum(1 for s in sizes if s == 1):,}")
print(f"largest vOTU        : {max(sizes)} members")
q = collections.Counter(r["checkv_quality"] for r in rows)
print("representative quality:", dict(q.most_common()))
PY
