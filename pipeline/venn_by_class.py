#!/usr/bin/env python3
"""Split the three-way cluster comparison by enzyme class.

Endolysins cut peptidoglycan by three chemically distinct routes, and the panel
families group cleanly onto them. Each class gets its own Venn, the same way the
source paper repeats its overlap panel for three functional gene categories.
"""
import csv, os
from collections import defaultdict, Counter

P = os.environ.get("PROJECT_ROOT", ".")
R = f"{P}/results/refpanel"
csv.field_size_limit(10_000_000)

CLASS = {
    "glycosidase": {"Phage_lysozyme", "Glyco_hydro_25", "Glyco_hydro_19",
                    "Glucosaminidase", "Muramidase", "Lysozyme_like", "Pesticin",
                    "SLT", "SLT_2", "SLT_L", "Transglycosylas"},
    "amidase":     {"Amidase_2", "Amidase_3", "Amidase_5", "Amidase_6",
                    "Hydrolase_2", "Endolysin", "Endolysin_A"},
    "peptidase":   {"CHAP", "Peptidase_M23", "Peptidase_M15", "Peptidase_M15_2",
                    "Peptidase_M15_3", "Peptidase_M15_4", "VanY"},
}
fam2class = {f: c for c, fs in CLASS.items() for f in fs}

# family per protein: ours from the candidate table, references from their scans
fam = {}
for r in csv.DictReader(open(f"{P}/results/candidates_all.tsv"), delimiter="\t"):
    fam[f"ours|{r['protein_id']}"] = r["catalytic_families"].split(";")[0]
for name in ("refseq_viral", "inphared"):
    dom = f"{R}/{name}.domtbl"
    if not os.path.exists(dom):
        continue
    best = {}
    for line in open(dom):
        if line.startswith("#"):
            continue
        p = line.split()
        if len(p) < 23 or p[3] not in fam2class:
            continue
        try:
            ev = float(p[6])
        except ValueError:
            continue
        k = f"{name}|{p[0]}"
        if k not in best or ev < best[k][1]:
            best[k] = (p[3], ev)
    fam.update({k: v[0] for k, v in best.items()})

members = defaultdict(list)
for line in open(f"{R}/three_cluster.tsv"):
    rep, mem = line.rstrip("\n").split("\t")[:2]
    members[rep].append(mem)

out = []
for cls in ("amidase", "glycosidase", "peptidase"):
    c = Counter()
    for rep, mem in members.items():
        fams = {fam.get(m) for m in mem} - {None}
        if not any(fam2class.get(f) == cls for f in fams):
            continue
        c[frozenset(m.split("|")[0] for m in mem)] += 1
    tot = sum(c.values())
    ours = sum(v for k, v in c.items() if "ours" in k)
    only = c.get(frozenset({"ours"}), 0)
    print(f"\n{cls}: {tot:,} clusters | ours {ours:,} | ours-only {only:,} "
          f"({100*only/ours if ours else 0:.1f}%)")
    for k, v in sorted(c.items(), key=lambda kv: -kv[1]):
        print(f"   {'+'.join(sorted(k)):34s} {v:6,}")
        out.append({"class": cls, "sets": "+".join(sorted(k)), "n_clusters": v})

with open(f"{R}/venn_counts_by_class.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, delimiter="\t", fieldnames=["class", "sets", "n_clusters"])
    w.writeheader(); w.writerows(out)
print(f"\nwrote {R}/venn_counts_by_class.tsv")
