#!/usr/bin/env python3
"""Do the endolysin candidates sit in viral DNA, or in untrimmed host flank?

The consensus loci were never cut back to CheckV's viral boundaries, so each
locus can carry host sequence at one or both ends. Host genomes are full of
peptidoglycan hydrolases, so any candidate lying in that flank is a host
autolysin, not a phage endolysin. This maps every candidate onto CheckV's
region calls and counts how many fall outside the viral region.
"""
import csv, os
from collections import Counter, defaultdict

P = os.environ.get("PROJECT_ROOT", ".")
csv.field_size_limit(10_000_000)

# locus -> [(type, start, end)] in locus-relative coordinates
regions = {}
for r in csv.DictReader(open(f"{P}/results/checkv/contamination.tsv"), delimiter="\t"):
    if r["region_types"] in ("NA", ""):
        continue
    types = r["region_types"].split(",")
    coords = [c.split("-") for c in r["region_coords_bp"].split(",")]
    regions[r["contig_id"]] = [(t, int(a), int(b)) for t, (a, b) in zip(types, coords)]

loci = {r["locus_id"]: r for r in
        csv.DictReader(open(f"{P}/results/master_locus_table.tsv"), delimiter="\t")}

rank = list(csv.DictReader(open(f"{P}/results/endolysin_ranking.tsv"), delimiter="\t"))

# protein coordinates, read once per genome that actually has candidates
need = defaultdict(set)
for c in rank:
    need[loci[c["locus_id"]]["genome"]].add(c["protein_id"])

coords = {}
for g, pids in need.items():
    f = f"{P}/results/proteins/{g}.faa"
    if not os.path.exists(f):
        continue
    for line in open(f):
        if not line.startswith(">"):
            continue
        p = line[1:].split(" # ")
        if p[0] in pids:
            coords[p[0]] = (int(p[1]), int(p[2]))

verdict = Counter()
by_score = defaultdict(Counter)
rows = []
for c in rank:
    lid = c["locus_id"]
    L = loci[lid]
    pc = coords.get(c["protein_id"])
    regs = regions.get(lid)
    if pc is None:
        v = "no_protein_coords"
    elif regs is None:
        v = "no_host_called"          # CheckV found no host region: whole locus viral
    else:
        mid = (pc[0] + pc[1]) // 2 - int(L["start"]) + 1
        hit = [t for t, a, b in regs if a <= mid <= b]
        v = hit[0] if hit else "outside_locus"
    verdict[v] += 1
    rows.append((c["protein_id"], lid, float(c["score"]), v))
    if float(c["score"]) >= 7:
        by_score["score>=7"][v] += 1
    if float(c["score"]) >= 8:
        by_score["score>=8"][v] += 1

n = len(rank)
print(f"endolysin candidates: {n:,}\n")
for v, k in verdict.most_common():
    print(f"  {v:20s} {k:6,}  ({100*k/n:5.1f}%)")
for band, cc in by_score.items():
    tot = sum(cc.values())
    print(f"\n{band}  (n={tot})")
    for v, k in cc.most_common():
        print(f"  {v:20s} {k:5,}  ({100*k/tot:5.1f}%)")

with open(f"{P}/results/endolysin_region_check.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["protein_id", "locus_id", "score", "region"])
    w.writerows(rows)
print(f"\nwrote {P}/results/endolysin_region_check.tsv")
