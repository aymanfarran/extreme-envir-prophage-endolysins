#!/usr/bin/env python3
"""Keep only endolysin candidates that lie inside a trimmed viral region.

Tests the protein's genome coordinates against the trimmed locus intervals
rather than reusing CheckV's region labels, so loci that yielded several viral
segments are handled correctly and each surviving candidate is re-pointed at the
trimmed locus it actually sits in.
"""
import csv, os
from collections import defaultdict, Counter

P = os.environ.get("PROJECT_ROOT", ".")
csv.field_size_limit(10_000_000)

trim = list(csv.DictReader(open(f"{P}/results/consensus/trimmed_locus_map.tsv"),
                           delimiter="\t"))
by_contig = defaultdict(list)
for t in trim:
    by_contig[t["contig"]].append((int(t["start"]), int(t["end"]), t))

loci = {r["locus_id"]: r for r in
        csv.DictReader(open(f"{P}/results/master_locus_table.tsv"), delimiter="\t")}
rank = list(csv.DictReader(open(f"{P}/results/endolysin_ranking.tsv"), delimiter="\t"))

need = defaultdict(set)
for c in rank:
    need[loci[c["locus_id"]]["genome"]].add(c["protein_id"])
coords = {}
for g, pids in need.items():
    f = f"{P}/results/proteins/{g}.faa"
    if not os.path.exists(f):
        continue
    for line in open(f):
        if line.startswith(">"):
            p = line[1:].split(" # ")
            if p[0] in pids:
                coords[p[0]] = (int(p[1]), int(p[2]))

kept, drop = [], Counter()
for c in rank:
    pc = coords.get(c["protein_id"])
    if pc is None:
        drop["no_coordinates"] += 1
        continue
    contig = loci[c["locus_id"]]["contig"]
    mid = (pc[0] + pc[1]) // 2
    hit = next((t for a, b, t in by_contig.get(contig, []) if a <= mid <= b), None)
    if hit is None:
        drop["outside_viral_region"] += 1
        continue
    row = dict(c)
    row["trimmed_locus_id"] = hit["trimmed_locus_id"]
    row["trim_class"] = hit["trim_class"]
    row["protein_start"], row["protein_end"] = pc
    kept.append(row)

with open(f"{P}/results/endolysin_candidates_trimmed.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(kept[0].keys()))
    w.writeheader(); w.writerows(kept)

n0 = len(rank)
print(f"candidates before : {n0:,}")
for k, v in drop.most_common():
    print(f"  dropped {k:22s} {v:5,}  ({100*v/n0:4.1f}%)")
print(f"candidates after  : {len(kept):,}  ({100*len(kept)/n0:.1f}% retained)\n")

for band in (8, 7, 6):
    b0 = [c for c in rank if float(c["score"]) >= band]
    b1 = [c for c in kept if float(c["score"]) >= band]
    print(f"  score >= {band}: {len(b0):5,} -> {len(b1):5,}  "
          f"({len(b0)-len(b1)} removed)")

fam = Counter(c["catalytic_family"] for c in sorted(
    kept, key=lambda r: -float(r["score"]))[:200])
hab = Counter(c["habitat"] for c in sorted(
    kept, key=lambda r: -float(r["score"]))[:200])
print("\ntop-200 families:", dict(fam.most_common(6)))
print("top-200 habitats:", dict(hab.most_common(7)))
