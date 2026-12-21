#!/usr/bin/env python3
import os
"""Collapse the ranking to one lead per 95% protein cluster.

The same prophage recovered from a set of closely related genomes yields many
identical proteins, so an un-collapsed top list repeats a handful of enzymes.
Keeping the best-scoring member of each cluster gives a list where every row is
a different protein to order.
"""
import csv
from collections import Counter

P = os.environ.get("PROJECT_ROOT", ".")
csv.field_size_limit(10_000_000)

rep = {}
for line in open(f"{P}/results/endolysin_all/clust95_cluster.tsv"):
    r, m = line.rstrip("\n").split("\t")[:2]
    rep[m] = r
size = Counter(rep.values())

rank = list(csv.DictReader(open(f"{P}/results/endolysin_ranking_all.tsv"),
                           delimiter="\t"))
rank.sort(key=lambda r: -float(r["score"]))

seen, leads = set(), []
for r in rank:
    k = rep.get(r["protein_id"], r["protein_id"])
    r["cluster95"] = k
    r["cluster95_size"] = size.get(k, 1)
    if k in seen:
        continue
    seen.add(k)
    leads.append(r)

with open(f"{P}/results/endolysin_leads_dedup95.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(leads[0].keys()))
    w.writeheader(); w.writerows(leads)
# the full ranking keeps the cluster columns so nothing is lost
with open(f"{P}/results/endolysin_ranking_all.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rank[0].keys()))
    w.writeheader(); w.writerows(rank)

sc = [float(r["score"]) for r in leads]
print(f"candidates          : {len(rank):,}")
print(f"unique 95% clusters : {len(leads):,}")
for t in (9, 8, 7, 6):
    print(f"  leads score >= {t}: {sum(1 for x in sc if x >= t):,}")
print(f"\nlargest clusters collapsed: "
      f"{[f'{k}({v})' for k, v in size.most_common(3)]}")
print(f"Pink Lake leads     : {sum(1 for r in leads if r['genome'].startswith('PL')):,}")
print("\ntop 12 distinct leads:")
for r in leads[:12]:
    print(f"  {r['protein_id']:26s} {r['score']:>5}  {r['catalytic_family']:16s} "
          f"x{r['cluster95_size']:<4} {r['habitat']}")
top = leads[:200]
print("\ntop-200 distinct leads - families:",
      dict(Counter(r["catalytic_family"] for r in top).most_common(6)))
print("top-200 distinct leads - habitats:",
      dict(Counter(r["habitat"] for r in top).most_common()))
