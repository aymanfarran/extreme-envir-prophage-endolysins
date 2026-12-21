#!/usr/bin/env python3
"""Per-candidate reference-database membership and cluster assignment.

Feeds the Fig 2 panels: which candidates match a known viral protein in each
reference set, and how they group at the two clustering thresholds.
"""
import csv, os
from collections import Counter

P = os.environ.get("PROJECT_ROOT", ".")
csv.field_size_limit(10_000_000)
MIN_QCOV = 50          # a fragmentary alignment is not evidence of a known protein

rank = {r["protein_id"]: r for r in
        csv.DictReader(open(f"{P}/results/endolysin_ranking_all.tsv"), delimiter="\t")}

best = {}
for ref in ("refseq_viral", "inphared"):
    f = f"{P}/results/endolysin_all/dmnd_{ref}.tsv"
    if not os.path.exists(f):
        print(f"missing {f}")
        continue
    for line in open(f):
        p = line.rstrip("\n").split("\t")
        if len(p) < 7 or float(p[6]) < MIN_QCOV:
            continue
        q, ident = p[0], float(p[2])
        k = (q, ref)
        if k not in best or ident > best[k]:
            best[k] = ident

clust = {}
for thr in (95, 70):
    m = {}
    for line in open(f"{P}/results/endolysin_all/clust{thr}_cluster.tsv"):
        r, mem = line.rstrip("\n").split("\t")[:2]
        m[mem] = r
    clust[thr] = m

rows = []
for pid, r in rank.items():
    ref_i = best.get((pid, "refseq_viral"))
    inp_i = best.get((pid, "inphared"))
    rows.append({
        "protein_id": pid,
        "habitat": r["habitat"], "genome": r["genome"],
        "catalytic_family": r["catalytic_family"],
        "modular": r["modular"], "score": r["score"],
        "cluster95": clust[95].get(pid, pid), "cluster70": clust[70].get(pid, pid),
        "hit_refseq": "yes" if ref_i is not None else "no",
        "identity_refseq": f"{ref_i:.1f}" if ref_i is not None else "",
        "hit_inphared": "yes" if inp_i is not None else "no",
        "identity_inphared": f"{inp_i:.1f}" if inp_i is not None else "",
        "hit_any": "yes" if (ref_i is not None or inp_i is not None) else "no",
    })

with open(f"{P}/results/protein_sets.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

n = len(rows)
print(f"candidates: {n:,}")
print(f"  hit RefSeq viral : {sum(1 for r in rows if r['hit_refseq']=='yes'):,}")
print(f"  hit INPHARED     : {sum(1 for r in rows if r['hit_inphared']=='yes'):,}")
print(f"  hit neither      : {sum(1 for r in rows if r['hit_any']=='no'):,}")
print(f"  clusters 95/70   : {len({r['cluster95'] for r in rows}):,} / "
      f"{len({r['cluster70'] for r in rows}):,}")
print("\nhabitat-unique 95% clusters:")
hab = {}
for r in rows:
    hab.setdefault(r["cluster95"], set()).add(r["habitat"])
uniq = Counter(next(iter(v)) for v in hab.values() if len(v) == 1)
print(" ", dict(uniq.most_common()))
print(f"  shared across all 7: {sum(1 for v in hab.values() if len(v) == 7)}")
print(f"  shared by >1       : {sum(1 for v in hab.values() if len(v) > 1)}")
