#!/usr/bin/env python3
"""Score each candidate on how well it sits in a lysis cassette.

A phage endolysin is normally transcribed beside the holin that lets it reach
the peptidoglycan, often with a spanin alongside; a host autolysin sits in the
chromosome with no such neighbours. Genomic context is what separates the two,
because the enzyme families themselves are shared. Distances are measured in
genes, using prodigal's per-contig numbering, and only within the same trimmed
viral region.
"""
import csv, os
from collections import defaultdict, Counter

P = os.environ.get("PROJECT_ROOT", ".")
csv.field_size_limit(10_000_000)

panel = {r["pfam_name"]: r for r in
         csv.DictReader(open(f"{P}/inputs/pg_hydrolase_panel.tsv"), delimiter="\t")}
holin_fams = {n for n, r in panel.items() if r["role"] == "holin"}
assert holin_fams, "no holin families in the panel"

cand = list(csv.DictReader(open(f"{P}/results/endolysin_candidates_trimmed.tsv"),
                           delimiter="\t"))
trim = {r["trimmed_locus_id"]: r for r in
        csv.DictReader(open(f"{P}/results/consensus/trimmed_locus_map.tsv"),
                       delimiter="\t")}

by_genome = defaultdict(list)
for c in cand:
    by_genome[trim[c["trimmed_locus_id"]]["genome"]].append(c)

def gene_index(pid):
    try:
        return int(pid.rsplit("_", 1)[1])
    except (IndexError, ValueError):
        return None

rows = []
found = Counter()
for g, cs in by_genome.items():
    dom, faa = f"{P}/results/pfam/{g}.domtbl", f"{P}/results/proteins/{g}.faa"
    if not (os.path.exists(dom) and os.path.exists(faa)):
        continue
    holins = {}
    for line in open(dom):
        if line.startswith("#"):
            continue
        p = line.split()
        if len(p) >= 23 and p[3] in holin_fams:
            holins.setdefault(p[0], p[3])
    coords = {}
    if holins:
        for line in open(faa):
            if line.startswith(">"):
                q = line[1:].split(" # ")
                if q[0] in holins:
                    coords[q[0]] = (int(q[1]), int(q[2]))

    for c in cs:
        t = trim[c["trimmed_locus_id"]]
        lo, hi = int(t["start"]), int(t["end"])
        ci = gene_index(c["protein_id"])
        best = None
        for hp, fam in holins.items():
            hc = coords.get(hp)
            if hc is None:
                continue
            if not (lo <= (hc[0] + hc[1]) // 2 <= hi):
                continue                      # holin outside this viral region
            hi_idx = gene_index(hp)
            if ci is None or hi_idx is None:
                continue
            d = abs(hi_idx - ci)
            if best is None or d < best[0]:
                best = (d, hp, fam)
        if best is None:
            score, d, hp, fam = 0.0, "", "", ""
        else:
            d, hp, fam = best
            score = 2.0 if d <= 2 else 1.0 if d <= 5 else 0.5
        found[("cassette" if best else "none")] += 1
        rows.append({"protein_id": c["protein_id"],
                     "trimmed_locus_id": c["trimmed_locus_id"],
                     "score": c["score"], "catalytic_family": c["catalytic_family"],
                     "nearest_holin": hp, "holin_family": fam,
                     "gene_distance": d if best else "",
                     "lysis_context_score": score})

with open(f"{P}/results/lysis_context.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

n = len(rows)
withc = [r for r in rows if r["lysis_context_score"] > 0]
print(f"candidates scored           : {n:,}")
print(f"with a holin/spanin in locus: {len(withc):,}  ({100*len(withc)/n:.1f}%)")
b = Counter(r["lysis_context_score"] for r in rows)
for s in (2.0, 1.0, 0.5, 0.0):
    lab = {2.0: "adjacent (<=2 genes) +2", 1.0: "near (<=5 genes)     +1",
           0.5: "same locus, further  +0.5", 0.0: "no holin in locus     0"}[s]
    print(f"  {lab:26s} {b[s]:5,}  ({100*b[s]/n:5.1f}%)")
d = [r["gene_distance"] for r in withc]
d.sort()
print(f"\nmedian gene distance to holin: {d[len(d)//2]}")
print("holin families seen:", dict(Counter(r["holin_family"] for r in withc).most_common(6)))
top = sorted(rows, key=lambda r: -float(r["score"]))[:200]
print(f"\namong the current top 200: {sum(1 for r in top if r['lysis_context_score'] > 0)}"
      f" have cassette context")
print("by family (cassette rate):")
fam = defaultdict(lambda: [0, 0])
for r in rows:
    fam[r["catalytic_family"]][0] += 1
    fam[r["catalytic_family"]][1] += r["lysis_context_score"] > 0
for f, (t, w_) in sorted(fam.items(), key=lambda kv: -kv[1][0])[:8]:
    print(f"  {f:20s} {w_:4,}/{t:5,}  ({100*w_/t:5.1f}%)")
