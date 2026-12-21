#!/usr/bin/env python3
"""Derive the endolysin candidate set from the trimmed catalogue.

Built fresh rather than filtered from the earlier list, so the Pink Lake
proteins pass through exactly the same rules as the public ones. A candidate is
a protein carrying at least one catalytic peptidoglycan-hydrolase domain from
the curated panel whose midpoint lies inside a trimmed viral region. Cell-wall
binding domains and lysis-cassette context are recorded in the same pass.
"""
import csv, os
from collections import defaultdict, Counter

P = os.environ.get("PROJECT_ROOT", ".")
csv.field_size_limit(10_000_000)

panel = {r["pfam_name"]: r["role"] for r in
         csv.DictReader(open(f"{P}/inputs/pg_hydrolase_panel.tsv"), delimiter="\t")}
assert panel, "panel is empty"
CAT = {n for n, r in panel.items() if r == "catalytic"}
BND = {n for n, r in panel.items() if r == "binding"}
HOL = {n for n, r in panel.items() if r == "holin"}

meta = {r["Genome"]: r for r in
        csv.DictReader(open(f"{P}/inputs/genome_meta_all.tsv"), delimiter="\t")}

loci_by_genome = defaultdict(list)
for r in csv.DictReader(open(f"{P}/results/consensus/trimmed_locus_map_all.tsv"),
                        delimiter="\t"):
    loci_by_genome[r["genome"]].append(
        (r["contig"], int(r["start"]), int(r["end"]), r["trimmed_locus_id"],
         r["trim_class"]))

def gene_index(pid):
    try:
        return int(pid.rsplit("_", 1)[1])
    except (IndexError, ValueError):
        return None

rows, seqs = [], []
stat = Counter()
for g, loci in loci_by_genome.items():
    dom, faa = f"{P}/results/pfam/{g}.domtbl", f"{P}/results/proteins/{g}.faa"
    if not (os.path.exists(dom) and os.path.exists(faa)):
        stat["genome_missing_scan"] += 1
        continue
    hits = defaultdict(set)
    for line in open(dom):
        if line.startswith("#"):
            continue
        p = line.split()
        if len(p) >= 23 and p[3] in panel:
            hits[p[0]].add(p[3])
    if not hits:
        continue

    coords, seq_of, name, buf = {}, {}, None, []
    for line in open(faa):
        if line.startswith(">"):
            if name:
                seq_of[name] = "".join(buf)
            q = line[1:].split(" # ")
            name, buf = q[0], []
            if name in hits:
                coords[name] = (int(q[1]), int(q[2]))
        else:
            buf.append(line.strip())
    if name:
        seq_of[name] = "".join(buf)

    # index holins by the locus they fall in, for the cassette test
    holin_in_locus = defaultdict(list)
    for pid, doms in hits.items():
        if not (doms & HOL) or pid not in coords:
            continue
        mid = sum(coords[pid]) // 2
        pcontig = pid.rsplit("_", 1)[0]
        for c, a, b, lid, _ in loci:
            if c == pcontig and a <= mid <= b:
                holin_in_locus[lid].append((gene_index(pid), pid,
                                            sorted(doms & HOL)[0]))
                break

    for pid, doms in hits.items():
        cat = sorted(doms & CAT)
        if not cat or pid not in coords:
            continue
        mid = sum(coords[pid]) // 2
        pcontig = pid.rsplit("_", 1)[0]
        loc = next(((lid, tc) for c, a, b, lid, tc in loci
                    if c == pcontig and a <= mid <= b), None)
        if loc is None:
            stat["outside_viral_region"] += 1
            continue
        lid, tclass = loc
        bnd = sorted(doms & BND)
        gi = gene_index(pid)
        near = [(abs(hi - gi), hp, hf) for hi, hp, hf in holin_in_locus.get(lid, [])
                if hi is not None and gi is not None]
        near.sort()
        if near:
            d, hp, hf = near[0]
            ctx = 2.0 if d <= 2 else 1.0 if d <= 5 else 0.5
        else:
            d, hp, hf, ctx = "", "", "", 0.0
        m = meta.get(g, {})
        uid = f"{g}__{pid}"
        rows.append({
            "protein_id": uid, "protein_local_id": pid, "trimmed_locus_id": lid, "genome": g,
            "trim_class": tclass, "length_aa": len(seq_of.get(pid, "")),
            "catalytic_families": ";".join(cat), "binding_families": ";".join(bnd) or "-",
            "modular": "yes" if bnd else "no",
            "architecture": "+".join(cat + bnd),
            "nearest_holin": hp, "holin_family": hf, "holin_gene_distance": d,
            "lysis_context_score": ctx,
            "habitat": m.get("Env_type", "NA"), "genome_type": m.get("Genome type", "NA"),
            "host_phylum": m.get("Phylum", "NA"),
        })
        seqs.append((uid, seq_of.get(pid, "")))
        stat["kept"] += 1

with open(f"{P}/results/candidates_all.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
with open(f"{P}/results/candidates_all.faa", "w") as fh:
    for pid, s in seqs:
        fh.write(f">{pid}\n")
        for i in range(0, len(s), 60):
            fh.write(s[i:i+60] + "\n")

n = len(rows)
assert len({r["protein_id"] for r in rows}) == len(rows), "ids still not unique"
print(f"candidates            : {n:,}")
print(f"  modular             : {sum(1 for r in rows if r['modular']=='yes'):,}")
print(f"  with cassette context: {sum(1 for r in rows if r['lysis_context_score']>0):,}"
      f"  ({100*sum(1 for r in rows if r['lysis_context_score']>0)/n:.1f}%)")
print(f"  Pink Lake           : {sum(1 for r in rows if r['genome'].startswith('PL')):,}")
print(f"  dropped outside region: {stat['outside_viral_region']:,}")
print("\ntop families:")
for f, c in Counter(r["catalytic_families"] for r in rows).most_common(8):
    print(f"  {c:6,}  {f}")
print("\nby habitat:", dict(Counter(r["habitat"] for r in rows).most_common()))
