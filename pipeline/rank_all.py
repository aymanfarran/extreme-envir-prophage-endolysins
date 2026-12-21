#!/usr/bin/env python3
"""Composite prioritisation of the endolysin candidates.

Same weighting as before, with one change: the flat holin-present bonus is
replaced by the graded lysis-cassette score, because distance to the holin is
what distinguishes a phage lysis gene from a host autolysin that happens to sit
in the same region.
"""
import csv, os
from collections import Counter, defaultdict

P = os.environ.get("PROJECT_ROOT", ".")
csv.field_size_limit(10_000_000)

cand = list(csv.DictReader(open(f"{P}/results/candidates_all.tsv"), delimiter="\t"))

# tool support of the parent locus
n_tools = {}
for f in (f"{P}/results/consensus/prophage_loci.tsv",
          f"{P}/results/consensus_pl/prophage_loci.tsv"):
    if os.path.exists(f):
        for r in csv.DictReader(open(f), delimiter="\t"):
            n_tools[r["locus_id"]] = int(r["n_tools"])
parent = {r["trimmed_locus_id"]: r["parent_locus_id"] for r in
          csv.DictReader(open(f"{P}/results/consensus/trimmed_locus_map_all.tsv"),
                         delimiter="\t")}

# best protein-level identity to any known viral protein
best_id = {}
for ref in ("refseq_viral", "inphared"):
    f = f"{P}/results/endolysin_all/dmnd_{ref}.tsv"
    if not os.path.exists(f):
        continue
    for line in open(f):
        p = line.rstrip("\n").split("\t")
        if len(p) < 7:
            continue
        q, pid_, qcov = p[0], float(p[2]), float(p[6])
        if qcov < 50:                      # a fragmentary hit is not identity
            continue
        if q not in best_id or pid_ > best_id[q][0]:
            best_id[q] = (pid_, p[1], qcov)

verdict = {r["protein_id"]: r["verdict"] for r in
           csv.DictReader(open(f"{P}/results/catalytic_all/catalytic_integrity.tsv"),
                          delimiter="\t")}

# best structural match
best_pdb = {}
f = f"{P}/results/structure_all/hits.tsv"
if os.path.exists(f):
    for line in open(f):
        p = line.rstrip("\n").split("\t")
        if len(p) < 8:
            continue
        q, tgt, ev = p[0], p[1], float(p[4])
        if q not in best_pdb or ev < best_pdb[q][1]:
            best_pdb[q] = (tgt, ev)

checkv = {}
f = f"{P}/results/checkv_all/quality_summary.tsv"
if os.path.exists(f):
    checkv = {r["contig_id"]: r["checkv_quality"]
              for r in csv.DictReader(open(f), delimiter="\t")}

rows = []
for c in cand:
    pid = c["protein_id"]
    s, why = 0.0, []

    hit = best_id.get(pid)
    if hit is None:
        s += 2.5; why.append("no_viral_protein_match+2.5")
        ident = ""
    else:
        ident = round(hit[0], 1)
        if hit[0] < 40:
            s += 2.0; why.append("identity<40%+2")
        elif hit[0] < 60:
            s += 1.0; why.append("identity<60%+1")

    if c["modular"] == "yes":
        s += 2.0; why.append("modular+2")

    ctx = float(c["lysis_context_score"])
    if ctx:
        s += ctx; why.append(f"lysis_cassette+{ctx:g}")

    nt = n_tools.get(parent.get(c["trimmed_locus_id"], ""), 1)
    if nt >= 2:
        s += 1.0; why.append("multi_caller+1")

    v = verdict.get(pid, "NA")
    if v == "INTACT":
        s += 2.0; why.append("catalytic_intact+2")
    elif v == "PARTIAL":
        s += 0.5; why.append("catalytic_partial+0.5")
    elif v == "DEGRADED":
        s -= 2.0; why.append("catalytic_degraded-2")

    L = int(c["length_aa"] or 0)
    if 200 <= L <= 450:
        s += 1.0; why.append("size_expressible+1")
    elif L > 800:
        s -= 2.0; why.append("size_large-2")

    pdb = best_pdb.get(pid)
    if pdb is None:
        s += 1.5; why.append("no_pdb_match+1.5")

    rows.append({
        "protein_id": pid, "score": round(s, 2),
        "catalytic_family": c["catalytic_families"], "architecture": c["architecture"],
        "modular": c["modular"], "length_aa": L,
        "identity_to_known_pct": ident,
        "catalytic_verdict": v,
        "lysis_context_score": c["lysis_context_score"],
        "holin_family": c["holin_family"], "holin_gene_distance": c["holin_gene_distance"],
        "best_pdb": pdb[0] if pdb else "", "pdb_evalue": f"{pdb[1]:.1e}" if pdb else "",
        "trimmed_locus_id": c["trimmed_locus_id"], "genome": c["genome"],
        "genome_type": c["genome_type"], "habitat": c["habitat"],
        "host_phylum": c["host_phylum"], "n_tools_locus": nt,
        "checkv_quality": checkv.get(c["trimmed_locus_id"], "NA"),
        "score_breakdown": ";".join(why),
    })

rows.sort(key=lambda r: -r["score"])
with open(f"{P}/results/endolysin_ranking_all.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

n = len(rows)
sc = [r["score"] for r in rows]
print(f"ranked: {n:,}    max {max(sc)}  median {sorted(sc)[n//2]}  min {min(sc)}")
for t in (8, 7, 6):
    print(f"  score >= {t}: {sum(1 for x in sc if x >= t):,}")
print(f"\nno viral protein match : {sum(1 for r in rows if r['identity_to_known_pct']=='' ):,}")
print(f"no PDB match           : {sum(1 for r in rows if not r['best_pdb']):,}")
print(f"catalytic intact       : {sum(1 for r in rows if r['catalytic_verdict']=='INTACT'):,}")
print(f"Pink Lake candidates   : {sum(1 for r in rows if r['genome'].startswith('PL')):,}"
      f"   best score {max([r['score'] for r in rows if r['genome'].startswith('PL')], default=0)}")

print("\ntop 12:")
for r in rows[:12]:
    print(f"  {r['protein_id']:26s} {r['score']:5}  {r['catalytic_family']:18s} "
          f"{r['catalytic_verdict']:8s} {r['habitat']}")
top = rows[:200]
print("\ntop-200 families:", dict(Counter(r["catalytic_family"] for r in top).most_common(6)))
print("top-200 habitats:", dict(Counter(r["habitat"] for r in top).most_common()))
print("top-200 with cassette:",
      sum(1 for r in top if float(r["lysis_context_score"]) > 0))
