#!/usr/bin/env python3
"""Assemble the per-locus table for the merged, trimmed catalogue."""
import csv, os
from collections import Counter

P = os.environ.get("PROJECT_ROOT", ".")
csv.field_size_limit(10_000_000)

trim = list(csv.DictReader(open(f"{P}/results/consensus/trimmed_locus_map_all.tsv"),
                           delimiter="\t"))
meta = {r["Genome"]: r for r in
        csv.DictReader(open(f"{P}/inputs/genome_meta_all.tsv"), delimiter="\t")}

tools = {}
for f in (f"{P}/results/consensus/prophage_loci.tsv",
          f"{P}/results/consensus_pl/prophage_loci.tsv"):
    if os.path.exists(f):
        for r in csv.DictReader(open(f), delimiter="\t"):
            tools[r["locus_id"]] = (r["n_tools"], r["tools"])

votu, rep_of = {}, {}
for line in open(f"{P}/results/votu_all/clusters.tsv"):
    rep, members = line.rstrip("\n").split("\t")[:2]
    for m in members.split(","):
        votu[m] = rep
    rep_of[rep] = True

# MIUViG species match against each viral reference set
matched = {}
for name in ("refseq_viral", "inphared"):
    f = f"{P}/results/novelty_all/ani_{name}.tsv"
    s = set()
    if os.path.exists(f):
        for r in csv.DictReader(open(f), delimiter="\t"):
            if r["qname"] != r["tname"] and float(r["pid"]) >= 95 and float(r["tcov"]) >= 85:
                s.add(r["qname"])
    matched[name] = s

checkv = {}
f = f"{P}/results/checkv_all/quality_summary.tsv"
if os.path.exists(f):
    checkv = {r["contig_id"]: r for r in csv.DictReader(open(f), delimiter="\t")}
else:
    print("WARNING: merged CheckV not available; quality columns will be NA")

gc = {}
name, g, n = None, 0, 0
for line in open(f"{P}/results/consensus/prophage_loci_trimmed_all.fna"):
    if line.startswith(">"):
        if name and n:
            gc[name] = round(100 * g / n, 2)
        name, g, n = line[1:].split()[0], 0, 0
    else:
        s = line.strip().upper()
        g += s.count("G") + s.count("C")
        n += len(s)
if name and n:
    gc[name] = round(100 * g / n, 2)

rows = []
for t in trim:
    lid, parent, gm = t["trimmed_locus_id"], t["parent_locus_id"], t["genome"]
    m, c = meta.get(gm, {}), checkv.get(lid, {})
    v = votu.get(lid, "")
    nt, tl = tools.get(parent, ("NA", "NA"))
    rows.append({
        "locus_id": lid, "parent_locus_id": parent, "genome": gm,
        "votu_id": v, "is_votu_rep": "yes" if lid in rep_of else "no",
        "habitat": m.get("Env_type", "NA"), "habitat_sub": m.get("Env_type_sub", "NA"),
        "genome_type": m.get("Genome type", "NA"),
        "genome_quality": m.get("Genome quality", "NA"),
        "host_phylum": m.get("Phylum", "NA"), "host_class": m.get("Class", "NA"),
        "contig": t["contig"], "start": t["start"], "end": t["end"],
        "length": t["length"], "gc_percent": gc.get(lid, "NA"),
        "trim_class": t["trim_class"], "bp_removed": t["bp_removed"],
        "n_tools": nt, "tools": tl,
        "checkv_quality": c.get("checkv_quality", "NA"),
        "completeness": c.get("completeness", "NA"),
        "contamination": c.get("contamination", "NA"),
        "gene_count": c.get("gene_count", "NA"),
        "viral_genes": c.get("viral_genes", "NA"),
        "host_genes": c.get("host_genes", "NA"),
        "novel_vs_refseq": "no" if v in matched["refseq_viral"] else "yes",
        "novel_vs_inphared": "no" if v in matched["inphared"] else "yes",
        "novel_vs_all": "no" if (v in matched["refseq_viral"] or
                                 v in matched["inphared"]) else "yes",
    })

with open(f"{P}/results/master_locus_table_all.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

print(f"loci        : {len(rows):,}")
print(f"genomes     : {len({r['genome'] for r in rows}):,}")
print(f"vOTUs       : {sum(1 for r in rows if r['is_votu_rep']=='yes'):,}")
print(f"Pink Lake   : {sum(1 for r in rows if r['genome'].startswith('PL')):,}")
print("habitats    :", dict(Counter(r["habitat"] for r in rows).most_common()))
print("checkv      :", dict(Counter(r["checkv_quality"] for r in rows).most_common()))
