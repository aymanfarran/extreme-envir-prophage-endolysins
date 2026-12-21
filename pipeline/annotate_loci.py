#!/usr/bin/env python3
"""Build the master locus table: consensus + CheckV + GC + host taxonomy + habitat.

This is the table every Fig. 1 panel reads from, so everything a panel needs is
resolved once here rather than re-joined per figure.
"""
import csv
import os
from collections import Counter, defaultdict

P = os.environ.get("PROJECT_ROOT", ".")
R = f"{P}/results"


def gc_fraction(seq):
    s = seq.upper()
    at_gc = sum(s.count(b) for b in "ATGC")
    return round(100 * (s.count("G") + s.count("C")) / at_gc, 2) if at_gc else ""


# GC per locus, straight from the extracted sequences
gc, name, buf = {}, None, []
for line in open(f"{R}/consensus/prophage_loci.fna"):
    if line.startswith(">"):
        if name:
            gc[name] = gc_fraction("".join(buf))
        name, buf = line[1:].split()[0], []
    else:
        buf.append(line.strip())
if name:
    gc[name] = gc_fraction("".join(buf))

meta = {r["Genome"]: r for r in csv.DictReader(open(f"{P}/inputs/eemc_genome_meta.tsv"), delimiter="\t")}
checkv = {r["contig_id"]: r for r in csv.DictReader(open(f"{R}/checkv/quality_summary.tsv"), delimiter="\t")}
votu_of = {}
for r in csv.DictReader(open(f"{R}/votu/votu_table.tsv"), delimiter="\t"):
    for m in r["members"].split(","):
        votu_of[m] = r["votu_id"]

# novelty is a property of the vOTU representative
novel = {}
for ref in ("refseq_viral", "inphared"):
    f = f"{R}/novelty/ani_{ref}.tsv"
    if not os.path.exists(f):
        continue
    for r in csv.DictReader(open(f), delimiter="\t"):
        if r["qname"] != r["tname"] and float(r["pid"]) >= 95 and float(r["tcov"]) >= 85:
            novel.setdefault(r["qname"], set()).add(ref)

rows = []
for r in csv.DictReader(open(f"{R}/consensus/prophage_loci.tsv"), delimiter="\t"):
    lid, g = r["locus_id"], r["genome"]
    m, c = meta.get(g, {}), checkv.get(lid, {})
    rep = votu_of.get(lid, "")
    matched = novel.get(rep, set())
    rows.append({
        "locus_id": lid, "genome": g, "votu_id": rep,
        "is_votu_rep": "yes" if rep == lid else "no",
        "habitat": m.get("Env_type", ""), "habitat_sub": m.get("Env_type_sub", ""),
        "genome_type": m.get("Genome type", ""),
        "host_phylum": m.get("Phylum", ""), "host_class": m.get("Class", ""),
        "host_genus": m.get("Genus", ""), "host_species": m.get("Species", ""),
        "contig": r["contig"], "start": r["start"], "end": r["end"],
        "length": r["length"], "gc_percent": gc.get(lid, ""),
        "n_tools": r["n_tools"], "tools": r["tools"],
        "checkv_quality": c.get("checkv_quality", "NA"),
        "completeness": c.get("completeness", "NA"),
        "contamination": c.get("contamination", "NA"),
        "gene_count": c.get("gene_count", "NA"),
        "viral_genes": c.get("viral_genes", "NA"),
        "host_genes": c.get("host_genes", "NA"),
        "novel_vs_refseq": "no" if "refseq_viral" in matched else "yes",
        "novel_vs_inphared": "no" if "inphared" in matched else "yes",
        "novel_vs_all": "no" if matched else "yes",
    })

with open(f"{R}/master_locus_table.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)

print(f"loci annotated: {len(rows):,}")
print(f"  with habitat : {sum(1 for r in rows if r['habitat']):,}")
print(f"  with host phylum: {sum(1 for r in rows if r['host_phylum']):,}")
print("\nloci per habitat:")
for k, v in Counter(r["habitat"] for r in rows if r["habitat"]).most_common():
    g = len({r['genome'] for r in rows if r['habitat'] == k})
    print(f"  {v:6,}  {k}  (in {g:,} genomes)")
print("\ntop host phyla:")
for k, v in Counter(r["host_phylum"] for r in rows if r["host_phylum"]).most_common(10):
    print(f"  {v:6,}  {k}")
gcv = [float(r["gc_percent"]) for r in rows if r["gc_percent"] != ""]
print(f"\nGC%: median {sorted(gcv)[len(gcv)//2]:.1f}  range {min(gcv):.1f}-{max(gcv):.1f}")
