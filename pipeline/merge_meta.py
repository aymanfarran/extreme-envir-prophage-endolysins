#!/usr/bin/env python3
import os
"""Unify genome metadata across every genome that entered the Pfam scan.

The 7-habitat table covers high-quality genomes only; the hypersaline manifest
additionally carries the medium-quality MAGs that gave Tier B its extra depth.
Both share a column prefix, so the merge is a straight field pick.
"""
import csv

P = os.environ.get("PROJECT_ROOT", ".")
COLS = ["Genome", "Genome type", "Genome quality", "Env_type", "Env_type_sub",
        "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species",
        "Genome length (bp)", "GC content (%)", "Completeness (%)",
        "Contamination (%)"]

rows = {}
src = {}
for f, tag in [(f"{P}/inputs/eemc_genome_meta.tsv", "7habitat_hq"),
               (f"{P}/inputs/hypersaline_manifest.tsv", "hypersaline_manifest")]:
    for r in csv.DictReader(open(f), delimiter="\t"):
        g = r["Genome"]
        if g in rows:                       # 7-habitat table wins on overlap
            continue
        rows[g] = [r.get(c, "NA") for c in COLS]
        src[g] = tag

with open(f"{P}/inputs/genome_meta_all.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(COLS + ["meta_source"])
    for g in sorted(rows):
        w.writerow(rows[g] + [src[g]])

from collections import Counter
print(f"genomes: {len(rows):,}")
print("by source :", dict(Counter(src.values())))
print("by quality:", dict(Counter(r[2] for r in rows.values())))
print("by habitat:", dict(Counter(r[3] for r in rows.values())))
