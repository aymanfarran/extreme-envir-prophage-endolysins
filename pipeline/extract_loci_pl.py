#!/usr/bin/env python3
"""Slice each consensus prophage locus out of its source genome for CheckV."""
import csv
import glob
import os
from collections import defaultdict

P = os.environ.get("PROJECT_ROOT", ".")
loci = list(csv.DictReader(open(f"{P}/results/consensus_pl/prophage_loci.tsv"), delimiter="\t"))

by_genome = defaultdict(list)
for r in loci:
    by_genome[r["genome"]].append(r)


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


out = open(f"{P}/results/consensus_pl/prophage_loci.fna", "w")
written = missing_contig = missing_file = 0
for genome, rows in by_genome.items():
    path = None
    for cand in [f"{P}/genomes_pl/{genome}.fna", f"{P}/genomes/{genome}.fna", f"{P}/genomes_mag/{genome}.fna"] + \
                glob.glob(f"{P}/genomes_hq/*/{genome}.fna"):
        if os.path.exists(cand):
            path = cand
            break
    if path is None:
        missing_file += len(rows)
        continue
    seqs = read_fasta(path)
    for r in rows:
        c = seqs.get(r["contig"])
        if c is None:
            missing_contig += 1
            continue
        s, e = int(r["start"]), int(r["end"])
        sub = c[max(s - 1, 0):e]          # table is 1-based inclusive
        if len(sub) < 200:                # CheckV rejects very short input
            continue
        out.write(f">{r['locus_id']}\n{sub}\n")
        written += 1
out.close()
print(f"loci in table   : {len(loci):,}")
print(f"sequences written: {written:,}")
if missing_contig:
    print(f"  contig not found in genome: {missing_contig}")
if missing_file:
    print(f"  genome file missing       : {missing_file}")
