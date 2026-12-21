#!/usr/bin/env python3
"""Cut every prophage locus back to CheckV's viral boundary.

The consensus caller defines generous boundaries, so a locus often carries host
DNA at one or both ends. CheckV already computed where the viral region starts
and stops and wrote the trimmed sequences; this assembles them into the working
catalogue and records the new genome coordinates, so downstream steps see viral
sequence only.

  viruses.fna    - loci CheckV found no host in, kept whole
  proviruses.fna - the viral segment(s) cut out of the rest, one record each
"""
import csv, os, re

P = os.environ.get("PROJECT_ROOT", ".")
csv.field_size_limit(10_000_000)

loci = {r["locus_id"]: r for r in
        csv.DictReader(open(f"{P}/results/consensus_pl/prophage_loci.tsv"), delimiter="\t")}

def read_fasta(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, "".join(seq)
            name, seq = line[1:].rstrip("\n"), []
        else:
            seq.append(line.strip())
    if name:
        yield name, "".join(seq)

out_fa = open(f"{P}/results/consensus_pl/prophage_loci_trimmed.fna", "w")
rows, stats = [], {"whole": 0, "trimmed": 0, "orphan": 0, "dropped_short": 0}
MIN_LEN = 1500          # the minimum length the callers themselves were run at

def emit(new_id, parent, seq, off_start, off_end, kind):
    L = loci.get(parent)
    if L is None:
        stats["orphan"] += 1
        return
    if len(seq) < MIN_LEN:
        stats["dropped_short"] += 1
        return
    gs = int(L["start"]) + off_start - 1
    ge = int(L["start"]) + off_end - 1
    out_fa.write(f">{new_id}\n")
    for i in range(0, len(seq), 60):
        out_fa.write(seq[i:i+60] + "\n")
    rows.append({
        "trimmed_locus_id": new_id, "parent_locus_id": parent,
        "genome": L["genome"], "contig": L["contig"],
        "start": gs, "end": ge, "length": len(seq),
        "parent_start": L["start"], "parent_end": L["end"],
        "parent_length": L["length"], "trim_class": kind,
        "bp_removed": int(L["length"]) - len(seq),
    })
    stats[kind] += 1

for name, seq in read_fasta(f"{P}/results/checkv_pl/viruses.fna"):
    lid = name.split()[0]
    emit(lid, lid, seq, 1, len(seq), "whole")

for name, seq in read_fasta(f"{P}/results/checkv_pl/proviruses.fna"):
    parts = name.split()
    new_id = parts[0]
    parent = re.sub(r"_\d+$", "", new_id)
    m = re.match(r"(\d+)-(\d+)/", parts[1]) if len(parts) > 1 else None
    a, b = (int(m.group(1)), int(m.group(2))) if m else (1, len(seq))
    emit(new_id, parent, seq, a, b, "trimmed")

out_fa.close()
with open(f"{P}/results/consensus_pl/trimmed_locus_map.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

tot_before = sum(int(loci[r["parent_locus_id"]]["length"]) for r in rows)
tot_after = sum(r["length"] for r in rows)
print(f"input loci            : {len(loci):,}")
print(f"kept whole (no host)  : {stats['whole']:,}")
print(f"trimmed to viral      : {stats['trimmed']:,}")
print(f"dropped (< {MIN_LEN} bp) : {stats['dropped_short']:,}")
print(f"no parent in table    : {stats['orphan']:,}")
print(f"trimmed catalogue     : {len(rows):,} sequences")
print(f"\nbp before {tot_before:,}  ->  after {tot_after:,}  "
      f"({100*(tot_before-tot_after)/tot_before:.1f}% host sequence removed)")
tr = [r for r in rows if r["trim_class"] == "trimmed"]
if tr:
    rem = sorted(r["bp_removed"] for r in tr)
    print(f"among trimmed loci: median {rem[len(rem)//2]:,} bp removed, "
          f"max {rem[-1]:,} bp")
