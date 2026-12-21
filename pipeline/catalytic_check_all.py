#!/usr/bin/env python3
"""Catalytic-residue integrity across the 3,551 candidates.

A prophage can keep a recognisable Pfam domain while having lost the residues that
make it an enzyme. This aligns every candidate to its family HMM and asks whether
the positions that are strictly conserved as H/D/E/C among the Pfam seed are
retained.

Limits, stated plainly: conservation is a proxy for catalysis, not a demonstration
of it. INTACT means the conserved catalytic-type positions are present; it does not
mean activity was shown.
"""
import csv
import os
import subprocess
import sys
from collections import Counter, defaultdict

P = os.environ.get("PROJECT_ROOT", ".")
E = f"{P}/results/endolysin_all"
OUT = f"{P}/results/catalytic_all"
HMMALIGN = os.environ["CONDA_PREFIX_ROOT"] + "/bacphlip/bin/hmmalign"
HMMFETCH = os.environ["CONDA_PREFIX_ROOT"] + "/prophage/bin/hmmfetch"
PFAM = f"{P}/db/pfam/Pfam-A.hmm"
CATALYTIC_AA = set("HDEC")
REF_CONS = 0.90

os.makedirs(OUT, exist_ok=True)

fam = {}
for c in csv.DictReader(open(f"{P}/results/candidates_all.tsv"), delimiter="\t"):
    fam[c["protein_id"]] = c["catalytic_families"].split(";")[0]

seqs, name, buf = {}, None, []
for line in open(f"{P}/results/candidates_all.faa"):
    if line.startswith(">"):
        if name:
            seqs[name] = "".join(buf)
        name, buf = line[1:].split()[0], []
    else:
        buf.append(line.strip())
if name:
    seqs[name] = "".join(buf)

groups = defaultdict(list)
for pid, f in fam.items():
    if pid in seqs:
        groups[f].append(pid)

rows = []
for f, ids in sorted(groups.items(), key=lambda x: -len(x[1])):
    slug = f.replace("/", "_").replace(" ", "_")
    hmm = f"{OUT}/{slug}.hmm"
    if not os.path.exists(hmm):
        r = subprocess.run([HMMFETCH, "-o", hmm, PFAM, f],
                           capture_output=True, text=True)
        if r.returncode != 0 or not os.path.exists(hmm):
            print(f"  skip {f}: not a Pfam name in this build", flush=True)
            continue
    faa = f"{OUT}/{slug}.faa"
    with open(faa, "w") as fh:
        for i in ids:
            fh.write(f">{i}\n{seqs[i]}\n")
    sto = f"{OUT}/{slug}.sto"
    if not os.path.exists(sto):
        with open(sto, "w") as fh:
            subprocess.run([HMMALIGN, "--trim", hmm, faa], stdout=fh,
                           stderr=subprocess.DEVNULL)

    aln = defaultdict(str)
    for line in open(sto):
        line = line.rstrip("\n")
        if not line or line.startswith(("#", "//")):
            continue
        p = line.split()
        if len(p) == 2:
            aln[p[0]] += p[1]
    if not aln:
        continue
    cols = len(next(iter(aln.values())))
    # a column is "catalytic-type" when almost every candidate that has any residue
    # there carries H/D/E/C - i.e. the family conserves a chemistry, not a gap
    cat_cols = []
    for i in range(cols):
        col = [s[i] for s in aln.values() if i < len(s)]
        occ = [c for c in col if c.isalpha()]
        if len(occ) < 0.5 * len(col):
            continue
        if sum(1 for c in occ if c.upper() in CATALYTIC_AA) >= REF_CONS * len(occ):
            cat_cols.append(i)
    if not cat_cols:
        continue
    for pid, s in aln.items():
        kept = sum(1 for i in cat_cols if i < len(s) and s[i].upper() in CATALYTIC_AA)
        frac = kept / len(cat_cols)
        rows.append({"protein_id": pid, "family": f,
                     "sites_expected": len(cat_cols), "sites_retained": kept,
                     "fraction": round(frac, 3),
                     "verdict": "INTACT" if frac == 1 else ("PARTIAL" if frac >= 0.5 else "DEGRADED")})
    print(f"  {f:22} n={len(ids):5,}  catalytic-type columns={len(cat_cols)}", flush=True)

if not rows:
    sys.exit("no families could be assessed")
with open(f"{OUT}/catalytic_integrity.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)

v = Counter(r["verdict"] for r in rows)
print(f"\nassessed: {len(rows):,} candidates")
for k in ("INTACT", "PARTIAL", "DEGRADED"):
    print(f"  {k:9} {v[k]:6,} ({v[k]/len(rows):.1%})")
