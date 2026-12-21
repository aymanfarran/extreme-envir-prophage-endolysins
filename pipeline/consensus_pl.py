#!/usr/bin/env python3
"""Four-caller prophage consensus, then the endolysin intersection.

Two stages:

  1. Collect every caller's prophage interval into one coordinate space
     (genome, contig, start, end) and merge calls that reciprocally overlap by
     >= 50%. Tool support = how many distinct callers back a merged locus.
     VirSorter2 full-contig predictions are kept in the raw table but excluded
     from the consensus, because a call spanning an entire contig cannot be
     evaluated against a reciprocal-overlap criterion.

  2. Intersect the Pfam catalytic-domain hits with those loci. This is the step
     that separates phage endolysins from the host autolysins that make up most
     of the ~67k PG-hydrolase proteins in the habitat. Holin adjacency is
     recorded because an endolysin beside a holin is the strongest context
     evidence available without experiment.
"""
import csv
import glob
import os
import re
import sys
from collections import defaultdict

P = os.environ.get("PROJECT_ROOT", ".")
OUT = f"{P}/results/consensus_pl"
MIN_RECIP = 0.50


def panel_roles():
    with open(f"{P}/inputs/pg_hydrolase_panel.tsv") as fh:
        d = {r["pfam_name"]: r["role"] for r in csv.DictReader(fh, delimiter="\t")}
    if not d:
        sys.exit("panel empty")
    return d


# ---------------------------------------------------------------- callers
def from_genomad(acc):
    """geNomad provirus rows carry 'contig|provirus_a_b' plus a 'start-end' field."""
    out = []
    for f in glob.glob(f"{P}/results/genomad/{acc}/*_summary/*_virus_summary.tsv"):
        for r in csv.DictReader(open(f), delimiter="\t"):
            coords = (r.get("coordinates") or "NA").strip()
            seq = r["seq_name"]
            if coords in ("NA", ""):
                continue                      # whole-contig virus, no boundary
            m = re.match(r"^(\d+)-(\d+)$", coords)
            if not m:
                continue
            out.append((seq.split("|")[0], int(m.group(1)), int(m.group(2)), "genomad"))
    return out


def from_phispy(acc):
    f = f"{P}/results/phispy/{acc}/prophage_coordinates.tsv"
    out = []
    if not os.path.exists(f):
        return out
    for line in open(f):
        p = line.rstrip("\n").split("\t")
        if len(p) < 4:
            continue
        try:
            out.append((p[1], int(p[2]), int(p[3]), "phispy"))
        except ValueError:
            continue
    return out


def from_virsorter(acc):
    """final-viral-boundary.tsv gives per-provirus trim coordinates on the contig."""
    f = f"{P}/results/virsorter2_provirus/{acc}/final-viral-boundary.tsv"
    out, full = [], 0
    if not os.path.exists(f):
        return out, full
    for r in csv.DictReader(open(f), delimiter="\t"):
        seq = r.get("seqname") or ""
        try:
            s, e = int(r["trim_bp_start"]), int(r["trim_bp_end"])
            # full_bp_start/end describe the untrimmed contig extent; a trimmed
            # region covering ~all of it is a whole-contig call, not a provirus.
            fs, fe = int(r["full_bp_start"]), int(r["full_bp_end"])
            clen = fe - fs + 1
        except (KeyError, ValueError, TypeError):
            continue
        if clen > 0 and (e - s + 1) >= 0.95 * clen:
            full += 1                          # spans the contig: not consensus-eligible
            continue
        out.append((seq, s, e, "virsorter2"))
    return out, full


# ---------------------------------------------------------------- consensus
def reciprocal(a, b):
    ov = min(a[2], b[2]) - max(a[1], b[1]) + 1
    if ov <= 0:
        return 0.0
    la, lb = a[2] - a[1] + 1, b[2] - b[1] + 1
    return min(ov / la, ov / lb)


def merge(calls):
    """Single-linkage merge of calls that reciprocally overlap by >= MIN_RECIP."""
    by_contig = defaultdict(list)
    for c in calls:
        by_contig[c[0]].append(c)
    loci = []
    for contig, cs in by_contig.items():
        cs.sort(key=lambda x: x[1])
        used = [False] * len(cs)
        for i, c in enumerate(cs):
            if used[i]:
                continue
            grp, stack = [i], [i]
            used[i] = True
            while stack:
                j = stack.pop()
                for k in range(len(cs)):
                    if not used[k] and reciprocal(cs[j], cs[k]) >= MIN_RECIP:
                        used[k] = True
                        grp.append(k)
                        stack.append(k)
            members = [cs[g] for g in grp]
            loci.append({
                "contig": contig,
                "start": min(m[1] for m in members),
                "end": max(m[2] for m in members),
                "tools": sorted({m[3] for m in members}),
            })
    return loci


def main():
    os.makedirs(OUT, exist_ok=True)
    roles = panel_roles()
    # every genome that produced detection output, across all seven habitats
    accs = sorted({os.path.basename(d.rstrip("/"))
                   for d in glob.glob(f"{P}/results/genomad/*/")})

    loci_rows, n_full = [], 0
    for acc in accs:
        vs, full = from_virsorter(acc)
        n_full += full
        calls = from_genomad(acc) + from_phispy(acc) + vs
        if not calls:
            continue
        for i, L in enumerate(merge(calls), 1):
            loci_rows.append({
                "locus_id": f"{acc}_PP{i:03d}", "genome": acc, "contig": L["contig"],
                "start": L["start"], "end": L["end"], "length": L["end"] - L["start"] + 1,
                "n_tools": len(L["tools"]), "tools": ";".join(L["tools"]),
            })

    with open(f"{OUT}/prophage_loci.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(loci_rows[0]))
        w.writeheader()
        w.writerows(loci_rows)

    from collections import Counter
    sup = Counter(r["n_tools"] for r in loci_rows)
    print(f"genomes examined            : {len(accs):,}")
    print(f"prophage loci (>=1 caller)  : {len(loci_rows):,}")
    print(f"  in {len(set(r['genome'] for r in loci_rows)):,} genomes")
    for k in sorted(sup, reverse=True):
        print(f"  supported by {k} tool(s)     : {sup[k]:,}")
    print(f"VirSorter2 full-contig calls excluded: {n_full:,}")

    # ------------------------------------------------ endolysin intersection
    loci_by_genome = defaultdict(list)
    for r in loci_rows:
        loci_by_genome[r["genome"]].append(r)

    cand = []
    for acc, ls in loci_by_genome.items():
        faa = f"{P}/results/proteins/{acc}.faa"
        dom = f"{P}/results/pfam/{acc}.domtbl"
        if not (os.path.exists(faa) and os.path.exists(dom)):
            continue
        coords = {}
        for line in open(faa):
            if line.startswith(">"):
                p = line[1:].split("#")
                pid = p[0].strip()
                try:
                    coords[pid] = (pid.rsplit("_", 1)[0], int(p[1]), int(p[2]), int(p[3]))
                except (IndexError, ValueError):
                    pass
        hits = defaultdict(set)
        for line in open(dom):
            if line.startswith("#"):
                continue
            p = line.split()
            if len(p) > 3 and p[3] in roles:
                hits[p[0]].add(p[3])
        for pid, fams in hits.items():
            cat = sorted(f for f in fams if roles[f] == "catalytic")
            if not cat or pid not in coords:
                continue
            contig, s, e, strand = coords[pid]
            for L in ls:
                if L["contig"] == contig and s >= L["start"] and e <= L["end"]:
                    holin = sorted(f for f in fams if roles[f] == "holin")
                    bind = sorted(f for f in fams if roles[f] == "binding")
                    cand.append({
                        "protein_id": pid, "genome": acc, "locus_id": L["locus_id"],
                        "contig": contig, "start": s, "end": e, "strand": strand,
                        "catalytic": ";".join(cat), "binding": ";".join(bind) or "none",
                        "modular": "yes" if bind else "no",
                        "n_tools_locus": L["n_tools"], "holin_domain": ";".join(holin) or "none",
                    })
                    break

    with open(f"{OUT}/endolysin_candidates.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(cand[0]))
        w.writeheader()
        w.writerows(cand)

    fam = Counter(c["catalytic"] for c in cand)
    print(f"\nendolysin candidates inside prophage loci: {len(cand):,}")
    print(f"  modular (catalytic + binding)          : {sum(1 for c in cand if c['modular']=='yes'):,}")
    print(f"  in loci with >=2 caller support        : {sum(1 for c in cand if c['n_tools_locus']>=2):,}")
    print("  top catalytic families:")
    for k, v in fam.most_common(10):
        print(f"    {v:6,}  {k}")


if __name__ == "__main__":
    main()
