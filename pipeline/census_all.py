#!/usr/bin/env python3
"""Tier-B census of peptidoglycan-hydrolase domains across every scanned genome.

Writes three persistent tables so the Fig. 3 panels are reproducible from disk
rather than from terminal output:
  domain_census_family.tsv   one row per panel family (totals + prevalence)
  domain_census_genome.tsv   one row per genome (metadata + per-family counts)
  domain_census_protein.tsv  one row per protein carrying a catalytic domain
"""
import csv
import glob
import os
from collections import Counter, defaultdict

P = os.environ.get("PROJECT_ROOT", ".")
PANEL = f"{P}/inputs/pg_hydrolase_panel.tsv"
META = f"{P}/inputs/genome_meta_all.tsv"

panel = {r["pfam_name"]: r for r in csv.DictReader(open(PANEL), delimiter="\t")}
if not panel:
    raise SystemExit(f"panel is empty: {PANEL}")
catalytic = [n for n, r in panel.items() if r["role"] == "catalytic"]
binding = [n for n, r in panel.items() if r["role"] == "binding"]
holin = [n for n, r in panel.items() if r["role"] == "holin"]

meta = {r["Genome"]: r for r in csv.DictReader(open(META), delimiter="\t")}
if not meta:
    raise SystemExit(f"metadata is empty: {META}")

files = sorted(glob.glob(f"{P}/results/pfam/*.domtbl"))
if not files:
    raise SystemExit("no .domtbl files found")

fam_hits = Counter()
fam_prots = defaultdict(set)
fam_genomes = defaultdict(set)
per_genome_fam = defaultdict(Counter)
prot_dom = defaultdict(lambda: defaultdict(list))   # genome -> protein -> [(name, evalue)]
scanned = []
no_meta = []

for f in files:
    g = os.path.basename(f)[:-len(".domtbl")]
    scanned.append(g)
    if g not in meta:
        no_meta.append(g)
    for line in open(f):
        if line.startswith("#"):
            continue
        p = line.split()
        if len(p) < 23:
            continue
        prot, name = p[0], p[3]
        if name not in panel:
            continue
        try:
            ev = float(p[6])
        except ValueError:
            ev = 1.0
        fam_hits[name] += 1
        fam_prots[name].add((g, prot))
        fam_genomes[name].add(g)
        per_genome_fam[g][name] += 1
        prot_dom[g][prot].append((name, ev))

n_scanned = len(scanned)
print(f"domtbl files parsed : {n_scanned:,}")
print(f"panel families      : {len(panel)} ({len(catalytic)} catalytic, "
      f"{len(binding)} binding, {len(holin)} holin)")
print(f"genomes with metadata: {n_scanned - len(no_meta):,}  "
      f"(no metadata: {len(no_meta):,})")

hq = {g for g in scanned if meta.get(g, {}).get("Genome quality") == "High_quality"}
fam_genomes_hq = {n: (fam_genomes[n] & hq) for n in panel}

# ---- family-level table -------------------------------------------------
with open(f"{P}/results/domain_census_family.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["pfam_acc", "pfam_name", "role", "family_label",
                "n_hits", "n_proteins", "n_genomes", "genome_prevalence_pct",
                "n_genomes_hq", "genome_prevalence_hq_pct"])
    for name, row in sorted(panel.items(),
                            key=lambda kv: -fam_hits[kv[0]]):
        w.writerow([row["pfam_acc"], name, row["role"], row["family_label"],
                    fam_hits[name], len(fam_prots[name]), len(fam_genomes[name]),
                    f"{100 * len(fam_genomes[name]) / n_scanned:.2f}",
                    len(fam_genomes_hq[name]),
                    f"{100 * len(fam_genomes_hq[name]) / len(hq):.2f}"])

# ---- protein-level table ------------------------------------------------
MCOLS = ["Genome type", "Env_type", "Env_type_sub", "Phylum", "Class"]
n_modular = 0
n_prot_cat = 0
arch_count = Counter()
with open(f"{P}/results/domain_census_protein.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["genome", "protein", "habitat", "habitat_sub", "genome_type",
                "genome_quality", "phylum", "catalytic_domains", "binding_domains",
                "holin_domains", "modular", "architecture", "best_evalue"])
    for g, prots in prot_dom.items():
        m = meta.get(g, {})
        for prot, doms in prots.items():
            cat = sorted({n for n, _ in doms if panel[n]["role"] == "catalytic"})
            if not cat:
                continue
            n_prot_cat += 1
            bnd = sorted({n for n, _ in doms if panel[n]["role"] == "binding"})
            hol = sorted({n for n, _ in doms if panel[n]["role"] == "holin"})
            mod = bool(bnd)
            n_modular += mod
            arch = "+".join(cat + bnd)
            arch_count[arch] += 1
            w.writerow([g, prot, m.get("Env_type", "NA"), m.get("Env_type_sub", "NA"),
                        m.get("Genome type", "NA"), m.get("Genome quality", "NA"),
                        m.get("Phylum", "NA"),
                        ";".join(cat), ";".join(bnd) or "-", ";".join(hol) or "-",
                        "yes" if mod else "no", arch,
                        f"{min(e for _, e in doms):.2e}"])

# ---- genome-level table -------------------------------------------------
fam_order = [n for n, _ in sorted(panel.items(),
                                  key=lambda kv: (kv[1]["role"], kv[0]))]
genomes_with_cat = 0
per_genome_n = []
with open(f"{P}/results/domain_census_genome.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["genome", "genome_type", "genome_quality", "habitat", "habitat_sub",
                "phylum", "class", "genome_length_bp", "gc_percent",
                "completeness", "contamination",
                "n_catalytic_proteins", "n_modular_proteins", "n_catalytic_domains"]
               + fam_order)
    for g in sorted(scanned):
        m = meta.get(g, {})
        prots = prot_dom.get(g, {})
        ncat = sum(1 for doms in prots.values()
                   if any(panel[n]["role"] == "catalytic" for n, _ in doms))
        nmod = sum(1 for doms in prots.values()
                   if any(panel[n]["role"] == "catalytic" for n, _ in doms)
                   and any(panel[n]["role"] == "binding" for n, _ in doms))
        ndom = sum(per_genome_fam[g][n] for n in catalytic)
        genomes_with_cat += ncat > 0
        per_genome_n.append(ncat)
        w.writerow([g, m.get("Genome type", "NA"), m.get("Genome quality", "NA"),
                    m.get("Env_type", "NA"), m.get("Env_type_sub", "NA"),
                    m.get("Phylum", "NA"), m.get("Class", "NA"),
                    m.get("Genome length (bp)", "NA"), m.get("GC content (%)", "NA"),
                    m.get("Completeness (%)", "NA"), m.get("Contamination (%)", "NA"),
                    ncat, nmod, ndom]
                   + [per_genome_fam[g][n] for n in fam_order])

per_genome_n.sort()
med = per_genome_n[len(per_genome_n) // 2]
print(f"\ngenomes with >=1 catalytic : {genomes_with_cat:,} / {n_scanned:,} "
      f"({100 * genomes_with_cat / n_scanned:.1f}%)")
print(f"proteins with a catalytic domain : {n_prot_cat:,}")
print(f"  of which modular (catalytic+binding): {n_modular:,} "
      f"({100 * n_modular / n_prot_cat:.1f}%)")
print(f"median catalytic proteins per genome : {med}")
print("\ntop catalytic families (hits):")
for name in sorted(catalytic, key=lambda n: -fam_hits[n])[:12]:
    print(f"  {fam_hits[name]:8,}  {name:22s} {len(fam_genomes[name]):6,} genomes "
          f"({100 * len(fam_genomes[name]) / n_scanned:5.1f}%)")
print("\ntop modular architectures:")
for a, c in arch_count.most_common(10):
    if "+" in a:
        print(f"  {c:7,}  {a}")
