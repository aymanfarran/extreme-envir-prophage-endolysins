#!/usr/bin/env python3
"""Assemble the Supplementary Data tables.

Each file is a curated view rather than a raw dump: columns are renamed to be
self-describing, redundant intermediates are merged, and every table is listed
in a README that states what it holds and how many rows.
"""
import csv, os, shutil
from collections import defaultdict

P = os.environ.get("PROJECT_ROOT", ".")
OUT = f"{P}/results/supp_data"
csv.field_size_limit(50_000_000)
shutil.rmtree(OUT, ignore_errors=True)
os.makedirs(OUT)

def read(path, delim="\t"):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter=delim))

def write(name, rows, cols=None, desc=""):
    path = f"{OUT}/{name}.tsv"
    cols = cols or list(rows[0].keys())
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=cols, extrasaction="ignore")
        w.writeheader(); w.writerows(rows)
    manifest.append((name, len(rows), len(cols), desc))
    print(f"  {name:34s} {len(rows):>8,} rows  {len(cols):>3} cols")

manifest = []

# D1 - genome provenance
m = read(f"{P}/inputs/genome_meta_all.tsv")
write("SupplementaryData1_genomes", m,
      desc="Every genome entering the study: habitat, sub-habitat, source, "
           "quality tier, taxonomy, size, GC, completeness and contamination.")

# D2 - prophage loci, with the trimming record merged in
loci = read(f"{P}/results/master_locus_table_all.tsv")
trim = {r["trimmed_locus_id"]: r for r in
        read(f"{P}/results/consensus/trimmed_locus_map_all.tsv")}
for r in loci:
    t = trim.get(r["locus_id"], {})
    r["untrimmed_start"] = t.get("parent_start", "NA")
    r["untrimmed_end"] = t.get("parent_end", "NA")
    r["untrimmed_length"] = t.get("parent_length", "NA")
    r["host_bp_removed"] = t.get("bp_removed", "NA")
write("SupplementaryData2_prophage_loci", loci,
      desc="The 8,577 CheckV-trimmed prophage loci: coordinates before and "
           "after trimming, host sequence removed, caller support, CheckV "
           "metrics, GC, host taxonomy, vOTU assignment and novelty flags.")

# D3 - vOTUs
rep_members = {}
for line in open(f"{P}/results/votu_all/clusters.tsv"):
    rep, members = line.rstrip("\n").split("\t")[:2]
    rep_members[rep] = members
by_locus = {r["locus_id"]: r for r in loci}
votu = []
for rep, members in rep_members.items():
    r = by_locus.get(rep, {})
    votu.append({
        "votu_id": rep, "n_members": len(members.split(",")),
        "representative_locus": rep, "habitat": r.get("habitat", "NA"),
        "host_phylum": r.get("host_phylum", "NA"),
        "length": r.get("length", "NA"),
        "checkv_quality": r.get("checkv_quality", "NA"),
        "novel_vs_refseq_viral": r.get("novel_vs_refseq", "NA"),
        "novel_vs_inphared": r.get("novel_vs_inphared", "NA"),
        "novel_vs_both": r.get("novel_vs_all", "NA"),
        "member_loci": members})
write("SupplementaryData3_votus", votu,
      desc="Species-level viral OTUs at 95% ANI over 85% alignment fraction, "
           "with member loci and novelty against RefSeq viral and INPHARED.")

# D4 - candidates with every annotation attached
cand = {r["protein_id"]: r for r in read(f"{P}/results/candidates_all.tsv")}
rank = read(f"{P}/results/endolysin_ranking_all.tsv")
cat = {r["protein_id"]: r for r in read(f"{P}/results/catalytic_all/catalytic_integrity.tsv")}
struct = {r["protein_id"]: r for r in read(f"{P}/results/structure_best.tsv")}
c95 = {}; c70 = {}
for thr, d in ((95, c95), (70, c70)):
    for line in open(f"{P}/results/endolysin_all/clust{thr}_cluster.tsv"):
        rep, mem = line.rstrip("\n").split("\t")[:2]
        d[mem] = rep
for r in rank:
    pid = r["protein_id"]
    c = cand.get(pid, {}); k = cat.get(pid, {}); s = struct.get(pid, {})
    r["protein_local_id"] = c.get("protein_local_id", "")
    r["binding_families"] = c.get("binding_families", "")
    r["trim_class"] = c.get("trim_class", "")
    r["catalytic_sites_expected"] = k.get("sites_expected", "")
    r["catalytic_sites_retained"] = k.get("sites_retained", "")
    r["structural_evalue"] = s.get("evalue", "")
    r["structural_identity"] = s.get("fident", "")
    r["cluster_95"] = c95.get(pid, ""); r["cluster_70"] = c70.get(pid, "")
write("SupplementaryData4_endolysin_candidates", rank,
      desc=f"All {len(rank):,} endolysin candidates inside trimmed viral regions: domain "
           "architecture, lysis-cassette context, catalytic-site integrity, "
           "novelty against viral references, structural match, cluster "
           "assignments, composite score and its per-criterion breakdown.")

# D5 - the deduplicated leads
n_leads = sum(1 for _ in open(f"{P}/results/endolysin_leads_dedup95.tsv")) - 1
write("SupplementaryData5_leads", read(f"{P}/results/endolysin_leads_dedup95.tsv"),
      desc=f"One best-scoring representative per 95% identity cluster: {n_leads:,} "
           "distinct leads, ranked, with the size of the cluster each collapses.")

# D6 - the panel
write("SupplementaryData6_pg_hydrolase_panel",
      read(f"{P}/inputs/pg_hydrolase_panel.tsv"),
      desc="The 52 curated Pfam families used to identify peptidoglycan "
           "hydrolases: 25 catalytic, 14 cell-wall binding, 13 holin/spanin.")

# D7 - reference hydrolases and the three-way clustering
three = defaultdict(list)
for line in open(f"{P}/results/refpanel/three_cluster.tsv"):
    rep, mem = line.rstrip("\n").split("\t")[:2]
    three[rep].append(mem)
rows = []
for rep, mems in three.items():
    src = sorted({m.split("|")[0] for m in mems})
    rows.append({"cluster_id": rep, "n_members": len(mems),
                 "sources": "+".join(src),
                 "in_this_study": "yes" if "ours" in src else "no",
                 "in_refseq_viral": "yes" if "refseq_viral" in src else "no",
                 "in_inphared": "yes" if "inphared" in src else "no",
                 "members": ",".join(mems)})
write("SupplementaryData7_reference_comparison", rows,
      desc="Endolysin clusters formed by clustering this catalogue together "
           "with the peptidoglycan hydrolases of RefSeq viral and INPHARED at "
           "70% identity, showing which sources each cluster contains.")

# D8/D9 - the Tier B census
n_census = sum(1 for _ in open(f"{P}/results/domain_census_genome.tsv")) - 1
write("SupplementaryData8_domain_census_genome",
      read(f"{P}/results/domain_census_genome.tsv"),
      desc=f"Peptidoglycan-hydrolase carriage per genome across all {n_census:,} "
           "scanned genomes, prophage or not, with per-family counts.")
write("SupplementaryData9_domain_census_family",
      read(f"{P}/results/domain_census_family.tsv"),
      desc="Per-family totals for the domain census: hits, proteins, genomes "
           "and prevalence, overall and within the high-quality stratum.")

# D10 - versions
ver = [{"entry": l.rstrip("\n")} for l in open(f"{P}/versions.txt") if l.strip()]
write("SupplementaryData10_software_versions", ver,
      desc="Versions and databases of every tool used.")

with open(f"{OUT}/README_supplementary_data.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["file", "rows", "columns", "description"])
    for n, r, c, d in manifest:
        w.writerow([n + ".tsv", r, c, d])
print(f"\n{len(manifest)} data files + README in {OUT}")
