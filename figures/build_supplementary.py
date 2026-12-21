#!/usr/bin/env python3
"""Assemble the Supplementary Information document.

The supplementary figure legends live in manuscript/Figure_legends.md alongside
the main ones, the Supplementary Data descriptions in
supp_data/README_supplementary_data.tsv, and each supplementary table in its own
manuscript/Supplementary_Table<N>.md written by the script that computes it.
This script pulls from all three rather than keeping a fourth copy, so the
assembled document cannot disagree with them. Run after changing a legend,
rebuilding a table, or adding a Supplementary Data file.
"""
import csv, os, re, glob

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)

legends = open("manuscript/Figure_legends.md").read()
sup = legends.split("## Supplementary figures", 1)[1]
blocks = [b.strip() for b in re.split(r"(?=\*\*Supplementary Fig\. \d+\.)", sup) if b.strip()]
blocks = [b for b in blocks if b.startswith("**Supplementary Fig.")]
blocks.sort(key=lambda b: int(re.match(r"\*\*Supplementary Fig\. (\d+)\.", b).group(1)))

figs = {int(re.search(r"SuppFig(\d+)", p).group(1)): os.path.basename(p)
        for p in glob.glob("supp/SuppFig*.svg")}
missing = [n for n in range(1, len(blocks) + 1) if n not in figs]
if missing:
    raise SystemExit(f"no figure file for Supplementary Fig. {missing}")

data = list(csv.DictReader(open("supp_data/README_supplementary_data.tsv"), delimiter="\t"))

tables = []
for path in sorted(glob.glob("manuscript/Supplementary_Table*.md"),
                   key=lambda q: int(re.search(r"Table(\d+)", q).group(1))):
    body = open(path).read().strip()
    m = re.match(r"\*\*Supplementary Table (\d+)\. (.*?)\*\*", body, re.S)
    if not m:
        raise SystemExit(f"{path} must start with **Supplementary Table N. Title.**")
    tables.append((int(m.group(1)), " ".join(m.group(2).split()), body))

out = ["# Supplementary Information", "",
       "[TITLE]", "", "[AUTHORS]", "",
       "This file contains Supplementary Figures 1–%d%s." % (
           len(blocks),
           " and Supplementary Table 1" if len(tables) == 1 else
           " and Supplementary Tables 1–%d" % len(tables) if tables else ""),
       "Supplementary Data 1–%d are provided as separate files." % len(data), "",
       "## Contents", ""]
for b in blocks:
    m = re.match(r"\*\*Supplementary Fig\. (\d+)\. (.*?)\*\*", b, re.S)
    out.append(f"- Supplementary Fig. {m.group(1)}. {' '.join(m.group(2).split())}")
for n, title, _ in tables:
    out.append(f"- Supplementary Table {n}. {title}")
out.append("")
for d in data:
    n = re.search(r"SupplementaryData(\d+)_", d["file"]).group(1)
    out.append(f"- Supplementary Data {n}. {d['description']}")
out += ["", "## Supplementary Figures", ""]
for b in blocks:
    n = int(re.match(r"\*\*Supplementary Fig\. (\d+)\.", b).group(1))
    out += [f"![Supplementary Figure {n}](../supp/{figs[n]})", "", b, ""]
if tables:
    out += ["## Supplementary Tables", ""]
    for _, _, body in tables:
        out += [body, ""]
out += ["## Supplementary Data", "",
        "Provided as separate files.", ""]
for d in data:
    n = re.search(r"SupplementaryData(\d+)_", d["file"]).group(1)
    out.append(f"**Supplementary Data {n}.** {d['description']} "
               f"({d['rows']} rows, {d['columns']} columns; `{d['file']}`)")
    out.append("")

open("manuscript/Supplementary_Information.md", "w").write("\n".join(out))
print(f"wrote manuscript/Supplementary_Information.md "
      f"({len(blocks)} figures, {len(tables)} tables, {len(data)} data files)")
