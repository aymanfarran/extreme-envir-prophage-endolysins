import re, collections, json, os
P = os.environ.get("PROJECT_ROOT", ".")

EXTREMO = {
 "hypersaline":["Halobacterium","Haloarcula","Haloferax","Halorubrum","Natrialba","Natronomonas",
   "Halomonas","Salinibacter","Salinivibrio","Halanaerobium","Haloquadratum","Halogeometricum",
   "Halovivax","Haloterrigena","Natrinema","Salicola","Chromohalobacter","Halorhabdus",
   "Natronobacterium","Haloplanus","Halostagnicola","Halapricum","Salisaeta"],
 "thermophile":["Thermus","Thermococcus","Pyrococcus","Sulfolobus","Saccharolobus","Aquifex",
   "Thermotoga","Geobacillus","Anoxybacillus","Caldicellulosiruptor","Thermoanaerobacter",
   "Metallosphaera","Pyrobaculum","Thermoproteus","Archaeoglobus","Methanocaldococcus",
   "Rhodothermus","Meiothermus","Thermofilum","Thermoplasma"],
 "psychrophile":["Psychrobacter","Colwellia","Polaribacter","Psychroflexus","Glaciecola",
   "Octadecabacter","Psychromonas"],
 "acidophile":["Acidithiobacillus","Acidiphilium","Leptospirillum","Ferroplasma","Picrophilus",
   "Acidianus","Alicyclobacillus"],
 "radiation":["Deinococcus"],
}
GEN = {g for v in EXTREMO.values() for g in v}
def is_extreme(host):
    h = host.strip()
    return any(h == g or h.startswith(g + " ") for g in GEN)

# host per accession, from the Millard Lab table
import gzip
host = {}
with gzip.open(f"{P}/db/inphared/7Apr2026_millardlab_website_table.txt.gz", "rt",
               errors="ignore") as fh:
    next(fh)
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) < 8: continue
        acc = re.sub(r"<[^>]*>", "", f[0]).strip()
        host[acc] = re.sub(r"<[^>]*>", "", f[7]).strip()

def load(p):
    return {l.strip() for l in open(p)} if os.path.exists(p) else set()

allp = load(f"{P}/results/integrase/all_acc.txt")          # genomes with proteins
pg   = load(f"{P}/results/integrase/pg_acc.txt")           # genomes carrying a PG-hydrolase domain
temp = load(f"{P}/results/integrase/temperate_hmm.txt")   # recombinase domain

def split(accs):
    ex = {a for a in accs if is_extreme(host.get(a, ""))}
    spec = {a for a in accs if host.get(a, "") not in ("", "Unspecified")}
    return len(accs), len(spec), len(ex)

rows = []
for name, s in [("all phage genomes (with proteins)", allp),
                ("carrying an endolysin domain", pg),
                ("endolysin + temperate (recombinase)", pg & temp),
                ("endolysin + lytic (no recombinase)", pg - temp)]:
    n, spec, ex = split(s)
    rows.append({"set": name, "genomes": n, "host_specified": spec, "extreme": ex})

out = {"inphared_table_rows": len(host), "levels": rows}
# extreme AND temperate AND endolysin — the niche this study works in
niche = pg & temp
out["niche_extreme_temperate_endolysin"] = sum(1 for a in niche if is_extreme(host.get(a, "")))
print(json.dumps(out, indent=1))
