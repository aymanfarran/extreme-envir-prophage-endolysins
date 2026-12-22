# Prophages and candidate endolysins of extreme-environment genomes

This repository contains the computational workflows, analysis scripts and
derived datasets supporting *Extreme-environment prophages as an underexplored
reservoir of candidate endolysins*, based on 9,043 bacterial and archaeal
genomes from seven extreme habitats.

## Layout

| Directory | Contents |
|---|---|
| `pipeline/` | Cluster scripts for prophage prediction, boundary refinement, species clustering, the peptidoglycan-hydrolase census, candidate definition, novelty assessment, structural comparison and ranking |
| `scripts/` | R scripts that build every main and supplementary figure and table from the files in `data/` |
| `data/` | Derived datasets, sequence-similarity network data and phylogenetic trees used for figure generation |

## Pipeline order

1. **References and databases** — `01_download_refs.sh`, `05_get_pfam.sh`, `build_refdb.sbatch` (RefSeq viral), `build_refdb2.sbatch` (INPHARED), `foldseek_new.sbatch` (Foldseek and the PDB database)
2. **Genomes** — `06_download_mags.sh`, `download_hq.sbatch`; `checkm2_pl.sbatch` scores completeness and contamination of the thirteen Pink Lake isolate assemblies
3. **Prophage prediction** — `02_genomad_array.sbatch`, `03_virsorter2_array.sbatch`, `vs2_provirus.sbatch`, `04_prokka_phispy_array.sbatch`, `tierA_all7.sbatch`, `pl_detect.sbatch`
4. **Merging** — `09_consensus.sbatch` → `consensus.py`, `consensus_pl.py`
5. **Boundary refinement** — `10_checkv.sbatch`, `checkv_all.sbatch`, `checkv_trim.sbatch`, `retrim.py`, `retrim_pl.py`
6. **Locus tables** — `extract_loci.py`, `annot_all.sbatch`, `build_master_all.py`, `merge_meta.py`
7. **Species clustering** — `votu_all.sbatch`, `votu_trim.sbatch`
8. **Hydrolase census** — `census_all.py`, `census_rerun.sbatch`
9. **Candidates** — `derive_candidates.py`, `catalytic_check_all.py`, `lysis_context.py`
10. **Novelty** — `novelty_all.sbatch`, `novelty_trim.sbatch`, `refpanel.sbatch`, `venn_by_class.py`
11. **Structure** — `foldseek_all.sbatch`, `postproc.sbatch`
12. **Ranking** — `rank_all.py`, `dedup_leads.py`, `protein_sets.py`
13. **Trees and network** — `endolysin_trees_all.sh`, `cat_trees_all.sbatch`, `ssn.sbatch`
14. **Tables** — `build_suppdata.py`, `finalise.sbatch`

The survey of the public endolysin record reported in the Introduction is produced
by `integrase.sbatch` and `intro_xtab.py`.

## Figures

The R scripts in `scripts/` generate individual figure panels or complete
figures. Main figure panels are assembled using `assemble_fig1.R` through
`assemble_fig5.R`. For example, run the following commands from the repository
root:

```
Rscript scripts/fig1a_provenance.R
Rscript scripts/assemble_fig1.R
```

Panels are written to `panels/`, assembled main figures to `figures/` and
supplementary figures to `supp/`. Every script resolves its paths relative to
the repository root, so run them from there. Figure generation requires a UTF-8
locale.

## Configuration

The pipeline was developed for a Slurm-managed high-performance computing
environment. Project-specific paths are configured through the following
environment variables, which must be set before running the relevant scripts:

| Variable | Meaning |
|---|---|
| `PROJECT_ROOT` | This project's working directory, holding `results/`, `db/` and `inputs/` |
| `CONDA_PREFIX_ROOT` | Directory containing the conda environments (`prophage`, `phage_asm`, `phispy`, `pharokka`, `iqtree`, `bacphlip`) |
| `CONDA_BASE` | Base conda installation |
| `CHECKV_DB` | `checkv-db-v1.5` directory |
| `GENOMAD_DB` | geNomad database directory |
| `PL_PROJECT_ROOT` | Directory holding the thirteen Pink Lake isolate assemblies |

Slurm directives are kept as they were run, including `--partition=batch` and the
array sizes; adjust them for your scheduler. Job logs are written to `logs/`
relative to the submission directory. Submit jobs from `PROJECT_ROOT` and ensure
that the `logs/` directory exists before execution. Tool and database versions
for every step are given in Supplementary Data 11 of the paper.

## Data

The `data/edges.tsv` file contains the sequence-alignment relationships used to
construct the sequence-similarity network in Supplementary Fig. 6. It is
included to support figure reproduction without rerunning the alignment
analysis. The file can also be regenerated using `pipeline/ssn.sbatch`.

Two files in `data/` are easily confused: `master_locus_table_all.tsv` holds the
8,577 published loci after CheckV boundary refinement, while
`master_locus_table.tsv` holds the same loci before refinement, keyed on the
pre-trim identifiers. The latter supplies the "before trimming" values in
Supplementary Fig. 4.

Public genomes analysed in this study were obtained from the Extreme Environment
Microbiome Catalog (EEMC), available through CNGBdb under accession CNP0007106.
The 13 bacterial isolates sequenced for this study are associated with NCBI
BioProjects PRJNA1511973 (12 isolates) and PRJNA1356516 (one isolate).
Additional genome provenance and accession information are provided in the
manuscript's Supplementary Data.
