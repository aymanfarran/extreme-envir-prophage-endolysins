# Shared data preparation for every panel, so all figures use one definition of
# the catalogue and no panel silently applies a different denominator.
#
# Everything here refers to the CheckV-trimmed catalogue with the Pink Lake
# isolates merged in. The untrimmed tables are kept on disk but are not used:
# 28% of their sequence was host, which put host autolysins into the endolysin
# set and inflated locus lengths.
source("scripts/eemc_theme.R")

META <- read_tsv("data/genome_meta_all.tsv", show_col_types = FALSE) |>
  mutate(source = source_class(`Genome type`))

# Tier A - genomes eligible for prophage boundary calling.
TIER_A <- META |> filter(`Genome quality` == "High_quality")

LOCI <- read_tsv("data/master_locus_table_all.tsv", show_col_types = FALSE) |>
  mutate(habitat = factor(habitat, levels = HABITAT_ORDER),
         source  = source_class(genome_type),
         across(c(completeness, contamination, gc_percent, gene_count,
                  viral_genes, host_genes), as.numeric))

# The full candidate set, and the leads collapsed to one per 95% identity
# cluster - the same prophage recovered from related genomes otherwise repeats
# a handful of enzymes many times over.
CAND  <- read_tsv("data/endolysin_ranking_all.tsv", show_col_types = FALSE) |>
  mutate(habitat = factor(habitat, levels = HABITAT_ORDER))
LEADS <- read_tsv("data/endolysin_leads_dedup95.tsv", show_col_types = FALSE) |>
  mutate(habitat = factor(habitat, levels = HABITAT_ORDER))

CENSUS <- read_tsv("data/domain_census_genome.tsv", show_col_types = FALSE)
