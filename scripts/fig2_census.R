# Figure 2 - peptidoglycan-hydrolase carriage across every scanned genome.
#
# Figures 1-4 count enzymes inside prophages. This is the host background they
# sit against: it uses all 16,034 genomes, including the medium-quality tier
# excluded from boundary calling, and it is what makes the prophage counts
# interpretable - a family abundant in bacterial chromosomes is the one most
# likely to be mistaken for a phage enzyme.
source("scripts/load_data.R")

C <- read_tsv("data/domain_census_genome.tsv", show_col_types = FALSE) |>
  mutate(habitat = factor(habitat, levels = HABITAT_ORDER))
HQ <- C |> filter(genome_quality == "High_quality", !is.na(habitat))

hab <- HQ |> group_by(habitat) |>
  summarise(carriage = 100 * mean(n_catalytic_proteins > 0),
            median_n = median(n_catalytic_proteins), n = n(), .groups = "drop") |>
  arrange(carriage)

# Panels a and b share one habitat order - carriage, highest at the top - so a
# habitat sits in the same row in both and the two can be read across.
HAB_BY_CARRIAGE <- as.character(hab$habitat)
hab <- hab |> mutate(habitat = factor(habitat, levels = HAB_BY_CARRIAGE))

p_hab <- ggplot(hab, aes(carriage, habitat, fill = habitat)) +
  geom_col(width = 0.66, linewidth = 0) +
  geom_text(aes(label = sprintf("%.1f%%", carriage)), hjust = -0.15,
            size = 2.0, family = "Arial") +
  scale_fill_manual(values = HABITAT_COL, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.20))) +
  labs(x = "Genomes carrying \u22651 PG hydrolase (%)", y = NULL) +
  theme_eemc() + grid_x()

p_n <- HQ |>
  mutate(habitat = factor(habitat, levels = HAB_BY_CARRIAGE)) |>
  ggplot(aes(n_catalytic_proteins, habitat, fill = habitat)) +
  geom_violin(colour = "black", linewidth = 0.18, width = 0.9, scale = "width") +
  geom_boxplot(width = 0.13, outlier.shape = NA, linewidth = 0.18, fill = "white") +
  scale_fill_manual(values = HABITAT_COL, guide = "none") +
  labs(x = "PG hydrolases per genome", y = NULL) +
  theme_eemc() + grid_x()

TOPP <- HQ |> count(phylum, sort = TRUE) |> filter(!is.na(phylum)) |>
  head(12) |> pull(phylum)
p_phy <- HQ |> filter(phylum %in% TOPP) |> group_by(phylum) |>
  summarise(carriage = 100 * mean(n_catalytic_proteins > 0),
            n = n(), .groups = "drop") |>
  ggplot(aes(carriage, fct_reorder(phylum, carriage))) +
  geom_col(width = 0.66, fill = COUNT_BAR, linewidth = 0) +
  geom_text(aes(label = sprintf("%.0f%%", carriage)), hjust = -0.15,
            size = 1.9, family = "Arial") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = "Genomes carrying \u22651 PG hydrolase (%)", y = NULL) +
  theme_eemc() + grid_x()

F <- read_tsv("data/domain_census_family.tsv", show_col_types = FALSE) |>
  filter(role == "catalytic") |> arrange(desc(n_genomes_hq)) |> head(12)
p_fam <- ggplot(F, aes(genome_prevalence_hq_pct, fct_reorder(pfam_name, genome_prevalence_hq_pct))) +
  geom_col(width = 0.66, fill = COUNT_BAR, linewidth = 0) +
  geom_text(aes(label = sprintf("%.0f%%", genome_prevalence_hq_pct)),
            hjust = -0.15, size = 1.9, family = "Arial") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = "Prevalence across high-quality genomes (%)", y = NULL) +
  theme_eemc() + grid_x()

save_panel(p_hab, "Fig2a_carriage_habitat", 88, 52)
save_panel(p_n,   "Fig2b_per_genome",       88, 52)
save_panel(p_phy, "Fig2c_carriage_phylum",  88, 62)
save_panel(p_fam, "Fig2d_family_prevalence", 88, 62)
cat("high-quality genomes in census:", comma(nrow(HQ)), "\n")
print(F |> select(pfam_name, n_genomes_hq, genome_prevalence_hq_pct) |> head(6))
