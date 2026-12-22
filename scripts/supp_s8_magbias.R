# Supplementary Fig. 8 - detection bias between MAGs and isolate genomes.
# Modular architecture and lysis-cassette context both need sequence a
# fragmented assembly often does not have: a truncated protein loses its
# binding domain, and a short contig loses the neighbouring holin. Any
# comparison of these annotations across genome sources has to account for it,
# so the bias is shown rather than left for a reader to find.
source("scripts/load_data.R")

d <- read_tsv("data/endolysin_ranking_all.tsv", show_col_types = FALSE) |>
  mutate(source = source_class(genome_type),
         modular_l = modular == "yes",
         cassette = as.numeric(lysis_context_score) > 0)

p_len <- ggplot(d, aes(source, length_aa, fill = source)) +
  geom_violin(colour = "black", linewidth = 0.2, width = 0.85, scale = "width") +
  geom_boxplot(width = 0.14, outlier.shape = NA, linewidth = 0.2, fill = "white") +
  scale_fill_manual(values = SOURCE_COL, guide = "none") +
  scale_x_discrete(labels = function(x) gsub(" ", "\n", x)) +
  scale_y_log10() +
  labs(x = NULL, y = "Protein length (aa, log scale)") +
  theme_eemc() + grid_y()

rates <- d |> group_by(source) |>
  summarise(Modular = 100 * mean(modular_l),
            `Lysis cassette` = 100 * mean(cassette), n = n(), .groups = "drop") |>
  pivot_longer(c(Modular, `Lysis cassette`), names_to = "metric", values_to = "pct")

p_rate <- ggplot(rates, aes(metric, pct, fill = source)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68, linewidth = 0) +
  geom_text(aes(label = sprintf("%.0f%%", pct)),
            position = position_dodge(width = 0.75), vjust = -0.35,
            size = 1.8, family = "Arial") +
  scale_fill_manual(values = SOURCE_COL, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(x = NULL, y = "Candidates with the feature (%)") +
  theme_eemc() + grid_y() +
  theme(legend.position = "bottom", legend.box.margin = margin(-3, 0, 0, 0))

# the same effect seen through locus length, which is what actually differs
lp <- LOCI |> mutate(source = source_class(genome_type)) |>
  filter(!is.na(gene_count))
p_genes <- ggplot(lp, aes(source, gene_count, fill = source)) +
  geom_violin(colour = "black", linewidth = 0.2, width = 0.85, scale = "width") +
  geom_boxplot(width = 0.14, outlier.shape = NA, linewidth = 0.2, fill = "white") +
  scale_fill_manual(values = SOURCE_COL, guide = "none") +
  scale_x_discrete(labels = function(x) gsub(" ", "\n", x)) +
  scale_y_log10() +
  labs(x = NULL, y = "Genes per locus (log scale)") +
  theme_eemc() + grid_y()

fig <- (p_len | p_genes) / p_rate +
  plot_layout(heights = c(1, 0.95)) +
  plot_annotation(tag_levels = "a") & TAG
save_svg(fig, "supp/SuppFig8_magbias.svg", 180, 118)
print(d |> group_by(source) |> summarise(n = n(),
      median_aa = median(length_aa),
      modular = sprintf("%.1f%%", 100 * mean(modular_l)),
      cassette = sprintf("%.1f%%", 100 * mean(cassette)), .groups = "drop"))
