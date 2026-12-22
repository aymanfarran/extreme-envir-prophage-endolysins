# Fig. 1a - provenance of the catalogue genomes.
# Shown by habitat rather than on a map: only 48% of the contributing projects
# report usable coordinates, so a map would misrepresent the sampling.
source("scripts/eemc_theme.R")

m <- read_tsv("data/genome_meta_all.tsv", show_col_types = FALSE) |>
  filter(`Genome quality` == "High_quality")

d <- m |>
  mutate(source = source_class(`Genome type`)) |>
  count(Env_type, source, name = "n") |>
  mutate(Env_type = factor(Env_type, levels = rev(HABITAT_ORDER)))

tot <- d |> group_by(Env_type) |> summarise(n = sum(n), .groups = "drop")

p <- ggplot(d, aes(n, Env_type, fill = source)) +
  geom_col(width = 0.68, linewidth = 0, position = position_stack(reverse = TRUE)) +
  geom_text(data = tot, aes(n, Env_type, label = comma(n)), inherit.aes = FALSE,
            hjust = -0.18, size = 2.1, family = "Arial") +
  # the three source labels do not fit across this panel, so the key is stacked
  scale_fill_manual(values = SOURCE_COL, name = NULL, drop = TRUE,
                    guide = guide_legend(ncol = 1)) +
  scale_x_continuous(labels = comma, expand = expansion(mult = c(0, 0.16))) +
  labs(x = "Genomes", y = NULL) +
  theme_eemc() + grid_x() + legend_below()

save_panel(p, "Fig1a_provenance", 89, 54)
cat("\ntotal genomes:", comma(sum(d$n)), "\n")
print(tot |> arrange(desc(n)))
