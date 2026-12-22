# Supplementary Fig. 5 - vOTU accumulation against genomes screened.
# Whether a habitat's vOTU count reflects its diversity or just how many
# genomes were available is the obvious objection to Fig. 1f, so the curves
# are shown rather than argued.
source("scripts/load_data.R")
set.seed(1)

reps <- LOCI |> filter(!is.na(votu_id))
PERM <- 20

acc_one <- function(df) {
  g <- unique(df$genome); n <- length(g)
  steps <- unique(round(seq(1, n, length.out = min(n, 40))))
  out <- lapply(seq_len(PERM), function(p) {
    gs <- sample(g)
    tibble(k = steps,
           v = vapply(steps, function(k)
             n_distinct(df$votu_id[df$genome %in% gs[seq_len(k)]]), numeric(1)))
  })
  bind_rows(out) |> group_by(k) |>
    summarise(mean = mean(v), lo = min(v), hi = max(v), .groups = "drop")
}

curves <- reps |> group_split(habitat) |>
  lapply(function(d) acc_one(d) |> mutate(habitat = d$habitat[1])) |>
  bind_rows() |> filter(!is.na(habitat))

p_acc <- ggplot(curves, aes(k, mean, colour = habitat, fill = habitat)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, linewidth = 0) +
  geom_line(linewidth = 0.4) +
  scale_colour_manual(values = HABITAT_COL, name = NULL) +
  scale_fill_manual(values = HABITAT_COL, guide = "none") +
  scale_x_continuous(labels = comma) +
  scale_y_continuous(labels = comma) +
  labs(x = "Genomes sampled", y = "vOTUs recovered") +
  theme_eemc() + grid_y() +
  theme(legend.position = "inside", legend.position.inside = c(0.76, 0.34),
        legend.text = element_text(size = 5.2),
        legend.key.size = unit(2.6, "mm"))

# vOTUs per genome screened, the density view of the same thing
dens <- reps |> group_by(habitat) |>
  summarise(votus = n_distinct(votu_id), genomes = n_distinct(genome),
            .groups = "drop") |>
  mutate(per = votus / genomes) |> filter(!is.na(habitat))

p_den <- ggplot(dens, aes(per, fct_reorder(habitat, per), fill = habitat)) +
  geom_col(width = 0.66, linewidth = 0) +
  geom_text(aes(label = sprintf("%.2f", per)), hjust = -0.18,
            size = 2.0, family = "Arial") +
  scale_fill_manual(values = HABITAT_COL, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.22))) +
  labs(x = "vOTUs per prophage-carrying genome", y = NULL) +
  theme_eemc() + grid_x()

fig <- p_acc / p_den + plot_layout(heights = c(1.2, 0.9)) +
  plot_annotation(tag_levels = "a") & TAG
save_svg(fig, "supp/SuppFig5_accumulation.svg", 130, 118)
print(dens |> arrange(desc(per)))
