# Fig. 3c - how much of this catalogue is absent from the viral reference sets,
# overall and by the chemistry each enzyme uses to cut peptidoglycan.
#
# The reference proteomes were screened with the same 52-family panel and
# clustered together with the candidates at 70% identity, so a cluster means the
# same thing in every set. INPHARED contains RefSeq viral, so the two references
# are treated as one: a cluster is shared if it reaches either.
source("scripts/load_data.R")

v  <- read_tsv("data/venn_counts.tsv", show_col_types = FALSE) |>
  mutate(class = "All endolysins")
vc <- read_tsv("data/venn_counts_by_class.tsv", show_col_types = FALSE) |>
  mutate(class = tools::toTitleCase(class))

d <- bind_rows(v, vc) |>
  filter(grepl("ours", sets)) |>
  mutate(class = factor(class, levels = c("All endolysins", "Amidase",
                                          "Glycosidase", "Peptidase")),
         grp = factor(ifelse(sets == "ours", "No reference match",
                             "Reference-matched"),
                      levels = c("Reference-matched",
                                 "No reference match"))) |>
  group_by(class, grp) |> summarise(n = sum(n_clusters), .groups = "drop")
tot <- d |> group_by(class) |> summarise(total = sum(n), .groups = "drop")

GCOL <- novelty_pal("Reference-matched", "No reference match")
CLASS_COL <- c("All endolysins" = COUNT_BAR, "Amidase" = "#77AADD",
               "Glycosidase" = "#EE8866", "Peptidase" = "#44BB99")

p_prop <- ggplot(d, aes(n, fct_rev(class), fill = grp)) +
  geom_col(position = position_fill(reverse = TRUE), width = 0.68, linewidth = 0) +
  # the reference-match key is shown once, under panel a
  scale_fill_manual(values = GCOL, guide = "none") +
  scale_x_continuous(labels = percent_format(scale = 100, suffix = ""),
                     breaks = c(0, .25, .5, .75, 1),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Proportion of clusters (%)", y = NULL) +
  theme_eemc() + grid_x() + theme(plot.margin = margin(2, 5, 2, 2))

p_tot <- ggplot(tot, aes(total, fct_rev(class), fill = class)) +
  geom_col(width = 0.68, linewidth = 0) +
  scale_fill_manual(values = CLASS_COL, guide = "none") +
  geom_text(aes(label = comma(total)), hjust = -0.18, size = 2.0, family = "Arial") +
  scale_x_continuous(breaks = c(0, 800, 1600),
                     expand = expansion(mult = c(0, 0.17))) +
  labs(x = "Clusters in this catalogue", y = NULL) +
  theme_eemc() + grid_x() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank(), plot.margin = margin(2, 2, 2, 3))

save_panel(p_prop + p_tot + plot_layout(widths = c(1, 0.62)),
           "Fig3c_class_novelty", 122, 38)

print(d |> pivot_wider(names_from = grp, values_from = n) |>
      mutate(pct_unmatched = round(100 * `No reference match` /
             (`No reference match` + `Reference-matched`), 1)))
