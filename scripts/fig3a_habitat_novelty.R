# Fig. 3a - novelty and total count of endolysin candidates per habitat.
# A stacked proportion bar beside a neutral total count.
# "Reference-matched" means a match to a known viral protein at >=50% identity over
# >=50% of the query; below that, or with no match at all, the protein has no
# close relative in either reference set.
source("scripts/load_data.R")

ID_CUT <- 50

d <- read_tsv("data/protein_sets.tsv", show_col_types = FALSE) |>
  mutate(best_id = pmax(identity_refseq, identity_inphared, na.rm = TRUE),
         group = factor(ifelse(!is.na(best_id) & best_id >= ID_CUT,
                               "Reference-matched", "No reference match"), levels = c("Reference-matched", "No reference match")),
         habitat = factor(habitat, levels = HABITAT_ORDER))

tot <- d |> count(habitat, name = "total") |> arrange(desc(total)) |>
  mutate(habitat = factor(habitat, levels = rev(habitat)))
ORD <- levels(tot$habitat)

prop <- d |> count(habitat, group, name = "n") |>
  mutate(habitat = factor(habitat, levels = ORD))
tot  <- tot |> mutate(habitat = factor(habitat, levels = ORD))

GRP <- novelty_pal("Reference-matched", "No reference match")

p_prop <- ggplot(prop, aes(n, habitat, fill = group)) +
  geom_col(position = position_fill(reverse = TRUE),
           width = 0.68, linewidth = 0) +
  scale_fill_manual(values = GRP, name = NULL) +
  scale_x_continuous(labels = percent_format(scale = 100, suffix = ""),
                     breaks = c(0, .25, .5, .75, 1),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Proportion of candidates (%)", y = NULL) +
  theme_eemc() + grid_x() + theme(plot.margin = margin(2, 5, 2, 2))

p_tot <- ggplot(tot, aes(total, habitat, fill = habitat)) +
  geom_col(width = 0.68, linewidth = 0) +
  scale_fill_manual(values = HABITAT_COL, guide = "none") +
  geom_text(aes(label = comma(total)), hjust = -0.18, size = 2.0, family = "Arial") +
  scale_x_continuous(breaks = c(0, 500, 1000),
                     expand = expansion(mult = c(0, 0.22))) +
  labs(x = "Total count", y = NULL) +
  theme_eemc() + grid_x() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank(), plot.margin = margin(2, 2, 2, 3))

save_panel(p_prop + p_tot + plot_layout(widths = c(1, 0.62), guides = "collect") &
             legend_below(),
           "Fig3a_habitat_novelty", 122, 52)

print(d |> group_by(habitat) |> summarise(
  total = n(), novel = sum(group == "No reference match"),
  novel_pct = round(100 * mean(group == "No reference match"), 1), .groups = "drop") |>
  arrange(desc(total)))
