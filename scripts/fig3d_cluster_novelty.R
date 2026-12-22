# Fig. 3d - the same paired form as 3a, at the level of endolysin clusters
# rather than individual proteins. Clusters are the 70% identity groups, which
# approximate enzyme families; a cluster counts as reference-matched when any
# member matches a known viral protein at >=50% identity.
source("scripts/load_data.R")

ID_CUT <- 50

d <- read_tsv("data/protein_sets.tsv", show_col_types = FALSE) |>
  mutate(best_id = pmax(identity_refseq, identity_inphared, na.rm = TRUE),
         known = !is.na(best_id) & best_id >= ID_CUT)

# a cluster belongs to a habitat if any member came from it, so clusters
# spanning habitats are counted in each
cl <- d |> group_by(cluster70) |>
  summarise(known = any(known), .groups = "drop")
hab <- d |> distinct(cluster70, habitat) |> left_join(cl, by = "cluster70")

tot <- hab |> count(habitat, name = "total") |> arrange(desc(total))
ORD <- rev(tot$habitat)
tot  <- tot |> mutate(habitat = factor(habitat, levels = ORD))
prop <- hab |>
  mutate(group = factor(ifelse(known, "Reference-matched", "No reference match"),
                        levels = c("Reference-matched", "No reference match")),
         habitat = factor(habitat, levels = ORD)) |>
  count(habitat, group, name = "n")

GRP <- novelty_pal("Reference-matched", "No reference match")

p_prop <- ggplot(prop, aes(n, habitat, fill = group)) +
  geom_col(position = position_fill(reverse = TRUE), width = 0.68, linewidth = 0) +
  # the reference-match key is shown once, under panel a
  scale_fill_manual(values = GRP, guide = "none") +
  scale_x_continuous(labels = percent_format(scale = 100, suffix = ""),
                     breaks = c(0, .25, .5, .75, 1),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Proportion of clusters (%)", y = NULL) +
  theme_eemc() + grid_x() + theme(plot.margin = margin(2, 5, 2, 2))

p_tot <- ggplot(tot, aes(total, habitat, fill = habitat)) +
  geom_col(width = 0.68, linewidth = 0) +
  scale_fill_manual(values = HABITAT_COL, guide = "none") +
  geom_text(aes(label = comma(total)), hjust = -0.18, size = 2.0, family = "Arial") +
  scale_x_continuous(breaks = c(0, 250, 500),
                     expand = expansion(mult = c(0, 0.24))) +
  labs(x = "Total count", y = NULL) +
  theme_eemc() + grid_x() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank(), plot.margin = margin(2, 2, 2, 3))

save_panel(p_prop + p_tot + plot_layout(widths = c(1, 0.62)),
           "Fig3d_cluster_novelty", 122, 48)

cat("\n70% clusters:", n_distinct(d$cluster70), "\n")
print(hab |> group_by(habitat) |> summarise(
  clusters = n(), novel = sum(!known),
  novel_pct = round(100 * mean(!known), 1), .groups = "drop") |> arrange(desc(clusters)))
