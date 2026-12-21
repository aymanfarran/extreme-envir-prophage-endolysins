# Fig. 4b - endolysin family composition across habitats, the source content of
# each, and the total candidate count, as three sub-panels sharing a y axis.
source("scripts/load_data.R")

d <- read_tsv("data/endolysin_ranking_all.tsv", show_col_types = FALSE) |>
  mutate(source = source_class(genome_type),
         family = sub(";.*", "", catalytic_family))

TOP <- d |> count(family, sort = TRUE) |> head(8) |> pull(family)
FAM <- taxon_pal(TOP)

tot <- d |> count(habitat, name = "n") |> arrange(desc(n))
ORD <- rev(tot$habitat)
tot <- tot |> mutate(habitat = factor(habitat, levels = ORD),
                     pct = 100 * n / sum(n))

comp <- d |>
  mutate(family = factor(ifelse(family %in% TOP, family, "Others"),
                         levels = c(TOP, "Others")),
         habitat = factor(habitat, levels = ORD)) |>
  count(habitat, family, name = "n")

src <- d |> mutate(habitat = factor(habitat, levels = ORD)) |>
  count(habitat, source, name = "n")

base <- function(gg) gg + theme_eemc() + grid_x() +
  theme(plot.margin = margin(2, 5, 2, 2)) +
  scale_x_continuous(labels = percent_format(scale = 100, suffix = ""),
                     breaks = c(0, .5, 1), expand = expansion(mult = c(0, 0.02)))

p_fam <- base(ggplot(comp, aes(n, habitat, fill = family)) +
  geom_col(position = position_fill(reverse = TRUE), width = 0.7, linewidth = 0)) +
  scale_fill_manual(values = FAM, name = "Family",
                    guide = guide_legend(nrow = 3, order = 1, keyheight = unit(2.4, "mm"))) +
  labs(x = "Family content (%)", y = NULL) +
  theme(legend.position = "bottom", legend.box.margin = margin(-2, 0, 0, 0))

p_src <- base(ggplot(src, aes(n, habitat, fill = source)) +
  geom_col(position = position_fill(reverse = TRUE), width = 0.7,
           colour = "black", linewidth = 0.2)) +
  # the Source key is carried by panel a's rings and is not repeated here
  scale_fill_manual(values = SOURCE_COL, guide = "none") +
  labs(x = "Source content (%)", y = NULL) +
  theme(legend.position = "bottom", legend.box.margin = margin(-2, 0, 0, 0)) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank())

p_tot <- ggplot(tot, aes(n, habitat, fill = habitat)) +
  geom_col(width = 0.7, linewidth = 0) +
  scale_fill_manual(values = HABITAT_COL, guide = "none") +
  geom_text(aes(label = sprintf("%s (%.2f%%)", comma(n), pct)),
            hjust = -0.08, size = 1.7, family = "Arial") +
  scale_x_continuous(breaks = c(0, 500, 1000),
                     expand = expansion(mult = c(0, 0.62))) +
  labs(x = "Number of candidates", y = NULL) +
  theme_eemc() + grid_x() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank())

save_panel((p_fam + p_src + p_tot +
              plot_layout(widths = c(1.15, 0.62, 0.9), guides = "collect")) &
             theme(legend.position = "bottom", legend.box = "horizontal",
                   legend.box.just = "top",
                   legend.margin = margin(0, 0, 0, 0),
                   legend.box.margin = margin(-1, 0, 0, 0)),
           "Fig4b_family_habitat", 172, 58)
print(tot)
