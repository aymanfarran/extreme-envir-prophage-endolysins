# Fig. 1f - vOTUs with no reference match across habitats, as a paired panel:
# counts with the unmatched proportion labelled to the right, beside the
# host-phylum composition of those vOTUs.
# A vOTU counts towards every habitat its members come from; 85 of 5,951 span
# more than one, so the columns sum to 6,066, slightly above the catalogue total.
source("scripts/load_data.R")

votu_hab <- LOCI |> distinct(votu_id, habitat)
votu_nov <- LOCI |> filter(is_votu_rep == "yes") |>
  select(votu_id, novel_vs_all, host_phylum)

d <- votu_hab |> left_join(votu_nov, by = "votu_id")

left <- d |> group_by(habitat) |>
  summarise(total = n(), novel = sum(novel_vs_all == "yes"),
            pct = 100 * novel / total, .groups = "drop") |>
  mutate(habitat = factor(habitat, levels = rev(HABITAT_ORDER)))

TOP <- d |> filter(novel_vs_all == "yes", !is.na(host_phylum)) |>
  count(host_phylum, sort = TRUE) |> head(8) |> pull(host_phylum)
PHY <- taxon_pal(TOP)

right <- d |> filter(novel_vs_all == "yes") |>
  mutate(phylum = factor(ifelse(host_phylum %in% TOP, host_phylum, "Others"),
                         levels = c(TOP, "Others")),
         habitat = factor(habitat, levels = rev(HABITAT_ORDER))) |>
  count(habitat, phylum, name = "n")

p_count <- ggplot(left, aes(novel, habitat, fill = habitat)) +
  geom_col(width = 0.68, linewidth = 0) +
  scale_fill_manual(values = HABITAT_COL, guide = "none") +
  geom_text(aes(label = sprintf("%.2f%%", pct)), hjust = -0.15,
            size = 2.1, family = "Arial") +
  scale_x_continuous(labels = function(x) x / 1000, breaks = pretty_breaks(4),
                     expand = expansion(mult = c(0, 0.30))) +
  labs(x = expression("vOTUs with no reference match (" %*% 10^3 * ")"), y = NULL) +
  theme_eemc() + grid_x()

p_phy <- ggplot(right, aes(n, habitat, fill = phylum)) +
  geom_col(position = "fill", width = 0.68, linewidth = 0) +
  scale_fill_manual(values = PHY, name = "Phylum") +
  scale_x_continuous(labels = percent_format(scale = 100, suffix = ""),
                     breaks = c(0, .25, .5, .75, 1),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Proportion (%)", y = NULL) +
  theme_eemc() + grid_x() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank())

save_panel(p_count + p_phy + plot_layout(widths = c(1, 0.9), guides = "collect") &
             legend_right(),
           "Fig1f_habitat", 132, 56)
print(left |> arrange(desc(novel)) |> mutate(pct = round(pct, 2)))
