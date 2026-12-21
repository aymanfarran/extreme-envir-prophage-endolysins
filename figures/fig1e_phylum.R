# Fig. 1e - vOTU counts by host phylum on a log axis.
# Novelty is 99.1-100% in every phylum, so it is stated in the caption rather
# than encoded; the bar version spent twenty labels repeating it.
# Pseudomonadota is so much larger than the rest that on a linear axis 19 of 20
# bars are invisible. A log axis restores the range.
source("scripts/load_data.R")

reps <- LOCI |> filter(is_votu_rep == "yes", !is.na(host_phylum))
ord  <- reps |> count(host_phylum, sort = TRUE) |> head(20) |> pull(host_phylum)
d    <- reps |> filter(host_phylum %in% ord) |>
  mutate(host_phylum = factor(host_phylum, levels = rev(ord)))

cnt <- d |> group_by(host_phylum) |>
  summarise(n = n(), novel = 100 * mean(novel_vs_all == "yes"), .groups = "drop")

present <- names(QUALITY_COL)[names(QUALITY_COL) %in% unique(d$checkv_quality)]
qual <- d |> mutate(checkv_quality = factor(checkv_quality, levels = present)) |>
  count(host_phylum, checkv_quality, name = "n")

p_cnt <- ggplot(cnt, aes(n, host_phylum)) +
  geom_segment(aes(x = 1, xend = n, yend = host_phylum),
               linewidth = 0.3, colour = "#CFCFCF") +
  geom_point(shape = 21, size = 1.8, stroke = 0.2,
             fill = "#6F6F6F", colour = "black") +
  scale_x_log10(labels = comma, breaks = c(1, 10, 100, 1000),
                expand = expansion(mult = c(0.02, 0.10))) +
  labs(x = "Number of vOTUs (log scale)", y = NULL) +
  theme_eemc() + grid_x() + theme(plot.margin = margin(2, 5, 2, 2))

p_qual <- ggplot(qual, aes(n, host_phylum, fill = checkv_quality)) +
  geom_col(position = "fill", width = 0.7, linewidth = 0) +
  # the CheckV quality key is shown once, beside the pie in panel b
  scale_fill_manual(values = QUALITY_COL, limits = present, guide = "none") +
  scale_x_continuous(labels = percent_format(scale = 100, suffix = ""),
                     breaks = c(0, .25, .5, .75, 1),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Proportion (%)", y = NULL) +
  theme_eemc() + grid_x() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank(), plot.margin = margin(2, 5, 2, 2))

save_panel(p_cnt + p_qual + plot_layout(widths = c(1, 1.02)),
           "Fig1e_phylum", 128, 72)
print(cnt |> arrange(desc(n)) |> mutate(novel = round(novel, 1)) |> head(5))
