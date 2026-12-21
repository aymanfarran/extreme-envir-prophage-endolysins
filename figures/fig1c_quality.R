# Fig. 1c - quality metrics of the prophage loci, as violin+box summaries.
# Their N50 and contig count describe genome assemblies; the locus-level
# equivalents are length and gene count, and both are log10 scaled for the same
# reason theirs are - the raw distributions are long-tailed spikes.
#
# The violins run vertically in one row rather than stacked in five. Stacked,
# each distribution had to share the panel's height with four others and with
# its own axis, which left every violin about seven millimetres tall at print
# size. Turned on their side they share the panel's width instead, which is the
# dimension this figure has to spare.
source("scripts/load_data.R")

d <- LOCI |>
  transmute(
    `Completeness (%)`             = completeness,
    `Contamination (%)`            = contamination,
    `GC content (%)`               = gc_percent,
    "Locus length (kb, log10)"     = log10(length / 1000),
    "Genes per locus (log10)"      = log10(gene_count)
  ) |>
  pivot_longer(everything(), names_to = "metric", values_to = "value") |>
  filter(!is.na(value), is.finite(value)) |>
  mutate(metric = factor(metric, levels = names(METRIC_COL)))

# Two-line strip labels: at a fifth of the panel width the longer names do not
# fit on one line, and shrinking them below the axis text would look accidental.
WRAP <- c("Completeness\n(%)", "Contamination\n(%)", "GC content\n(%)",
          "Locus length\n(kb, log10)", "Genes per locus\n(log10)")
names(WRAP) <- names(METRIC_COL)

p <- ggplot(d, aes(x = 1, y = value, fill = metric)) +
  geom_violin(colour = "black", linewidth = 0.22, width = 1.0,
              scale = "width", trim = TRUE) +
  geom_boxplot(width = 0.17, outlier.shape = NA, linewidth = 0.22,
               fill = "white", colour = "black") +
  scale_fill_manual(values = METRIC_COL, guide = "none") +
  facet_wrap(~ metric, nrow = 1, scales = "free_y", strip.position = "bottom",
             labeller = labeller(metric = WRAP)) +
  scale_y_continuous(breaks = pretty_breaks(4)) +
  scale_x_continuous(expand = expansion(mult = c(0.06, 0.06))) +
  labs(x = NULL, y = NULL) +
  theme_eemc() + grid_y() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line.x = element_blank(),
        strip.background = element_blank(), strip.placement = "outside",
        strip.text = element_text(size = 6.0, colour = "black",
                                  lineheight = 0.95, margin = margin(t = 0.8)),
        # Each facet carries its own y axis, so the strip below it is only as
        # wide as the plotting area and the longer names were being cut off at
        # both ends. Unclipping lets a label run under its neighbour's axis,
        # which is empty space.
        strip.clip = "off",
        panel.spacing.x = unit(2.6, "mm"),
        axis.text.y = element_text(margin = margin(r = 1)),
        plot.margin = margin(2, 6, 2, 2))

save_panel(p, "Fig1c_quality", 104, 56)
