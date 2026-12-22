# Fig. 1b - how the catalogue was assembled, and the CheckV quality of what came
# out. The collection boxes are drawn as rounded rectangles rather than database
# cylinders so that the whole panel remains editable vector text.
#
# The consensus and the refined catalogue are different counts and the flow shows
# both: the three-caller merge yields 8,554 loci, and CheckV refinement returns
# 8,577 because 23 parent loci each resolve into two separate viral segments.
# Both are read from the trimmed locus map rather than typed in, so the panel
# cannot drift from the table.
source("scripts/load_data.R")

TRIM <- read_tsv("data/trimmed_locus_map_all.tsv", show_col_types = FALSE)
N_CONSENSUS <- n_distinct(TRIM$parent_locus_id)
N_REFINED   <- nrow(LOCI)
stopifnot(nrow(TRIM) == N_REFINED, N_CONSENSUS <= N_REFINED)

# A source contributing no genomes must render as 0 rather than an empty label,
# so index with a default instead of coalesce.
n_src <- TIER_A |> count(source)
n_of <- function(s) { v <- n_src$n[n_src$source == s]; if (length(v)) v else 0L }

box <- function(x, y, w, h, lab, n, fill, lwd = 0.25) {
  list(
    annotate("rect", xmin = x - w/2, xmax = x + w/2, ymin = y - h/2, ymax = y + h/2,
             fill = fill, colour = "black", linewidth = lwd),
    annotate("text", x = x, y = y + h*0.15, label = lab,
             size = 2.0, family = "Arial", lineheight = 0.9),
    annotate("text", x = x, y = y - h*0.27, label = paste0("n = ", comma(n)),
             size = 2.0, family = "Arial", fontface = "bold")
  )
}

arrow_s <- arrow(length = unit(1.4, "mm"), type = "closed")

flow <- ggplot() +
  box(1.0, 3.22, 1.84, 0.78, "Public\nMAGs",            n_of("Public MAGs"),
      unname(SOURCE_TINT["Public MAGs"])) +
  box(3.0, 3.22, 1.84, 0.78, "Public isolate\ngenomes", n_of("Public isolate genomes"),
      unname(SOURCE_TINT["Public isolate genomes"])) +
  box(5.0, 3.22, 1.84, 0.78, "Pink Lake\nisolates",     n_of("Pink Lake (this study)"),
      unname(SOURCE_TINT["Pink Lake (this study)"]), lwd = 0.8) +
  annotate("segment", x = 1, xend = 1, y = 2.83, yend = 2.56, linewidth = 0.25) +
  annotate("segment", x = 3, xend = 3, y = 2.83, yend = 2.56, linewidth = 0.25) +
  annotate("segment", x = 5, xend = 5, y = 2.83, yend = 2.56, linewidth = 0.25) +
  annotate("segment", x = 1, xend = 5, y = 2.56, yend = 2.56, linewidth = 0.25) +
  annotate("segment", x = 3, xend = 3, y = 2.56, yend = 2.29, linewidth = 0.25,
           arrow = arrow_s) +
  box(3.0, 1.87, 4.3, 0.84,
      "Merged predictions\n\u2265 50% reciprocal overlap",
      N_CONSENSUS, "#FFFFFF") +
  annotate("segment", x = 3, xend = 3, y = 1.45, yend = 1.17, linewidth = 0.25,
           arrow = arrow_s) +
  box(3.0, 0.75, 4.3, 0.84,
      "CheckV boundary refinement\n(host sequence removed)",
      N_REFINED, "#FFFFFF") +
  annotate("text", x = 3, y = 0.13,
           label = paste0("refined prophage loci in ",
                          comma(n_distinct(LOCI$genome)), " genomes"),
           size = 2.0, family = "Arial") +
  scale_x_continuous(limits = c(0.05, 5.95)) +
  scale_y_continuous(limits = c(0.00, 3.68)) +
  theme_void()

q <- LOCI |> count(checkv_quality) |>
  mutate(checkv_quality = factor(checkv_quality,
           levels = c("Complete", "High-quality", "Medium-quality",
                      "Low-quality", "Not-determined")),
         pct = 100 * n / sum(n)) |>
  arrange(checkv_quality)


pie <- ggplot(q, aes(x = "", y = n, fill = checkv_quality)) +
  geom_col(width = 1, colour = "white", linewidth = 0.3) +
  coord_polar("y", start = 0, direction = -1) +
  scale_fill_manual(values = QUALITY_COL, name = "CheckV quality") +
  geom_text(aes(label = ifelse(pct >= 4, comma(n), "")),
            position = position_stack(vjust = 0.5),
            size = 2.0, family = "Arial") +
  theme_void(base_family = "Arial") + legend_right(size = 6.2, key = 2.8)

save_panel(flow + pie + plot_layout(widths = c(1.22, 1)), "Fig1b_workflow", 132, 54)
cat("consensus loci:", comma(N_CONSENSUS), "-> refined:", comma(N_REFINED),
    "(", N_REFINED - N_CONSENSUS, "parent loci yielded a second segment )\n")
print(q)
