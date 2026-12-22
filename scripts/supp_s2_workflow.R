# Supplementary Fig. 2 - the full pipeline, with the count at every step.
# The main-text panels show pieces of this; a reader reconstructing the study
# needs the whole chain, including the steps that removed data.
source("scripts/load_data.R")
suppressMessages(library(ggforce))

L  <- read_tsv("data/endolysin_ranking_all.tsv", show_col_types = FALSE)
LD <- read_tsv("data/endolysin_leads_dedup95.tsv", show_col_types = FALSE)
TR <- read_tsv("data/trimmed_locus_map_all.tsv", show_col_types = FALSE)

box <- function(x, y, w, h, lab, fill, size = 1.95) {
  d <- data.frame(x = x + c(-1, 1, 1, -1) * w / 2,
                  y = y + c(-1, -1, 1, 1) * h / 2)
  list(geom_shape(data = d, aes(x, y), radius = unit(0.9, "mm"), fill = fill,
                  colour = "black", linewidth = 0.22, inherit.aes = FALSE),
       annotate("text", x = x, y = y, label = lab, size = size,
                family = "Arial", lineheight = 1.02))
}
seg <- function(x, xend, y, yend, ...) annotate("segment", x = x, xend = xend,
       y = y, yend = yend, linewidth = 0.22, ...)
arw <- arrow(length = unit(1.1, "mm"), type = "closed")
note <- function(x, y, lab) annotate("text", x = x, y = y, label = lab,
       size = 1.65, family = "Arial", hjust = 0, colour = "grey25",
       lineheight = 1.02)

W <- 2.3; H <- 0.52; X <- 1.55

p <- ggplot() +
  box(X, 9.3, W, H, sprintf("Genomes  (%s)\n7 habitats + Pink Lake",
                            comma(nrow(TIER_A))), "#FFFFFF") +
  seg(X, X, 9.04, 8.72, arrow = arw) +
  note(X + 1.35, 8.88, "geNomad + VirSorter2 + PhiSpy\nPfam-A 38.2 on every genome") +
  box(X, 8.46, W, H, sprintf("Merged prophage loci  (%s)",
                             comma(n_distinct(TR$parent_locus_id))), "#E6E6E6") +
  seg(X, X, 8.20, 7.88, arrow = arw) +
  note(X + 1.35, 8.04, "CheckV 1.1.1, trimmed to the viral region") +
  box(X, 7.62, W, H, sprintf("Refined loci  (%s)\n%.1f%% of sequence was host",
                             comma(nrow(TR)),
                             100 * sum(TR$bp_removed) / sum(TR$parent_length)),
      "#E6E6E6") +
  seg(X, X, 7.36, 7.04, arrow = arw) +
  note(X + 1.35, 7.20, "BLASTn + anicalc/aniclust, 95% ANI / 85% AF") +
  box(X, 6.78, W, H, sprintf("vOTUs  (%s)\n%s with no match in either reference",
                             comma(sum(LOCI$is_votu_rep == "yes")),
                             comma(sum(LOCI$is_votu_rep == "yes" &
                                       LOCI$novel_vs_all == "yes"))), "#E6E6E6") +
  seg(X, X, 6.52, 6.20, arrow = arw) +
  note(X + 1.35, 6.36, "52-family PG-hydrolase panel\ninside trimmed viral regions only") +
  box(X, 5.94, W, H, sprintf("Endolysin candidates  (%s)", comma(nrow(L))),
      "#E6E6E6") +
  seg(X, X, 5.68, 5.36, arrow = arw) +
  note(X + 1.35, 5.52, "DIAMOND novelty, hmmalign catalytic sites\nProstT5+Foldseek, MMseqs2 95% / 70%") +
  box(X, 5.10, W, H, "Composite score", "#E9E9C6") +
  seg(X, X, 4.84, 4.52, arrow = arw) +
  note(X + 1.35, 4.68, "one representative per 95% cluster") +
  box(X, 4.26, W, H, sprintf("Distinct leads  (%s)\n%s scoring \u2265 8",
                             comma(nrow(LD)), comma(sum(LD$score >= 8))),
      "#FFFFFF") +
  coord_cartesian(xlim = c(0.3, 5.05), ylim = c(3.9, 9.7)) +
  theme_void()

save_svg(p, "supp/SuppFig2_workflow.svg", 150, 128)
