# Fig. 1d - species-level clustering of the prophage loci and their novelty
# against the two viral reference sets. The vOTU box feeds down into the same
# junction as the reference databases, so a single clustering step is shown
# producing both comparison counts.
source("scripts/load_data.R")
suppressMessages(library(ggforce))

reps   <- LOCI |> filter(is_votu_rep == "yes")
n_loci <- nrow(LOCI); n_votu <- nrow(reps)
n_ref  <- sum(reps$novel_vs_refseq   == "yes")
n_inph <- sum(reps$novel_vs_inphared == "yes")
n_all  <- sum(reps$novel_vs_all      == "yes")
pc     <- function(x) sprintf("%.2f%%", 100 * x / n_votu)

# Rounded boxes, matching the corner style used in the other flow panels.
rbox <- function(x, y, w, h, lab, fill) {
  d <- data.frame(x = x + c(-1, 1, 1, -1) * w/2,
                  y = y + c(-1, -1, 1, 1) * h/2)
  list(geom_shape(data = d, aes(x, y), radius = unit(1.1, "mm"),
                  fill = fill, colour = "black", linewidth = 0.25,
                  inherit.aes = FALSE),
       annotate("text", x = x, y = y, label = lab, size = 2.0,
                family = "Arial", lineheight = 1.05))
}
seg <- function(x, xend, y, yend, ...) annotate("segment", x = x, xend = xend,
       y = y, yend = yend, linewidth = 0.25, ...)
arw <- arrow(length = unit(1.3, "mm"), type = "closed")

JX <- 3.55   # the vertical spine everything joins

p <- ggplot() +
  rbox(1.0, 3.45, 1.7, 0.8, paste0("Prophage loci\n(", comma(n_loci), ")"), "#FFFFFF") +
  seg(1.9, 2.63, 3.45, 3.45, arrow = arw) +
  annotate("text", x = 2.33, y = 3.83, label = "95% ANI\n85% AF",
           size = 1.9, family = "Arial", lineheight = 1.0) +
  rbox(JX, 3.45, 1.7, 0.8, paste0("vOTUs\n(", comma(n_votu), ")"), "#FFFFFF") +

  # spine down from the vOTUs box into the junction
  seg(JX, JX, 3.05, 1.62) +

  rbox(1.15, 2.55, 1.75, 0.66, "RefSeq viral\n(19,621)", "#E4E4E4") +
  rbox(1.15, 1.70, 1.75, 0.66, "INPHARED\n(30,387)",     "#E4E4E4") +
  seg(2.03, 2.75, 2.55, 2.55) + seg(2.75, 2.75, 2.55, 2.15) +
  seg(2.03, 2.75, 1.70, 1.70) + seg(2.75, 2.75, 1.70, 2.15) +
  seg(2.75, JX, 2.15, 2.15) +
  annotate("text", x = 3.05, y = 1.87, label = "95% ANI\n85% AF",
           size = 1.9, family = "Arial", lineheight = 1.0, hjust = 1) +
  seg(JX, JX, 1.62, 1.32, arrow = arw) +

  rbox(2.10, 0.92, 2.20, 0.62,
       paste0("No match vs RefSeq\n", comma(n_ref), "  (", pc(n_ref), ")"), NOVEL_PALE) +
  rbox(4.55, 0.92, 2.20, 0.62,
       paste0("No match vs INPHARED\n", comma(n_inph), "  (", pc(n_inph), ")"), NOVEL_PALE) +
  seg(2.10, 4.55, 1.32, 1.32) +
  seg(2.10, 2.10, 1.32, 1.23) + seg(4.55, 4.55, 1.32, 1.23) +

  annotate("segment", x = 0.2, xend = 5.7, y = 0.42, yend = 0.42, linewidth = 0.3) +
  annotate("text", x = 2.95, y = 0.20,
           label = paste0(comma(n_all), " (", pc(n_all),
                          ") vOTUs not matched to any reference"),
           size = 2.0, family = "Arial") +
  coord_cartesian(xlim = c(0.12, 5.72), ylim = c(0.05, 3.98)) +
  theme_void()

save_panel(p, "Fig1d_clustering", 84, 50)
cat(sprintf("loci %s -> vOTUs %s | novel RefSeq %s (%s), INPHARED %s (%s), both %s (%s)\n",
            comma(n_loci), comma(n_votu), comma(n_ref), pc(n_ref),
            comma(n_inph), pc(n_inph), comma(n_all), pc(n_all)))
