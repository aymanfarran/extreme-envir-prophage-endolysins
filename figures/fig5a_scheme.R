# Fig. 5a - how a candidate becomes a ranked lead.
# No classifier is trained: there is no labelled set of experimentally verified endolysins
# at a comparable scale, so a model would be fitting a proxy. The score is an
# explicit weighted sum of evidence, which is auditable in a way a network is
# not.
source("scripts/load_data.R")
suppressMessages(library(ggforce))

L <- read_tsv("data/endolysin_leads_dedup95.tsv", show_col_types = FALSE)
A <- read_tsv("data/endolysin_ranking_all.tsv", show_col_types = FALSE)

rbox <- function(x, y, w, h, lab, fill, size = 2.0, lwd = 0.25) {
  d <- data.frame(x = x + c(-1, 1, 1, -1) * w / 2,
                  y = y + c(-1, -1, 1, 1) * h / 2)
  list(geom_shape(data = d, aes(x, y), radius = unit(1.0, "mm"),
                  fill = fill, colour = "black", linewidth = lwd,
                  inherit.aes = FALSE),
       annotate("text", x = x, y = y, label = lab, size = size,
                family = "Arial", lineheight = 1.05))
}
seg <- function(x, xend, y, yend, ...) annotate("segment", x = x, xend = xend,
       y = y, yend = yend, linewidth = 0.25, ...)
arw <- arrow(length = unit(1.2, "mm"), type = "closed")

p <- ggplot() +
  rbox(1.42, 4.42, 2.70, 0.56, paste0("Candidates  (", comma(nrow(A)), ")"),
       "#FFFFFF", lwd = 0.7) +
  seg(1.42, 1.42, 4.14, 3.85, arrow = arw) +
  rbox(1.42, 3.57, 2.70, 0.56, "Inside a viral region", "#E6E6E6") +
  seg(1.42, 1.42, 3.29, 3.00, arrow = arw) +
  rbox(1.42, 2.72, 2.70, 0.56, "Composite score", "#E9E9C6") +
  seg(1.42, 1.42, 2.44, 2.15, arrow = arw) +
  rbox(1.42, 1.87, 2.70, 0.56, "One lead per 95% cluster", "#E6E6E6") +
  seg(1.42, 1.42, 1.59, 1.30, arrow = arw) +
  rbox(1.42, 1.02, 2.70, 0.56, paste0("Distinct leads  (", comma(nrow(L)), ")"),
       "#FFFFFF", lwd = 0.7) +
  scale_x_continuous(limits = c(0.03, 2.81)) +
  scale_y_continuous(limits = c(0.68, 5.02)) +
  theme_void()

save_panel(p, "Fig5a_scheme", 55, 49)
cat("candidates", nrow(A), "-> leads", nrow(L), "\n")
