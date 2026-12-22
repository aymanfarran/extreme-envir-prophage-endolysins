# Fig. 4c - novelty of endolysin clusters by family, at both clustering
# thresholds. Two stacked sub-panels, each pairing the matched/unmatched
# proportion with the total count.
source("scripts/load_data.R")

d <- read_tsv("data/protein_sets.tsv", show_col_types = FALSE) |>
  mutate(best_id = pmax(identity_refseq, identity_inphared, na.rm = TRUE),
         known = !is.na(best_id) & best_id >= 50,
         family = sub(";.*", "", catalytic_family))

GRP <- novelty_pal("Reference-matched", "No reference match")

top8 <- function(col) {
  d |> group_by(.data[[col]]) |>
    summarise(family = names(sort(table(family), decreasing = TRUE))[1],
              .groups = "drop") |>
    count(family, sort = TRUE) |> head(8) |> pull(family)
}
FAMS   <- union(top8("cluster95"), top8("cluster70"))
FAMCOL <- if (length(FAMS) <= 8) taxon_pal(FAMS) else
  c(taxon_pal(FAMS[1:8]), setNames(rep(PALE, length(FAMS) - 8), FAMS[-(1:8)]))

sub_panel <- function(col, xlab) {
  cl <- d |> group_by(.data[[col]]) |>
    summarise(family = names(sort(table(family), decreasing = TRUE))[1],
              known = any(known), .groups = "drop")
  tot <- cl |> count(family, name = "n") |> arrange(desc(n)) |> head(8)
  ORD <- rev(tot$family)
  tot <- tot |> mutate(family = factor(family, levels = ORD))
  prop <- cl |> filter(family %in% ORD) |>
    mutate(group = factor(ifelse(known, "Reference-matched", "No reference match"),
                          levels = names(GRP)),
           family = factor(family, levels = ORD)) |>
    count(family, group, name = "n")

  p1 <- ggplot(prop, aes(n, family, fill = group)) +
    geom_col(position = position_fill(reverse = TRUE), width = 0.68, linewidth = 0) +
    # reference match is keyed once, on panel a's rings
    scale_fill_manual(values = GRP, guide = "none") +
    scale_x_continuous(labels = percent_format(scale = 100, suffix = ""),
                       breaks = c(0, .25, .5, .75, 1),
                       expand = expansion(mult = c(0, 0.02))) +
    labs(x = xlab, y = NULL) + theme_eemc() + grid_x() +
    theme(plot.margin = margin(2, 5, 2, 2))

  p2 <- ggplot(tot, aes(n, family, fill = family)) +
    geom_col(width = 0.68, linewidth = 0) +
    scale_fill_manual(values = FAMCOL, guide = "none") +
    geom_text(aes(label = comma(n)), hjust = -0.18, size = 1.9, family = "Arial") +
    scale_x_continuous(breaks = pretty_breaks(2),
                       expand = expansion(mult = c(0, 0.22))) +
    labs(x = "Total count", y = NULL) + theme_eemc() + grid_x() +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.line.y = element_blank(), plot.margin = margin(2, 2, 2, 3))

  p1 + p2 + plot_layout(widths = c(1, 0.72))
}

top <- sub_panel("cluster95", "Proportion of 95% clusters (%)")
bot <- sub_panel("cluster70", "Proportion of 70% clusters (%)")

save_panel(top / bot, "Fig4c_family_novelty", 96, 80)

for (col in c("cluster95", "cluster70")) {
  cl <- d |> group_by(.data[[col]]) |>
    summarise(family = names(sort(table(family), decreasing = TRUE))[1],
              known = any(known), .groups = "drop")
  cat("\n", col, ": ", nrow(cl), " clusters, ",
      sprintf("%.1f%% novel\n", 100 * mean(!cl$known)), sep = "")
}
