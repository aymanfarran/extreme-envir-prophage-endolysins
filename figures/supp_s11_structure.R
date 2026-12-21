# Supplementary Fig. 11 - structural matches from ProstT5 + Foldseek.
# Fig. 4 gives structural novelty +1.5, and the strip shows every top lead has a
# PDB match; this is the distribution behind that, and who the 106 leads with no
# match are.
source("scripts/load_data.R")

S <- read_tsv("data/structure_best.tsv", show_col_types = FALSE)
R <- read_tsv("data/endolysin_ranking_all.tsv", show_col_types = FALSE) |>
  select(-best_pdb, -pdb_evalue) |>
  left_join(S, by = "protein_id") |>
  mutate(family = sub(";.*", "", catalytic_family),
         hit = !is.na(best_pdb))

p_ev <- ggplot(filter(R, hit), aes(-log10(pmax(evalue, 1e-300)))) +
  geom_histogram(bins = 40, fill = COUNT_BAR, colour = "white", linewidth = 0.12) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.08))) +
  labs(x = expression(-log[10]~"E-value of best structural match"), y = "Proteins") +
  theme_eemc() + grid_y()

p_id <- ggplot(filter(R, hit), aes(fident * 100)) +
  geom_histogram(bins = 40, fill = COUNT_BAR, colour = "white", linewidth = 0.12) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Sequence identity to best structural match (%)", y = "Proteins") +
  theme_eemc() + grid_y()

TOPF <- R |> count(family, sort = TRUE) |> head(8) |> pull(family)
p_fam <- R |> filter(family %in% TOPF) |> group_by(family) |>
  summarise(no_hit = 100 * mean(!hit), n = n(), .groups = "drop") |>
  ggplot(aes(no_hit, fct_reorder(family, no_hit))) +
  geom_col(width = 0.66, fill = COUNT_BAR, linewidth = 0) +
  geom_text(aes(label = sprintf("%.1f%%", no_hit)), hjust = -0.15,
            size = 1.9, family = "Arial") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.22))) +
  labs(x = "Candidates with no structural match (%)", y = NULL) +
  theme_eemc() + grid_x()

p_sc <- ggplot(R, aes(hit, score, fill = hit)) +
  geom_violin(colour = "black", linewidth = 0.2, width = 0.8, scale = "width") +
  geom_boxplot(width = 0.14, outlier.shape = NA, linewidth = 0.2, fill = "white") +
  scale_fill_manual(values = c(`TRUE` = "#D2D2D2", `FALSE` = PRESENT),
                    guide = "none") +
  scale_x_discrete(labels = c(`TRUE` = "PDB match", `FALSE` = "No match")) +
  labs(x = NULL, y = "Composite score") +
  theme_eemc() + grid_y()

# The released criterion counts any Foldseek hit at E <= 10, which is permissive.
# These two panels show what a confidence threshold would cost: how many
# candidates keep a match, and how much of the shortlist survives rescoring once
# the ones that lose it collect the +1.5 for having no structural match. A
# candidate keeps its match if any hit passes, so the coverage requirement is
# read across the whole hit table rather than the best hit alone.
SENS <- read_tsv("data/structure_cutoff_sensitivity.tsv", show_col_types = FALSE) |>
  mutate(coverage = factor(coverage, levels = c("any coverage",
                                                "≥ 50% query coverage",
                                                "≥ 70% query coverage")))
COVCOL <- c("any coverage" = "#D2D2D2",
            "≥ 50% query coverage" = NOVEL,
            "≥ 70% query coverage" = PRESENT)

sens_panel <- function(measure_name, ylab, show_legend) {
  d <- SENS |> filter(measure == measure_name)
  ggplot(d, aes(evalue_cutoff, pct, colour = coverage, group = coverage)) +
    geom_line(linewidth = 0.4) +
    geom_point(size = 0.7, stroke = 0) +
    scale_x_log10(breaks = c(1e-20, 1e-15, 1e-10, 1e-5, 1, 10),
                  labels = c("-20", "-15", "-10", "-5", "0", "1")) +
    scale_y_continuous(limits = c(0, 100),
                       expand = expansion(mult = c(0.02, 0.06))) +
    scale_colour_manual(values = COVCOL, name = NULL,
                        guide = if (show_legend) "legend" else "none") +
    annotate("segment", x = 1e-3, xend = 1e-3, y = 0, yend = 100,
             linetype = "dashed", linewidth = 0.3, colour = RULE) +
    # plain text rather than plotmath: a plotmath subscript renders at ~70%
    # of the base size, which falls under the 5 pt floor, and its spacing is
    # drawn in a second font
    labs(x = "Foldseek E-value cutoff, log10", y = ylab) +
    theme_eemc() + grid_y() +
    (if (show_legend) legend_below() else NULL)
}

p_cut  <- sens_panel("Candidates with a structural match",
                     "Candidates with a match (%)", TRUE)
p_rank <- sens_panel("Top-105 shortlist retained",
                     "Top-105 leads retained (%)", FALSE)

fig <- (p_ev | p_id) / (p_fam | p_sc) / (p_cut | p_rank) +
  plot_annotation(tag_levels = "a") & TAG
save_svg(fig, "supp/SuppFig11_structure.svg", 180, 166)
cat("with structural match:", sum(R$hit), "of", nrow(R),
    sprintf("(%.1f%%)\n", 100 * mean(R$hit)))
print(R |> group_by(hit) |> summarise(n = n(), median_score = median(score),
                                      .groups = "drop"))
