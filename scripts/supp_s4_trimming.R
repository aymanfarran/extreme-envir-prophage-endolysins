# Supplementary Fig. 4 - what the CheckV trim removed.
# The consensus callers define generous boundaries, so loci carried host DNA
# that put host autolysins into the endolysin set. This is the evidence that
# the correction worked, and how much it changed.
source("scripts/load_data.R")

trim <- read_tsv("data/trimmed_locus_map_all.tsv", show_col_types = FALSE)
pre <- read_tsv("data/master_locus_table.tsv", show_col_types = FALSE) |>
  transmute(parent_locus_id = locus_id, contamination = as.numeric(contamination))
before <- trim |>
  left_join(pre, by = "parent_locus_id") |>
  transmute(locus_id = trimmed_locus_id, contamination,
            length = as.numeric(parent_length), stage = "Before trimming")
after <- LOCI |> transmute(locus_id, contamination, length = as.numeric(length),
                           stage = "After trimming")
both <- bind_rows(before, after) |>
  mutate(stage = factor(stage, levels = c("Before trimming", "After trimming")))

STG <- c("Before trimming" = unname(QUALITY_COL["Low-quality"]),
         "After trimming"  = unname(QUALITY_COL["High-quality"]))

cls <- trim |> count(trim_class, name = "n") |>
  mutate(trim_class = recode(trim_class, whole = "No host called",
                             trimmed = "Trimmed to viral region"))
p_cls <- ggplot(cls, aes(n, fct_reorder(trim_class, n))) +
  geom_col(width = 0.6, fill = COUNT_BAR, linewidth = 0) +
  geom_text(aes(label = comma(n)), hjust = -0.15, size = 2.0, family = "Arial") +
  scale_x_continuous(labels = comma, expand = expansion(mult = c(0, 0.26))) +
  labs(x = "Loci", y = NULL) + theme_eemc() + grid_x()

p_bp <- ggplot(filter(trim, trim_class == "trimmed"),
               aes(bp_removed / 1000)) +
  geom_histogram(bins = 40, fill = unname(STG[1]), colour = "white",
                 linewidth = 0.12) +
  scale_x_log10(labels = comma) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Host sequence removed (kb, log scale)", y = "Loci") +
  theme_eemc() + grid_y()

p_con <- ggplot(both, aes(stage, contamination, fill = stage)) +
  geom_violin(colour = "black", linewidth = 0.2, width = 0.8, scale = "width") +
  geom_boxplot(width = 0.14, outlier.shape = NA, linewidth = 0.2, fill = "white") +
  scale_fill_manual(values = STG, guide = "none") +
  scale_x_discrete(labels = function(x) sub(" ", "\n", x)) +
  labs(x = NULL, y = "CheckV contamination (%)") +
  theme_eemc() + grid_y()

p_len <- ggplot(both, aes(length / 1000, fill = stage)) +
  geom_density(alpha = 0.55, linewidth = 0.2, colour = "black") +
  scale_fill_manual(values = STG, name = NULL) +
  scale_x_log10(labels = comma) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(x = "Locus length (kb, log scale)", y = "Density") +
  theme_eemc() + grid_y() +
  theme(legend.position = "inside", legend.position.inside = c(0.78, 0.82))

fig <- (p_cls | p_bp) / (p_con | p_len) +
  plot_annotation(tag_levels = "a") & TAG
save_svg(fig, "supp/SuppFig4_trimming.svg", 180, 116)
cat("median bp removed (trimmed loci):",
    comma(median(trim$bp_removed[trim$trim_class == "trimmed"])), "\n")
print(both |> group_by(stage) |> summarise(
  n = n(), median_contam = round(median(contamination, na.rm = TRUE), 2),
  q3_contam = round(quantile(contamination, .75, na.rm = TRUE), 2),
  median_kb = round(median(length) / 1000, 1), .groups = "drop"))
