# Fig. 5c - how similar the leads are to proteins already characterised.
# The distribution shows whether the prioritised set is simply rediscovering
# well-characterised sequences, which the score is not designed to avoid and
# which therefore has to be reported rather than assumed.
source("scripts/load_data.R")

L <- read_tsv("data/endolysin_leads_dedup95.tsv", show_col_types = FALSE) |>
  mutate(band = ifelse(score >= 8, "Top-scoring leads (score \u2265 8)", "Remaining leads"),
         band = factor(band, levels = c("Remaining leads", "Top-scoring leads (score \u2265 8)")),
         ident = ifelse(is.na(identity_to_known_pct), 0, identity_to_known_pct))

# Not olive: panel b already uses olive for a scoring term that adds points,
# and the two would read as one encoding.
BAND <- c("Remaining leads" = "#D2D2D2",
          "Top-scoring leads (score \u2265 8)" = NOVEL)

p_hist <- ggplot(L, aes(ident, fill = band)) +
  geom_histogram(binwidth = 5, colour = "white", linewidth = 0.12,
                 position = "stack") +
  geom_vline(xintercept = 50, linetype = "dashed", linewidth = 0.3,
             colour = RULE) +
  scale_fill_manual(values = BAND, name = NULL) +
  scale_x_continuous(breaks = pretty_breaks(6)) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Identity to closest known viral protein (%)", y = "Leads") +
  theme_eemc() + grid_y() +
  legend_inside(0.99, 0.99, just = c("right", "top"))

# where a lead has no match at all it is plotted at zero; state how many
n0 <- sum(is.na(L$identity_to_known_pct))
p_box <- ggplot(L, aes(band, ident, fill = band)) +
  geom_violin(colour = "black", linewidth = 0.2, width = 0.85, scale = "width") +
  geom_boxplot(width = 0.16, outlier.shape = NA, linewidth = 0.2, fill = "white") +
  scale_fill_manual(values = BAND, guide = "none") +
  scale_x_discrete(labels = c("Remaining", "Top-scoring")) +
  labs(x = NULL, y = "Identity (%)") +
  theme_eemc() + grid_y()

save_panel(p_hist + p_box + plot_layout(widths = c(1, 0.44)),
           "Fig5c_identity", 110, 50)

cat("leads with no viral match (plotted at 0):", n0, "\n")
print(L |> group_by(band) |> summarise(n = n(),
      median_identity = round(median(ident), 1),
      below50 = sprintf("%.1f%%", 100 * mean(ident < 50)), .groups = "drop"))
