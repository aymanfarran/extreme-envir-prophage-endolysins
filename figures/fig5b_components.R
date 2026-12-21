# Fig. 5b - how much each criterion contributes, and where the leads fall.
# With an explicit score rather than a fitted model, the informative summary is
# what the score is actually made of.
source("scripts/load_data.R")

L <- read_tsv("data/endolysin_leads_dedup95.tsv", show_col_types = FALSE)

LABS <- SCORE_LABS
PENALTY <- SCORE_PENALTY

comp <- L |>
  select(protein_id, score, score_breakdown) |>
  separate_longer_delim(score_breakdown, ";") |>
  filter(score_breakdown != "") |>
  mutate(term = sub("[+-][0-9.]+$", "", score_breakdown),
         term = sub("_?$", "", term)) |>
  filter(term %in% names(LABS)) |>
  count(term, name = "n") |>
  mutate(label = LABS[term], pct = 100 * n / nrow(L),
         sign = ifelse(term %in% PENALTY, SCORE_SIGN[["penalty"]],
                       SCORE_SIGN[["credit"]])) |>
  arrange(pct) |>
  mutate(label = factor(label, levels = label))

p_comp <- ggplot(comp, aes(pct, label, fill = sign)) +
  geom_col(width = 0.68, linewidth = 0) +
  scale_fill_manual(values = setNames(c(PRESENT, COUNT_BAR), SCORE_SIGN),
                    breaks = unname(SCORE_SIGN), name = NULL) +
  geom_text(aes(label = sprintf("%.0f%%", pct)), hjust = -0.2,
            size = 1.9, family = "Arial") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.20))) +
  labs(x = "Leads carrying the criterion (%)", y = NULL) +
  theme_eemc() + grid_x() + legend_below()

p_dist <- ggplot(L, aes(score)) +
  geom_histogram(binwidth = 0.5, fill = COUNT_BAR, colour = "white",
                 linewidth = 0.15) +
  geom_vline(xintercept = 8, linetype = "dashed", linewidth = 0.3,
             colour = RULE) +
  annotate("text", x = 7.75, y = Inf,
           label = paste0("score \u2265 8\n", comma(sum(L$score >= 8)), " leads"),
           hjust = 1, vjust = 1.25, size = 1.9, family = "Arial",
           colour = RULE) +
  scale_x_continuous(breaks = pretty_breaks(6)) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Composite score", y = "Leads") +
  theme_eemc() + grid_y()

save_panel(p_comp + p_dist + plot_layout(widths = c(1, 0.85)),
           "Fig5b_components", 128, 58)
print(comp |> select(label, n, pct) |> arrange(desc(pct)))
