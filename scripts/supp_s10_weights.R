# Supplementary Fig. 10 - is the ranking an artefact of the chosen weights?
# The weights are set by judgement, not fitted, so the shortlist has to be shown
# to survive them being changed. Each criterion is dropped in turn, and the
# whole scheme is re-run with randomly perturbed weights.
source("scripts/load_data.R")
set.seed(1)

L <- read_tsv("data/endolysin_leads_dedup95.tsv", show_col_types = FALSE)

# rebuild the per-criterion contributions from the recorded breakdown
terms <- L |> select(protein_id, score, score_breakdown) |>
  separate_longer_delim(score_breakdown, ";") |>
  filter(score_breakdown != "") |>
  mutate(term = sub("[+-][0-9.]+$", "", score_breakdown),
         val  = as.numeric(sub("^.*?([+-][0-9.]+)$", "\\1", score_breakdown)))
stopifnot(all(abs((terms |> group_by(protein_id) |>
                     summarise(s = sum(val), .groups = "drop") |>
                     left_join(L, "protein_id") |>
                     mutate(d = s - score))$d) < 1e-6))

TOP_N <- sum(L$score >= 8)
base_top <- L |> slice_max(score, n = TOP_N, with_ties = FALSE) |> pull(protein_id)

# a. drop each criterion in turn
drop_one <- lapply(unique(terms$term), function(t) {
  s <- terms |> filter(term != t) |> group_by(protein_id) |>
    summarise(score = sum(val), .groups = "drop")
  keep <- s |> slice_max(score, n = TOP_N, with_ties = FALSE) |> pull(protein_id)
  tibble(term = t, retained = 100 * length(intersect(keep, base_top)) / TOP_N)
}) |> bind_rows() |> arrange(retained) |>
  mutate(label = SCORE_LABS[term],
         sign  = ifelse(term %in% SCORE_PENALTY, SCORE_SIGN[["penalty"]],
                        SCORE_SIGN[["credit"]]))
stopifnot(!any(is.na(drop_one$label)))

p_drop <- ggplot(drop_one, aes(retained, fct_inorder(label), fill = sign)) +
  geom_col(width = 0.66, linewidth = 0) +
  scale_fill_manual(values = setNames(c(PRESENT, COUNT_BAR), SCORE_SIGN),
                    breaks = unname(SCORE_SIGN), name = NULL) +
  geom_text(aes(label = sprintf("%.0f%%", retained)), hjust = -0.18,
            size = 1.9, family = "Arial") +
  scale_x_continuous(limits = c(0, 108), expand = expansion(mult = c(0, 0.02))) +
  labs(x = paste0("Top-", TOP_N, " retained with the criterion removed (%)"),
       y = NULL) +
  theme_eemc() + grid_x() + legend_below()

# b. perturb every weight by +/-50%, repeatedly
perturb <- vapply(seq_len(500), function(i) {
  f <- tibble(term = unique(terms$term),
              m = runif(length(unique(terms$term)), 0.5, 1.5))
  s <- terms |> left_join(f, by = "term") |> group_by(protein_id) |>
    summarise(score = sum(val * m), .groups = "drop")
  keep <- s |> slice_max(score, n = TOP_N, with_ties = FALSE) |> pull(protein_id)
  100 * length(intersect(keep, base_top)) / TOP_N
}, numeric(1))

p_perm <- ggplot(tibble(x = perturb), aes(x)) +
  geom_histogram(bins = 28, fill = COUNT_BAR, colour = "white", linewidth = 0.15) +
  geom_vline(xintercept = median(perturb), linetype = "dashed",
             linewidth = 0.3, colour = RULE) +
  annotate("text", x = median(perturb), y = Inf,
           label = sprintf("median %.0f%%", median(perturb)),
           hjust = 1.1, vjust = 1.4, size = 2.0, family = "Arial",
           colour = RULE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = paste0("Top-", TOP_N, " retained under randomly reweighted scores (%)"),
       y = "Replicates") +
  theme_eemc() + grid_y()

fig <- p_drop / p_perm + plot_layout(heights = c(1.1, 0.85)) +
  plot_annotation(tag_levels = "a") & TAG
save_svg(fig, "supp/SuppFig10_weights.svg", 140, 118)
cat(sprintf("perturbation: median %.1f%%  range %.1f-%.1f%%\n",
            median(perturb), min(perturb), max(perturb)))
print(drop_one |> select(label, retained))
