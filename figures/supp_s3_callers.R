# Supplementary Fig. 3 - agreement between the three prophage callers.
# The consensus keeps any locus a caller reports, so how often the callers
# agree is a robustness question the main text asserts rather than shows.
source("scripts/load_data.R")

# one caller to three is an ordinal scale, drawn as the same indigo ramp
# the CheckV quality scale uses
CALLER_COL <- c("1" = "#E0E0E0", "2" = unname(TOL_MUTED["cyan"]),
                "3" = unname(TOL_MUTED["indigo"]))

d <- LOCI |> filter(!is.na(tools), tools != "NA") |>
  mutate(n_tools = as.integer(n_tools))

combo <- d |> count(tools, n_tools, name = "n") |> arrange(desc(n)) |>
  mutate(tools = factor(tools, levels = rev(tools)))

p_combo <- ggplot(combo, aes(n, tools, fill = factor(n_tools))) +
  geom_col(width = 0.7, linewidth = 0) +
  geom_text(aes(label = comma(n)), hjust = -0.15, size = 2.0, family = "Arial") +
  scale_fill_manual(values = CALLER_COL,
                    name = "Callers") +
  scale_x_continuous(labels = comma, expand = expansion(mult = c(0, 0.22))) +
  labs(x = "Prophage loci", y = NULL) +
  theme_eemc() + grid_x()

byhab <- d |> count(habitat, n_tools, name = "n")
p_hab <- ggplot(byhab, aes(n, fct_rev(habitat), fill = factor(n_tools))) +
  geom_col(position = position_fill(reverse = TRUE), width = 0.7, linewidth = 0) +
  scale_fill_manual(values = CALLER_COL,
                    name = "Callers") +
  scale_x_continuous(labels = percent_format(scale = 100, suffix = ""),
                     breaks = c(0, .5, 1), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Proportion of loci (%)", y = NULL) +
  theme_eemc() + grid_x()

# does multi-caller support track locus quality?
q <- d |> mutate(checkv_quality = factor(checkv_quality,
                   levels = names(QUALITY_COL))) |>
  filter(!is.na(checkv_quality)) |> count(n_tools, checkv_quality, name = "n")
present <- names(QUALITY_COL)[names(QUALITY_COL) %in% unique(as.character(q$checkv_quality))]
p_q <- ggplot(q, aes(factor(n_tools), n, fill = checkv_quality)) +
  geom_col(position = position_fill(reverse = TRUE), width = 0.66, linewidth = 0) +
  scale_fill_manual(values = QUALITY_COL, name = "CheckV quality", limits = present) +
  scale_y_continuous(labels = percent_format(scale = 100, suffix = ""),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Callers supporting the locus", y = "Proportion (%)") +
  theme_eemc() + grid_y()

fig <- (p_combo | p_hab) / p_q +
  plot_layout(heights = c(1, 0.85), guides = "collect") +
  plot_annotation(tag_levels = "a") & TAG
save_svg(fig, "supp/SuppFig3_callers.svg", 180, 120)
print(combo |> select(tools, n_tools, n))
