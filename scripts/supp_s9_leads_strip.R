# Supplementary Fig. 9 - every lead scoring 8 or above, as a compact strip.
# Fig. 5d shows the top 25 because that is what fits with per-lead labels; the
# defensible shortlist is the whole score >= 8 set, so this panel shows all of
# them without labels. Leads are ordered by score; Pink Lake leads are ticked.
source("scripts/load_data.R")
suppressMessages(library(patchwork))
suppressMessages(library(ggnewscale))

L <- read_tsv("data/endolysin_leads_dedup95.tsv", show_col_types = FALSE) |>
  filter(score >= 8) |>
  arrange(desc(score), catalytic_family) |>
  mutate(i = row_number(), ours = grepl("^PL", genome))

TOPF <- L |> count(catalytic_family, sort = TRUE) |> head(7) |> pull(catalytic_family)
FAMCOL <- taxon_pal(TOPF, other = "Other")

rowtile <- function(d, values, name, order) {
  list(geom_tile(data = d, aes(i, row, fill = value), colour = NA),
       scale_fill_manual(values = values, name = name, na.translate = FALSE,
                         guide = guide_legend(order = order, ncol = 1,
                                              keyheight = unit(2.2, "mm"))))
}

mk <- function(rowname, value) tibble(i = L$i, row = rowname, value = value)

d_fam <- mk("Family", ifelse(L$catalytic_family %in% TOPF,
                             L$catalytic_family, "Other"))
d_hab <- mk("Habitat", as.character(L$habitat))
d_ev  <- bind_rows(
  mk("Catalytic residues", recode(L$catalytic_verdict, INTACT = "Yes",
                              PARTIAL = "Partial", DEGRADED = "No")),
  mk("Lysis cassette", ifelse(as.numeric(L$lysis_context_score) > 0, "Yes", "No")),
  mk("Modular", ifelse(L$modular == "yes", "Yes", "No")),
  mk("No PDB structural match", ifelse(L$best_pdb == "" | is.na(L$best_pdb), "Yes", "No")))

ROWS <- rev(c("Family", "Habitat", "Catalytic residues", "Lysis cassette",
              "Modular", "No PDB structural match"))
d_fam$row <- factor(d_fam$row, levels = ROWS)
d_hab$row <- factor(d_hab$row, levels = ROWS)
d_ev$row  <- factor(d_ev$row,  levels = ROWS)

p_bar <- ggplot(L, aes(i, score)) +
  geom_segment(aes(xend = i, y = 8, yend = score), linewidth = 0.28,
               colour = COUNT_BAR) +
  geom_point(size = 0.35, colour = "#4D4D4D") +
  geom_point(data = filter(L, ours), aes(i, score + 0.45), shape = 25,
             size = 1.0, fill = OURS, colour = OURS) +
  scale_y_continuous(breaks = c(8, 9, 10), limits = c(7.9, 11.2),
                     expand = expansion(mult = c(0, 0))) +
  scale_x_continuous(expand = expansion(mult = c(0.004, 0.004))) +
  labs(x = NULL, y = "Score") +
  theme_eemc() + grid_y() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line.x = element_blank(), plot.margin = margin(2, 2, 0, 2))

p_tile <- ggplot() +
  rowtile(d_fam, FAMCOL, "Family", 1) + new_scale_fill() +
  rowtile(d_hab, HABITAT_COL, "Habitat", 2) + new_scale_fill() +
  rowtile(d_ev, EVIDENCE_COL,
          "Evidence", 3) +
  scale_x_continuous(expand = expansion(mult = c(0.004, 0.004))) +
  scale_y_discrete(expand = expansion(mult = c(0, 0))) +
  labs(x = paste0("Leads scoring \u2265 8, ranked  (n = ", nrow(L), ")"), y = NULL) +
  theme_eemc() +
  theme(axis.text.x = element_blank(), axis.ticks = element_blank(),
        axis.line = element_blank(),
        axis.text.y = element_text(size = 5.4),
        plot.margin = margin(0, 2, 2, 2))

fig <- p_bar / p_tile + plot_layout(heights = c(0.34, 1)) & TAG
save_svg(fig, "supp/SuppFig9_leads_strip.svg", 168, 62)

cat("\nleads >= 8:", nrow(L), "| Pink Lake:", sum(L$ours), "\n")
print(L |> count(catalytic_family, sort = TRUE) |> head(6))
print(L |> count(habitat, sort = TRUE))
