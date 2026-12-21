# Fig. 5d - the top-ranked distinct leads and the evidence behind each.
# The shortlist shows the evidence behind each lead rather than a single
# opaque rank. Evidence columns share one three-level scale so the panel reads
# as a matrix rather than six unrelated colour keys.
source("scripts/load_data.R")
suppressMessages(library(ggnewscale))

N <- 25
L <- read_tsv("data/endolysin_leads_dedup95.tsv", show_col_types = FALSE) |>
  arrange(desc(score)) |> head(N) |>
  mutate(short = make.unique(sub("^.*?__", "", protein_id)),
         lab   = factor(short, levels = rev(short)),
         ours  = grepl("^PL", genome))

FAMS   <- sort(unique(L$catalytic_family))
FAMCOL <- setNames(TOL_LIGHT[seq_along(FAMS)], FAMS)

p_score <- ggplot(L, aes(score, lab, fill = catalytic_family)) +
  geom_col(width = 0.72, linewidth = 0) +
  geom_text(aes(label = sprintf("%.1f", score)), hjust = -0.22,
            size = 1.8, family = "Arial") +
  scale_fill_manual(values = FAMCOL, name = "Family",
                    guide = guide_legend(order = 1, ncol = 1)) +
  scale_x_continuous(breaks = pretty_breaks(3),
                     expand = expansion(mult = c(0, 0.14))) +
  labs(x = "Composite score", y = NULL) +
  theme_eemc() + grid_x() +
  theme(plot.margin = margin(2, 0, 2, 2),
        axis.text.y = element_text(
    size = 5.2, colour = ifelse(rev(L$ours), OURS, "black"),
    face = ifelse(rev(L$ours), "bold", "plain")))

hab <- L |> transmute(lab, attr = "Habitat", value = as.character(habitat))
p_hab <- ggplot(hab, aes(attr, lab, fill = value)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  scale_fill_manual(values = HABITAT_COL, name = "Habitat",
                    guide = guide_legend(order = 2, ncol = 1)) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL) + theme_eemc() +
  theme(axis.text.y = element_blank(), axis.ticks = element_blank(),
        axis.line = element_blank(),
        plot.margin = margin(2, 0, 2, 0),
        axis.text.x = element_text(size = 5.2, angle = 90, hjust = 0, vjust = 0.5))

ev <- L |>
  transmute(lab,
            `Catalytic residues` = recode(catalytic_verdict, INTACT = "Yes",
                                      PARTIAL = "Partial", DEGRADED = "No"),
            `Lysis cassette` = ifelse(as.numeric(lysis_context_score) > 0, "Yes", "No"),
            `Modular`        = ifelse(modular == "yes", "Yes", "No"),
            `No PDB structural match`   = ifelse(best_pdb == "" | is.na(best_pdb), "Yes", "No")) |>
  pivot_longer(-lab, names_to = "attr", values_to = "value") |>
  mutate(attr = factor(attr, levels = c("Catalytic residues", "Lysis cassette",
                                        "Modular", "No PDB structural match")),
         value = factor(value, levels = c("Yes", "Partial", "No")))

p_ev <- ggplot(ev, aes(attr, lab, fill = value)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  scale_fill_manual(values = EVIDENCE_COL, name = "Evidence",
                    guide = guide_legend(order = 3, ncol = 1)) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL) + theme_eemc() +
  theme(axis.text.y = element_blank(), axis.ticks = element_blank(),
        axis.line = element_blank(),
        axis.text.x = element_text(size = 5.2, angle = 90, hjust = 0, vjust = 0.5))

save_panel(p_score + p_hab + p_ev +
             plot_layout(widths = c(1, 0.075, 0.30), guides = "collect") &
             legend_right(size = 5.4, key = 2.4),
           "Fig5d_top_leads", 132, 88)

cat("\ntop", N, "leads |", sum(L$ours), "from Pink Lake |",
    "score range", min(L$score), "-", max(L$score), "\n")
