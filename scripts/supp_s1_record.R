# Supplementary Fig. 1 - where endolysin discovery has been done, and the corner
# of it this study fills. The three panels report a survey of the public record,
# not of the catalogue assembled here.
#
# Sources, all measured rather than estimated, and tabulated in
# Supplementary Data 11:
#   INPHARED 7 April 2026 (Millard Lab). The protein complement used throughout
#     this study covers 30,386 genomes that have predicted proteins; host genus
#     comes from the release table.
#   Endolysin-bearing = carries one of the 25 catalytic peptidoglycan-hydrolase
#     families of this study's panel (results/refpanel/inphared_pg.faa).
#   Putatively temperate = encodes a tyrosine or serine recombinase. Temperate
#     phages integrate and so carry one; strictly lytic phages generally do not.
#     Called from HMMs rather than annotation text, which is patchy: the domains
#     find 7,074 genomes against 6,137 for a keyword scan of the same file. The
#     domain is evidence of integration capacity, not a demonstration of it.
#   Extreme-environment host = host genus is unambiguously extremophilic. A phage
#     isolated from a hot spring on a Bacillus host is not counted, so every
#     extreme figure here is a floor.
#   UniProtKB queried 15 September 2026 for viral proteins carrying any panel
#     family; "characterised" is evidence at protein level.
source("scripts/eemc_theme.R")
suppressMessages(library(patchwork))

REC  <- COUNT_BAR
GAP  <- NOVEL
CHAR <- PRESENT

N_TOTAL <- 30386; N_PG <- 21756; N_TEMP <- 5680
N_HOST  <- 21022; N_EXT <- 254;  N_BOTH <- 222
N_UP    <- 7054;  N_CHAR <- 60

# ---- a. the narrowing ---------------------------------------------------------
fun <- tibble::tibble(
  step = c("Phage genomes with predicted proteins",
           "Carrying an endolysin domain",
           "  ...from putatively temperate phages",
           "  ...and from an extreme-environment host"),
  n    = c(N_TOTAL, N_PG, N_TEMP, N_BOTH),
  grp  = c("record", "record", "record", "gap")) |>
  mutate(step = forcats::fct_rev(forcats::fct_inorder(step)),
         lab  = c("", sprintf("%.0f%% of the record", 100*N_PG/N_TOTAL),
                  sprintf("%.0f%% of those", 100*N_TEMP/N_PG),
                  sprintf("%.1f%% of those", 100*N_BOTH/N_TEMP)))

p_a <- ggplot(fun, aes(n, step, fill = grp)) +
  geom_col(width = 0.66, linewidth = 0) +
  geom_text(aes(label = comma(n)), hjust = -0.16, size = 2.1, family = "Arial") +
  geom_text(aes(label = lab), hjust = -0.16, size = 1.75, colour = "grey30",
            family = "Arial", nudge_y = -0.30) +
  scale_fill_manual(values = c(record = REC, gap = GAP), guide = "none") +
  scale_x_continuous(breaks = c(0, 15000, 30000), labels = comma,
                     expand = expansion(mult = c(0, 0.30))) +
  labs(x = "Phage genomes (INPHARED)", y = NULL,
       title = "Discovery narrows to almost nothing") +
  theme_eemc() + grid_x() +
  theme(plot.title = element_text(size = 7.2, face = "bold"),
        axis.text.y = element_text(size = 6.2))

# ---- b. the two axes the record is skewed on ---------------------------------
# Both splits are of the endolysin-bearing genomes; each bar is the minority
# share, which is the whole point. The host-environment split is taken over the
# genomes for which a host genus is recorded.
split <- tibble::tibble(
  level = factor(c("From putatively temperate phages",
                   "From an extreme-environment host"),
                 levels = c("From an extreme-environment host",
                            "From putatively temperate phages")),
  pct = c(100*N_TEMP/N_PG, 100*N_EXT/N_HOST),
  n   = c(N_TEMP, N_EXT))

p_b <- ggplot(split, aes(pct, level)) +
  geom_col(width = 0.45, fill = GAP, linewidth = 0) +
  geom_text(aes(label = sprintf("%.1f%%  (%s genomes)", pct, comma(n))),
            hjust = -0.08, size = 2.0, family = "Arial") +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 25, 50, 75, 100),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Share of endolysin-bearing genomes (%)", y = NULL,
       title = "The record is lytic and non-extreme") +
  theme_eemc() + grid_x() +
  theme(plot.title = element_text(size = 7.2, face = "bold"),
        axis.text.y = element_text(size = 6.2))

# ---- c. how little of any of it is characterised ------------------------------
char <- tibble::tibble(
  step = factor(c("Phage endolysin sequences\nin UniProtKB",
                  "With experimental evidence\nat protein level"),
                levels = c("With experimental evidence\nat protein level",
                           "Phage endolysin sequences\nin UniProtKB")),
  n = c(N_UP, N_CHAR), grp = c("seq", "char"))

p_c <- ggplot(char, aes(n, step, fill = grp)) +
  geom_col(width = 0.5, linewidth = 0) +
  geom_text(aes(label = ifelse(n > 1000, comma(n),
                               sprintf("%s  (%.2f%%)", comma(n), 100*n/N_UP))),
            hjust = -0.14, size = 2.0, family = "Arial") +
  scale_fill_manual(values = c(seq = REC, char = CHAR), guide = "none") +
  scale_x_log10(labels = comma, breaks = c(10, 100, 1000, 10000),
                expand = expansion(mult = c(0.03, 0.26))) +
  labs(x = "UniProtKB entries (log scale)", y = NULL,
       title = "Under 1% has ever been characterised") +
  theme_eemc() + grid_x() +
  theme(plot.title = element_text(size = 7.2, face = "bold"),
        axis.text.y = element_text(size = 6.2))


cat(sprintf("endolysin-bearing      : %6d of %d  (%.1f%%)\n", N_PG, N_TOTAL, 100*N_PG/N_TOTAL))
cat(sprintf("  putatively temperate : %6d          (%.1f%% of endolysin-bearing)\n", N_TEMP, 100*N_TEMP/N_PG))
cat(sprintf("  lytic                : %6d          (%.1f%%)\n", N_PG-N_TEMP, 100*(N_PG-N_TEMP)/N_PG))
cat(sprintf("  extreme host         : %6d          (%.1f%% of %d with a host genus)\n", N_EXT, 100*N_EXT/N_HOST, N_HOST))
cat(sprintf("  temperate AND extreme: %6d          (%.2f%% of endolysin-bearing; %.0f%% of extreme)\n",
            N_BOTH, 100*N_BOTH/N_PG, 100*N_BOTH/N_EXT))
cat(sprintf("characterised          : %6d of %d  (%.2f%%)\n", N_CHAR, N_UP, 100*N_CHAR/N_UP))

fig <- wrap_plots(list(p_a, wrap_plots(list(p_b, p_c), ncol = 1, heights = c(1, 1))),
                  nrow = 1, widths = c(1.02, 0.98)) +
  plot_annotation(tag_levels = "a") & TAG
save_svg(fig, "supp/SuppFig1_record.svg", 180, 66)
