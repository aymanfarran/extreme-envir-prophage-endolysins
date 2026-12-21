# Shared palette and theme for the extreme-environment prophage catalogue figures.
#
# Every categorical colour in the figure set is drawn from Paul Tol's
# colour-vision-safe qualitative schemes, so the whole paper uses one system
# rather than a different palette per figure. The rule is that a hue family
# encodes a kind of variable, and it means the same thing in every panel:
#
#   Tol 'muted', 7 hues     -> habitat
#   Tol 'high-contrast', 3  -> how a genome was assembled, this study included
#   deep teal-blue          -> not represented in the viral reference sets
#   Tol 'muted' olive       -> an annotation is present on a sequence
#   Tol 'light', 8 hues     -> a named taxon or Pfam family
#   indigo-to-sand ramp     -> CheckV quality, which is ordinal
#
# Nothing outside these is used, which is why there is no stray red: a threshold
# line is black, and this study's own sequences are marked in black too.

suppressMessages({
  library(ggplot2); library(dplyr); library(readr); library(tidyr)
  library(forcats); library(scales); library(svglite)
  library(patchwork)
})

# Labels carry en dashes, minus signs and the >= sign; outside a UTF-8 locale
# these are silently dropped from the SVG rather than drawn.
if (!isTRUE(l10n_info()$`UTF-8`))
  stop("figures must be built in a UTF-8 locale (e.g. LANG=en_US.UTF-8)")

# ---- Tol qualitative schemes -------------------------------------------------
TOL_MUTED <- c(indigo = "#332288", cyan  = "#88CCEE", teal   = "#44AA99",
               green  = "#117733", olive = "#999933", sand   = "#DDCC77",
               rose   = "#CC6677", wine  = "#882255", purple = "#AA4499")

TOL_LIGHT <- c("#EE8866", "#77AADD", "#BBCC33", "#FFAABB",
               "#44BB99", "#99DDFF", "#EEDD88", "#AAAA00")

# ---- Habitat -----------------------------------------------------------------
# Assignment follows the habitat where a hue carries meaning - ice blue for the
# cryosphere, deep indigo for the deep sea, rose for the hypersaline Pink Lake.
HABITAT_COL <- c(
  "cryosphere"             = unname(TOL_MUTED["cyan"]),
  "deep-sea"               = unname(TOL_MUTED["indigo"]),
  "hypersaline"            = unname(TOL_MUTED["rose"]),
  "hyperarid"              = unname(TOL_MUTED["sand"]),
  "terrestrial geothermal" = unname(TOL_MUTED["wine"]),
  "hyperacid"              = unname(TOL_MUTED["green"]),
  "subsurface"             = unname(TOL_MUTED["teal"])
)

HABITAT_ORDER <- c("deep-sea", "cryosphere", "subsurface", "hypersaline",
                   "hyperacid", "terrestrial geothermal", "hyperarid")

# ---- Novelty -----------------------------------------------------------------
# The same comparison appears in Figs 1, 2, 3 and in the supplement, so it gets
# one encoding: the represented fraction recedes into grey and the unrepresented
# fraction carries the only purple in the paper.
PALE     <- "#E8E8E8"
NOVEL       <- "#1C7C9C"           # deep teal-blue
NOVELTY_COL <- c("known" = "#DCE3E6", "novel" = NOVEL)
NOVEL_PALE  <- "#D5E7EE"           # the same colour behind flow-diagram text

# Convenience: name the two levels of a novelty scale however a panel words it.
novelty_pal <- function(known_label, novel_label)
  setNames(unname(NOVELTY_COL), c(known_label, novel_label))

# ---- Annotation present ------------------------------------------------------
# Modular architecture, an adjacent holin, conserved catalytic residues, a scoring
# criterion met, a lead passing threshold - all the same idea, so all olive.
# The ramp is used where several presence tracks sit side by side and have to
# stay separable; outermost/strongest is darkest.
PRESENT      <- unname(TOL_MUTED["olive"])
ABSENT       <- "#ECECEC"
PRESENT_RAMP <- c("#DDDD88", "#AAAA33", "#666622")
# The evidence grid is nearly all "Yes", so at full-strength olive it reads as a
# solid block and the few partial and absent cells disappear into it. The ramp
# keeps olive, and keeps its three steps in order, at a weight that lets the
# exceptions carry the panel.
EVIDENCE_COL <- c(Yes = "#B5B55C", Partial = "#D9D9B0", No = "#EFEFEF")

# ---- Provenance --------------------------------------------------------------
# Provenance classes named from this study's standpoint: what we reused from
# public sources, split by how it was assembled, and what is ours. The source
# catalogue's own strains are public isolate genomes like any other, so they are
# not credited separately. MAGs are kept apart from isolate genomes because
# fragmented bins give less reliable prophage boundaries - the reason for the
# Tier A / Tier B split.
# Tol's high-contrast scheme is three colours built to stay apart from each other
# under any colour vision, which is exactly the size of this variable. Amber for
# the bulk of the catalogue, blue for the closed genomes, red for ours - thirteen
# genomes among thousands, so the class that is hardest to see gets the colour
# that carries furthest.
OURS <- "#BB5566"
SOURCE_COL <- c(
  "Public MAGs"            = "#DDAA33",
  "Public isolate genomes" = "#004488",
  "Pink Lake (this study)" = OURS
)
# Readable tints of the same three, for flow-diagram boxes that carry text.
SOURCE_TINT <- c(
  "Public MAGs"            = "#F6E7C4",
  "Public isolate genomes" = "#CFDCE9",
  "Pink Lake (this study)" = "#F0D5D9"
)

source_class <- function(x) factor(dplyr::case_match(x,
  "MAGs"              ~ "Public MAGs",
  "REFs"              ~ "Public isolate genomes",
  "in-house isolates" ~ "Public isolate genomes",
  "PL"                ~ "Pink Lake (this study)",
  .default = x), levels = names(SOURCE_COL))

# ---- CheckV quality ----------------------------------------------------------
# Quality is ordinal, so the scale is a ramp rather than unrelated hues: the
# cool end is the best evidence, sand marks the point where a call is weak, and
# grey is no call at all. Fixed here so the Fig 1b pie and the Fig 1e
# composition panel always agree.
QUALITY_COL <- c(
  "Complete"       = unname(TOL_MUTED["indigo"]),
  "High-quality"   = "#6C93CC",
  "Medium-quality" = unname(TOL_MUTED["cyan"]),
  "Low-quality"    = unname(TOL_MUTED["sand"]),
  "Not-determined" = "#E0E0E0"
)

# ---- Taxa and Pfam families --------------------------------------------------
# Tol's 'light' scheme is the companion to 'muted' and is meant for the larger
# filled areas of a stacked bar. Using it for families and phyla keeps every
# taxon-like variable visibly distinct from habitat, which is muted throughout.
# The order interleaves hue families so that neighbouring segments of a stack,
# which are ordered by abundance, never share a hue.
taxon_pal <- function(names_vec, other = "Others") {
  k <- length(names_vec)
  stopifnot(k <= length(TOL_LIGHT))
  c(setNames(TOL_LIGHT[seq_len(k)], names_vec), setNames(PALE, other))
}

# ---- Locus quality metrics ---------------------------------------------------
# The five metrics live in separate facets with separate axes, so colour is not
# doing any work of identification here - it is there to keep the panel from
# reading as five grey smears. Tol 'light' again, since these are filled areas.
METRIC_COL <- c(
  "Completeness (%)"          = "#77AADD",
  "Contamination (%)"         = "#EE8866",
  "GC content (%)"            = "#BBCC33",
  "Locus length (kb, log10)"  = "#44BB99",
  "Genes per locus (log10)"   = "#FFAABB"
)

# ---- Scoring criteria --------------------------------------------------------
# The score_breakdown column of the ranking table records each criterion by a
# short key. Those keys are the released data's own identifiers and are kept
# stable, but they are variable names and do not belong on a figure. This is the
# single publication label for each, so the scheme panel, the components panel,
# the sensitivity analysis and the printed numbers stay in agreement.
SCORE_LABS <- c(
  no_viral_protein_match  = "No viral protein match",
  `identity<40%`          = "Identity <40%",
  `identity<60%`          = "Identity <60%",
  modular                 = "Modular architecture",
  lysis_cassette          = "Lysis-cassette context",
  multi_caller            = "Multi-caller support",
  catalytic_intact        = "Catalytic residues intact",
  catalytic_partial       = "Catalytic residues partial",
  catalytic_degraded      = "Catalytic residues degraded",
  size_expressible        = "Preferred length (200\u2013450 aa)",
  size_large              = "Excessive length (>800 aa)",
  no_pdb_match            = "No PDB structural match")

# The two terms that subtract, so panels can mark them apart from the credits.
SCORE_PENALTY <- c("catalytic_degraded", "size_large")

# how the two kinds of scoring term are named in the figure keys
SCORE_SIGN <- c(credit = "Adds to score", penalty = "Subtracts from score")

# ---- Neutrals ----------------------------------------------------------------
COUNT_BAR <- "#B3B3B3"            # neutral fill for count panels
BOX_FILL  <- "#FFFFFF"            # flow-diagram boxes that carry no category
RULE      <- "#000000"            # thresholds and annotation lines

# Nature-style panel: Arial, no chart junk, dotted value grid only.
theme_eemc <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      axis.text        = element_text(colour = "black", size = base_size),
      axis.title       = element_text(colour = "black", size = base_size),
      axis.line        = element_line(colour = "black", linewidth = 0.3),
      axis.ticks       = element_line(colour = "black", linewidth = 0.3),
      legend.key.size  = unit(3, "mm"),
      legend.text      = element_text(size = base_size - 0.5),
      legend.title     = element_text(size = base_size - 0.5),
      legend.margin    = margin(0, 0, 0, 0),
      legend.background = element_blank(),
      plot.margin      = margin(2, 2, 2, 2),
      plot.title       = element_text(size = base_size + 1, hjust = 0)
    )
}

grid_x <- function() theme(panel.grid.major.x =
  element_line(colour = "grey35", linewidth = 0.2, linetype = "dotted"))
grid_y <- function() theme(panel.grid.major.y =
  element_line(colour = "grey35", linewidth = 0.2, linetype = "dotted"))

# Panel letters. Defined here rather than in the assembly helper so that the
# supplementary scripts, which build their own figures directly, letter them the
# same way the main figures are lettered.
TAG <- theme(plot.tag = element_text(size = 9, face = "bold", family = "Arial"),
             plot.tag.position = "topleft")

# ---- Legend placement --------------------------------------------------------
# These helpers are the only legend placements used anywhere in the figure set,
# so a reader finds the key in the same place in every panel of every figure.

# Under the plot, flush left, pulled up tight against the axis title.
legend_below <- function(size = 5.6, key = 2.5, ncol = NULL)
  theme(legend.position   = "bottom",
        legend.justification = "left",
        legend.direction  = "horizontal",
        legend.text       = element_text(size = size),
        legend.title      = element_text(size = size),
        legend.key.size   = unit(key, "mm"),
        legend.key.spacing.x = unit(1.4, "mm"),
        legend.margin     = margin(0, 0, 0, 0),
        legend.box.margin = margin(-3.5, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"))

# In the plot's own empty corner, for panels whose bars leave a clear gap.
# The background is opaque so a gridline cannot run through the key labels.
legend_inside <- function(x = 0.99, y = 0.02, just = c("right", "bottom"),
                          size = 5.6, key = 2.5)
  theme(legend.position   = "inside",
        legend.position.inside = c(x, y),
        legend.justification = just,
        legend.text       = element_text(size = size),
        legend.title      = element_text(size = size),
        legend.key.size   = unit(key, "mm"),
        legend.key.spacing.y = unit(0.3, "mm"),
        legend.margin     = margin(0.5, 0.8, 0.5, 0.8, "mm"),
        legend.background = element_rect(fill = "white", colour = NA),
        legend.box.spacing = unit(0, "mm"))

# A legend column to the right, used only where a panel genuinely needs many
# keys (the annotated tree, the shortlist). Tight and top-aligned so it does not
# open a tall empty band beside the plot.
legend_right <- function(size = 5.6, key = 2.5)
  theme(legend.position   = "right",
        legend.justification = c(0, 1),
        legend.text       = element_text(size = size),
        legend.title      = element_text(size = size, face = "plain"),
        legend.key.size   = unit(key, "mm"),
        legend.key.spacing.y = unit(0.3, "mm"),
        legend.margin     = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1.2, "mm"),
        legend.box.margin = margin(0, 0, 0, 0))

# One panel per file, SVG only, sized in mm for a 180 mm two-column page.
# fix_text_size = FALSE drops the textLength/lengthAdjust attributes svglite
# writes by default. Those pin each string to its original rendered width, so
# retyping a label in Illustrator or Inkscape squeezes or stretches the new
# text to fit the old box. Without them the text edits like ordinary text.
# Panels are registered as they are saved so the assembly scripts can compose
# the very same objects, rather than a second implementation that could drift
# from the standalone files.
# Held in the global environment so it survives each panel script sourcing this
# file again in its own scope - otherwise every script would register into a
# private copy and the assembler would find nothing.
if (!exists(".PANELS", envir = globalenv())) {
  assign(".PANELS", new.env(parent = emptyenv()), envir = globalenv())
}

# Standalone figures are written through here rather than through ggsave, so
# that they get fix_text_size = FALSE like the assembled ones. With the
# default, svglite pins a textLength on every string: the file renders exactly
# as R measured it, but editing a label in a vector editor squeezes the new
# text into the old width.
save_svg <- function(p, path, w_mm, h_mm) {
  svglite::svglite(path, width = w_mm / 25.4, height = h_mm / 25.4,
                   bg = "white", fix_text_size = FALSE)
  print(p)
  invisible(dev.off())
  cat("wrote", path, "\n")
  invisible(path)
}

save_panel <- function(p, name, w_mm, h_mm) {
  assign(name, list(plot = p, w = w_mm, h = h_mm),
         envir = get(".PANELS", envir = globalenv()))
  out <- file.path("panels", paste0(name, ".svg"))
  svglite::svglite(out, width = w_mm / 25.4, height = h_mm / 25.4,
                   bg = "white", fix_text_size = FALSE)
  print(p)
  invisible(dev.off())
  cat("wrote", out, "\n")
  invisible(out)
}
