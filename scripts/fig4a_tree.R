# Fig. 4a - circular tree of the Amidase_2 endolysins with concentric annotation
# rings.
#
# Catalytic families are structurally unrelated folds, so a single alignment
# across the whole candidate set would be meaningless;
# this panel therefore shows the dominant family, which supplies most of the
# top-ranked leads. The other 19 family trees go to the supplement.
#
# Rings are drawn with geom_tile rather than ggtree::gheatmap, which is broken
# under ggplot2 4.x. In a fan layout ggtree keeps x as radius and y as tip
# index and applies the polar transform at draw time, so a tile spanning a
# radius band and one tip of height renders as an annulus segment.
source("scripts/load_data.R")
suppressMessages({library(ggtree); library(ape); library(ggnewscale)})

FAM <- "Amidase_2"
tr  <- read.tree(file.path("data/trees", paste0(FAM, ".nwk")))

ann <- read_tsv("data/endolysin_ranking_all.tsv", show_col_types = FALSE) |>
  filter(protein_id %in% tr$tip.label) |>
  mutate(
    habitat  = factor(habitat, levels = HABITAT_ORDER),
    # levels fixed so the ring's key reads in the same order as the bar panels
    Novelty  = factor(ifelse(is.na(identity_to_known_pct) |
                      identity_to_known_pct < 50, "No reference match", "Reference-matched"),
                      levels = c("Reference-matched", "No reference match")),
    Source   = source_class(genome_type),
    Architecture = ifelse(modular == "yes", "Modular", NA),
    Cassette = ifelse(as.numeric(lysis_context_score) > 0, "Holin in region", NA),
    Catalytic = ifelse(catalytic_verdict == "INTACT", "Catalytic residues intact", NA))
stopifnot(nrow(ann) == length(tr$tip.label))

# Branch lengths in this family span orders of magnitude, so a phylogram
# collapses most of the tree into the centre and the topology becomes
# unreadable. The panel is about how the annotations distribute across the
# family, so the tree is drawn as a cladogram; the scaled tree is in the
# supplement for anyone reading divergence off it.
p <- ggtree(tr, layout = "fan", open.angle = 8, branch.length = "none",
            linewidth = 0.12, colour = "grey30")

tips <- p$data |> filter(isTip) |>
  select(label, y) |> left_join(ann, by = c("label" = "protein_id"))

R0 <- max(p$data$x, na.rm = TRUE) * 1.06
W  <- max(p$data$x, na.rm = TRUE) * 0.085
GAP <- W * 0.35

ring <- function(gg, col, values, i, name, order = i + 1) {
  x0 <- R0 + i * (W + GAP)
  d <- tips |> filter(!is.na(.data[[col]])) |>
    mutate(xc = x0 + W / 2, val = .data[[col]])
  gg + geom_tile(data = d, aes(x = xc, y = y, fill = val),
                 width = W, height = 1, inherit.aes = FALSE) +
    scale_fill_manual(values = values, name = name, na.translate = FALSE,
                      guide = guide_legend(order = order))
}

g <- ring(p, "habitat", HABITAT_COL, 0, "Habitat") + new_scale_fill()
g <- ring(g, "Novelty", novelty_pal("Reference-matched", "No reference match"), 1, "Reference match") + new_scale_fill()
g <- ring(g, "Source", SOURCE_COL, 2, "Source") + new_scale_fill()

# The three outer rings all say the same kind of thing - an annotation is on the
# sequence or it is not - so they share one olive scale and one legend block,
# separated by depth of shade in the order they are drawn. Three single-entry
# legends in three unrelated colours was most of the empty column beside the
# tree.
ANNOT <- c("Modular", "Holin in region", "Catalytic residues intact")
d_an <- bind_rows(
  tips |> filter(!is.na(Architecture)) |> mutate(val = ANNOT[1], ring = 3),
  tips |> filter(!is.na(Cassette))     |> mutate(val = ANNOT[2], ring = 4),
  tips |> filter(!is.na(Catalytic))    |> mutate(val = ANNOT[3], ring = 5)) |>
  mutate(xc = R0 + ring * (W + GAP) + W / 2,
         val = factor(val, levels = ANNOT))

g <- g + new_scale_fill() +
  geom_tile(data = d_an, aes(x = xc, y = y, fill = val),
            width = W, height = 1, inherit.aes = FALSE) +
  scale_fill_manual(values = setNames(PRESENT_RAMP, ANNOT),
                    name = "Annotation present",
                    guide = guide_legend(order = 4))

# ggtree draws a fan at a fixed aspect, so the panel is a square centred in
# whatever width it is given and the key cannot be pushed into the white beside
# it - an inside position is relative to that square, not to the panel. The key
# therefore sits in the column to the right, which is what fills that white in
# the first place, and is centred against the tree now that collapsing the three
# presence rings into one block has made it short enough to balance.
fin <- g + theme(
  legend.position = "right",
  legend.justification = c(0, 0.5),
  legend.key.size = unit(2.4, "mm"),
  legend.key.spacing.y = unit(0.3, "mm"),
  legend.text = element_text(size = 5.2, family = "Arial"),
  legend.title = element_text(size = 5.5, family = "Arial"),
  legend.margin = margin(0, 0, 0, 0),
  legend.box.spacing = unit(1.2, "mm"),
  legend.spacing.y = unit(1.2, "mm"),
  plot.margin = margin(0, 0, 0, 0))

save_panel(fin, "Fig4a_tree", 180, 104)

cat("\ntips:", length(tr$tip.label), "\n")
cat("novel:", sum(tips$Novelty == "No reference match"),
    " modular:", sum(!is.na(tips$Architecture)),
    " cassette:", sum(!is.na(tips$Cassette)),
    " intact:", sum(!is.na(tips$Catalytic)),
    " Pink Lake:", sum(grepl("^PL", tips$genome)), "\n")
