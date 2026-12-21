# Figure 1 - the catalogue: provenance, workflow, locus quality, clustering and
# novelty across host phyla and habitats.
source("scripts/assemble_helper.R")

build(c("scripts/fig1a_provenance.R", "scripts/fig1b_workflow.R",
        "scripts/fig1c_quality.R",    "scripts/fig1d_clustering.R",
        "scripts/fig1e_phylum.R",     "scripts/fig1f_habitat.R"))

a <- panel("Fig1a_provenance", "a")
# The recovery flow and the clustering flow are drawn schematics: their text sits
# at fixed coordinates, so stretching them to the row's proportions spills the
# labels out of their boxes while the boxes themselves shrink. fixed = TRUE
# scales each drawing as a unit.
b <- panel("Fig1b_workflow", "b", fixed = TRUE)
c_ <- panel("Fig1c_quality", "c")
d <- panel("Fig1d_clustering", "d", fixed = TRUE)
e <- panel("Fig1e_phylum", "e");     f <- panel("Fig1f_habitat", "f")

row1 <- wrap_plots(list(a, b),  nrow = 1, widths = c(0.74, 1.26))
row2 <- wrap_plots(list(c_, d), nrow = 1, widths = c(0.56, 0.44))

# Row 1 carries the recovery flow, whose boxes hold two lines of text plus a
# count each. Its text does not shrink with the row, so the row is given the
# height the four levels of the flow actually need rather than a share that
# looks balanced against the data panels.
fig <- row1 / row2 / e / f +
  plot_layout(heights = c(0.92, 0.78, 0.88, 0.66)) +
  plot_annotation() & TAG

save_figure(fig, "Figure1", 180, 204)
