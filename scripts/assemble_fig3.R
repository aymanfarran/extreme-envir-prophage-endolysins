# Figure 3 - the endolysin protein catalogue: novelty per habitat, habitat
# specificity of the enzyme clusters, and how much of the catalogue is absent
# from the viral reference sets.
source("scripts/assemble_helper.R")

build(c("scripts/fig3a_habitat_novelty.R", "scripts/fig3b_radial.R",
        "scripts/fig3c_class_novelty.R", "scripts/fig3d_cluster_novelty.R"))

a <- panel("Fig3a_habitat_novelty", "a"); b <- panel("Fig3b_radial", "b")
c_ <- panel("Fig3c_class_novelty", "c");  d <- panel("Fig3d_cluster_novelty", "d")

# Panels a, c and d are each two plots side by side. `+` would flatten those
# into the row instead of keeping them as one element, so the row is built with
# wrap_plots(), which nests.
# The donut is drawn at a fixed aspect and so sets its own height from the width
# it is given: at 0.85 of the row it comes out 67 mm tall, and the row heights
# below are the heights the three rows actually need, so no row is allotted
# space its contents cannot fill.
row1 <- wrap_plots(list(a, b), nrow = 1, widths = c(1.15, 0.85))

fig <- row1 / c_ / d +
  plot_layout(heights = c(1.00, 0.63, 0.78)) +
  plot_annotation() & TAG

save_figure(fig, "Figure3", 180, 162)
