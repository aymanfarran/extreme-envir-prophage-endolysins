# Figure 4 - the endolysin family landscape: the dominant family's phylogeny
# with its annotations, family composition across habitats, and how novelty
# varies between families.
source("scripts/assemble_helper.R")

build(c("scripts/fig4a_tree.R", "scripts/fig4b_family_habitat.R",
        "scripts/fig4c_family_novelty.R"))

a <- panel("Fig4a_tree", "a", fixed = TRUE)
b <- panel("Fig4b_family_habitat", "b")
c_ <- panel("Fig4c_family_novelty", "c")

fig <- a / b / c_ +
  plot_layout(heights = c(1.72, 0.78, 1.15)) +
  plot_annotation() & TAG

# A fan tree is drawn at four fifths of the shorter side of its panel, so the
# only way to enlarge it is to give its row more height. The row therefore
# takes most of the figure, which is also what closes the empty band beside
# the tree.
save_figure(fig, "Figure4", 180, 210)
