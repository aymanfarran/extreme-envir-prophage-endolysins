# Figure 5 - prioritisation of endolysin leads: how the score is built, what it
# is made of, how similar the leads are to known proteins, and the shortlist.
source("scripts/assemble_helper.R")

build(c("scripts/fig5a_scheme.R", "scripts/fig5b_components.R",
        "scripts/fig5c_identity.R", "scripts/fig5d_top_leads.R"))

a <- panel("Fig5a_scheme", "a", fixed = TRUE)
b <- panel("Fig5b_components", "b")
c_ <- panel("Fig5c_identity", "c"); d <- panel("Fig5d_top_leads", "d")

row1 <- wrap_plots(list(a, b), nrow = 1, widths = c(0.44, 1.05))

fig <- row1 / c_ / d +
  plot_layout(heights = c(0.66, 0.52, 1.30)) +
  plot_annotation() & TAG

save_figure(fig, "Figure5", 180, 186)
