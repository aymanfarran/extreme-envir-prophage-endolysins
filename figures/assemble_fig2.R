# Figure 2 - the genome-wide peptidoglycan-hydrolase background.
source("scripts/assemble_helper.R")

build("scripts/fig2_census.R")

row1 <- wrap_plots(list(panel("Fig2a_carriage_habitat", "a"),
                        panel("Fig2b_per_genome", "b")), nrow = 1)
row2 <- wrap_plots(list(panel("Fig2c_carriage_phylum", "c"),
                        panel("Fig2d_family_prevalence", "d")), nrow = 1)

fig <- row1 / row2 + plot_layout(heights = c(0.86, 1)) + plot_annotation() & TAG

save_figure(fig, "Figure2", 180, 122)
