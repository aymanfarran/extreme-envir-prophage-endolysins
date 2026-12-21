# Supplementary Fig. 7 - the remaining catalytic families as trees.
# Fig. 3a can only show one family, because unrelated folds cannot share an
# alignment. These are the other nineteen, each on its own alignment, with tip
# colour marking novelty and Pink Lake proteins ringed.
source("scripts/load_data.R")
suppressMessages({library(ggtree); library(ape)})

ann <- read_tsv("data/endolysin_ranking_all.tsv", show_col_types = FALSE) |>
  mutate(novel = ifelse(is.na(identity_to_known_pct) |
                        identity_to_known_pct < 50, "No reference match", "Reference-matched"),
         ours  = grepl("^PL", genome))

files <- list.files("data/trees", pattern = "\\.(nwk|treefile)$", full.names = TRUE)
names(files) <- sub("\\.(nwk|treefile)$", "", basename(files))
files <- files[names(files) != "Amidase_2"]          # that one is Fig. 3a

one <- function(f, nm) {
  tr <- read.tree(f)
  if (is.null(tr) || length(tr$tip.label) < 4) return(NULL)
  a <- ann |> filter(protein_id %in% tr$tip.label)
  p <- ggtree(tr, layout = "fan", open.angle = 10, branch.length = "none")
  p$layers[[1]]$aes_params$linewidth <- 0.10
  p$layers[[1]]$aes_params$colour <- "grey62"
  d <- p$data |> filter(isTip) |> left_join(a, by = c("label" = "protein_id"))
  p +
    geom_point(data = d, aes(x, y, colour = novel), size = 0.5, stroke = 0) +
    geom_point(data = filter(d, ours), aes(x, y), shape = 21, size = 0.9,
               fill = NA, colour = OURS, stroke = 0.3) +
    scale_colour_manual(values = novelty_pal("Reference-matched", "No reference match"),
                        name = NULL, na.value = "grey80") +
    labs(title = sprintf("%s (%d)", nm, length(tr$tip.label))) +
    theme(plot.title = element_text(size = 5.6, hjust = 0.5, family = "Arial"),
          legend.position = "none", plot.margin = margin(1, 1, 1, 1))
}

ps <- Filter(Negate(is.null), Map(one, files, names(files)))
cat("trees drawn:", length(ps), "\n")

leg <- cowplot::get_plot_component(
  ps[[1]] + theme(legend.position = "bottom",
                  legend.text = element_text(size = 5.4, family = "Arial"),
                  legend.key.size = unit(2.4, "mm")),
  "guide-box-bottom", return_all = TRUE)

fig <- wrap_plots(ps, ncol = 5) / patchwork::wrap_elements(leg) +
  plot_layout(heights = c(1, 0.04))
save_svg(fig, "supp/SuppFig7_family_trees.svg", 180, 152)
