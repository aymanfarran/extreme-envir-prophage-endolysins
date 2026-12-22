# Supplementary Fig. 6 - the whole candidate set as a sequence-similarity network.
#
# The catalytic families are unrelated folds, so no single alignment can place
# them together and the main-text phylogeny (Fig. 4a) covers only the largest
# family. A network built from all-against-all alignment carries no evolutionary
# claim but does show how the families sit relative to one another: which form
# tight single components, which fragment, and where this study's sequences fall.
# Nodes are candidates, edges the strongest links above the identity and coverage
# floor set in the Methods.
source("scripts/load_data.R")
suppressMessages({library(igraph); library(ggraph)})

K <- 8
e <- read_tsv("data/edges.tsv", show_col_types = FALSE,
              col_names = c("q", "t", "fident", "alnlen", "evalue",
                            "bits", "qcov", "tcov")) |>
  group_by(q) |> slice_max(bits, n = K, with_ties = FALSE) |> ungroup() |>
  transmute(from = q, to = t, w = fident)

ann <- read_tsv("data/endolysin_ranking_all.tsv", show_col_types = FALSE) |>
  mutate(family = sub(";.*", "", catalytic_family))
TOPF <- ann |> count(family, sort = TRUE) |> head(8) |> pull(family)
FAMCOL <- taxon_pal(TOPF, other = "Other")

g <- graph_from_data_frame(e, directed = FALSE,
                           vertices = data.frame(name = ann$protein_id)) |>
  simplify()
V(g)$family <- ifelse(ann$family[match(V(g)$name, ann$protein_id)] %in% TOPF,
                      ann$family[match(V(g)$name, ann$protein_id)], "Other")
V(g)$ours   <- grepl("^PL", ann$genome[match(V(g)$name, ann$protein_id)])

# Fruchterman-Reingold pushes unconnected nodes to the margins, where 300-odd
# singletons fill the canvas and squeeze the structure into the centre. They
# carry no adjacency information, so the panel shows components of three or
# more and reports the rest in the caption.
comp <- components(g)
keep <- V(g)$name[comp$membership %in% which(comp$csize >= 3)]
n_drop <- vcount(g) - length(keep)
g <- induced_subgraph(g, keep)

set.seed(1)
lay <- create_layout(g, layout = "fr")
lay$family <- factor(lay$family, levels = c(TOPF, "Other"))

# Label the biggest clumps in place: a reader should be able to see which
# enzyme each region is without tracing colours back to a legend.
# A family is often split across several components, so the median of all its
# members lands between clumps rather than on one. Label the component where
# each family is most concentrated instead.
lay$comp <- components(g)$membership[match(lay$name, V(g)$name)]
lab <- lay |>
  group_by(family, comp) |>
  summarise(x = median(x), y = median(y), k = n(), .groups = "drop") |>
  group_by(family) |>
  slice_max(k, n = 1, with_ties = FALSE) |>
  ungroup() |>
  left_join(count(lay, family, name = "n"), by = "family") |>
  filter(n >= 60)

p <- ggraph(lay) +
  geom_edge_link0(edge_colour = "grey80", edge_width = 0.06, edge_alpha = 0.35) +
  geom_node_point(aes(colour = family), size = 0.75, stroke = 0) +
  geom_node_point(data = ~ subset(.x, ours), shape = 21, size = 1.5,
                  fill = NA, colour = OURS, stroke = 0.45) +
  ggrepel::geom_text_repel(data = lab, aes(x, y, label = paste0(family, "\n(", n, ")")),
                           size = 1.9, family = "Arial", lineheight = 0.95,
                           colour = "black", bg.colour = "white", bg.r = 0.12,
                           min.segment.length = 0.2, segment.size = 0.2,
                           seed = 1, max.overlaps = 20) +
  scale_colour_manual(values = FAMCOL, name = "Family",
                      guide = guide_legend(override.aes = list(size = 2),
                                           ncol = 1)) +
  coord_fixed(xlim = quantile(lay$x, c(0.012, 0.988)),
              ylim = quantile(lay$y, c(0.012, 0.988))) +
  theme_void(base_family = "Arial") +
  theme(legend.text = element_text(size = 5.6),
        legend.title = element_text(size = 5.8),
        legend.key.size = unit(2.6, "mm"))

save_svg(p, "supp/SuppFig6_network.svg", 170, 126)
cat("\nnodes drawn:", vcount(g), " edges:", ecount(g),
    " singletons/pairs omitted:", n_drop, "\n")
cat("components:", components(g)$no, " largest:", max(components(g)$csize), "\n")
print(as_tibble(as.data.frame(table(lay$family))) |> arrange(desc(Freq)))
