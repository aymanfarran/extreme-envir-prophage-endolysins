# Fig. 3b - endolysin clusters specific to a single habitat, with the one cluster
# found in all seven at the centre.
#
# Bar length encodes the count, so the panel reads without the numbers, and the
# circular arrangement keeps every habitat equidistant from the shared centre.
# Wedges are drawn as explicit arcs rather than with coord_polar, which reserves
# a large empty margin that cannot be recovered.
source("scripts/load_data.R")
suppressMessages(library(ggforce))

d <- read_tsv("data/protein_sets.tsv", show_col_types = FALSE)
h <- d |> distinct(cluster95, habitat) |>
  group_by(cluster95) |> summarise(n_hab = n(), habitat = first(habitat),
                                   .groups = "drop")
total  <- nrow(h)
shared <- sum(h$n_hab == 7)

u <- h |> filter(n_hab == 1) |> count(habitat, name = "n") |> arrange(desc(n)) |>
  mutate(habitat = factor(habitat, levels = HABITAT_ORDER),
         pct = 100 * n / total, i = row_number())

R0   <- 1.00                      # inner radius, the shared centre
RMAX <- 2.05                      # outer radius of the largest wedge
GAP  <- 0.055                     # angular gap between wedges, radians
u <- u |> mutate(
  a0  = 2 * pi * (i - 1) / n() + GAP / 2,
  a1  = 2 * pi * i / n() - GAP / 2,
  r1  = R0 + (RMAX - R0) * n / max(n),
  mid = (a0 + a1) / 2,
  lx  = (r1 + 0.38) * sin(mid),
  ly  = (r1 + 0.38) * cos(mid))

p <- ggplot() +
  geom_arc_bar(data = u,
               aes(x0 = 0, y0 = 0, r0 = R0, r = r1, start = a0, end = a1,
                   fill = habitat),
               colour = NA) +
  geom_text(data = u, aes(lx, ly,
              label = sprintf("%s\n%s", habitat, comma(n))),
            size = 1.75, family = "Arial", lineheight = 0.95) +
  scale_fill_manual(values = HABITAT_COL, guide = "none") +
  annotate("text", x = 0, y = 0.36, label = "shared by\nall seven",
           size = 1.7, lineheight = 0.95, family = "Arial") +
  annotate("text", x = 0, y = -0.05, label = comma(shared),
           size = 2.8, family = "Arial", fontface = "bold") +
  annotate("text", x = 0, y = -0.38,
           label = sprintf("(%.2f%%)", 100 * shared / total),
           size = 1.75, family = "Arial") +
  coord_fixed(xlim = c(-3.00, 3.00), ylim = c(-2.62, 2.62), expand = FALSE) +
  theme_void()

save_panel(p, "Fig3b_radial", 84, 73)
cat("\ntotal 95% clusters:", comma(total), "| shared by all seven:", shared, "\n")
print(u |> select(habitat, n, pct) |> mutate(pct = round(pct, 2)))
