# Source Data - the values behind every plotted panel, one sheet per panel.
#
# The panels are not re-derived here: each panel script is sourced, and the data
# frame each registered plot actually drew is pulled out. That way the source
# data cannot drift from the figures, which is the usual failure of a
# hand-maintained copy. Re-run this script after changing any panel.
source("scripts/assemble_helper.R")

PANEL_SCRIPTS <- list(
  Figure1 = c("fig1a_provenance", "fig1b_workflow", "fig1c_quality",
              "fig1d_clustering", "fig1e_phylum", "fig1f_habitat"),
  Figure3 = c("fig3a_habitat_novelty", "fig3b_radial",
              "fig3c_class_novelty", "fig3d_cluster_novelty"),
  Figure4 = c("fig4a_tree", "fig4b_family_habitat", "fig4c_family_novelty"),
  Figure5 = c("fig5a_scheme", "fig5b_components", "fig5c_identity",
              "fig5d_top_leads"),
  Figure2 = c("fig2_census")
)

build(unlist(lapply(unlist(PANEL_SCRIPTS), function(s) paste0("scripts/", s, ".R"))))
reg <- get(".PANELS", envir = globalenv())

# a panel is either one plot or a patchwork of several; pull the data each drew
frames <- function(p) {
  if (inherits(p, "patchwork")) {
    subs <- c(list(p), p$patches$plots)
    out <- lapply(subs, function(q) if (is.data.frame(q$data)) q$data else NULL)
    Filter(Negate(is.null), out)
  } else if (is.data.frame(p$data)) list(p$data) else list()
}

dir.create("source_data", showWarnings = FALSE)
written <- 0
for (fig in names(PANEL_SCRIPTS)) {
  sheets <- list()
  for (nm in ls(reg)) {
    pref <- sub("^(Fig[0-9]+[a-z]*).*", "\\1", nm)
    is_alt <- grepl("_alt", nm)
    belongs <- switch(fig,
      Figure1 = grepl("^Fig1[a-f]", nm) && !is_alt,
      Figure2 = grepl("^Fig2[a-d]", nm) && !is_alt,
      Figure3 = grepl("^Fig3[a-d]", nm) && !is_alt,
      Figure4 = grepl("^Fig4[a-c]", nm) && !is_alt,
      Figure5 = grepl("^Fig5[a-d]", nm) && !is_alt)
    if (!belongs) next
    fr <- frames(reg[[nm]]$plot)
    for (i in seq_along(fr)) {
      d <- fr[[i]]
      # drop list columns and geometry helpers Excel cannot hold
      d <- d[, vapply(d, function(x) !is.list(x), logical(1)), drop = FALSE]
      if (nrow(d) == 0 || ncol(d) == 0) next
      key <- if (length(fr) > 1) paste0(nm, "_", i) else nm
      sheets[[substr(key, 1, 31)]] <- d
    }
  }
  # Panels drawn entirely with annotate() - the schematics, the Venns and the
  # flower - hold no plot-level data, so their numbers are added from the tables
  # they were built from.
  extra <- switch(fig,
    Figure1 = list(
      Fig1d_clustering = tibble(
        step = c("prophage loci", "vOTUs", "novel vs RefSeq viral",
                 "novel vs INPHARED", "novel vs both",
                 "RefSeq viral genomes", "INPHARED genomes"),
        value = c(nrow(LOCI), sum(LOCI$is_votu_rep == "yes"),
                  sum(LOCI$is_votu_rep == "yes" & LOCI$novel_vs_refseq == "yes"),
                  sum(LOCI$is_votu_rep == "yes" & LOCI$novel_vs_inphared == "yes"),
                  sum(LOCI$is_votu_rep == "yes" & LOCI$novel_vs_all == "yes"),
                  19621, 30387)),
      Fig1b_workflow_sources = TIER_A |> count(source, name = "genomes")),
    Figure3 = list(
      Fig3b_radial = {
        d <- read_tsv("data/protein_sets.tsv", show_col_types = FALSE)
        h <- d |> distinct(cluster95, habitat) |> count(cluster95, name = "n_hab") |>
          left_join(distinct(d, cluster95, habitat), by = "cluster95")
        bind_rows(
          h |> filter(n_hab == 1) |> count(habitat, name = "clusters_unique"),
          tibble(habitat = "shared by all seven",
                 clusters_unique = sum(h$n_hab == 7) / 7))
      },
      Fig3c_reference_counts = bind_rows(
        read_tsv("data/venn_counts.tsv", show_col_types = FALSE) |>
          mutate(class = "all"),
        read_tsv("data/venn_counts_by_class.tsv", show_col_types = FALSE))),
    Figure5 = list(
      Fig5a_scheme = tibble(
        step = c("candidates", "distinct leads (95% clusters)", "leads score \u2265 8"),
        value = c(nrow(CAND), nrow(LEADS), sum(LEADS$score >= 8)))),
    NULL)
  for (k in names(extra)) sheets[[substr(k, 1, 31)]] <- extra[[k]]

  # identical sheets arise when a panel and its sub-plot share one data frame
  keep <- !duplicated(lapply(sheets, function(d) digest::digest(d)))
  sheets <- sheets[keep]

  if (!length(sheets)) next
  f <- file.path("source_data", paste0("SourceData_", fig, ".xlsx"))
  writexl::write_xlsx(sheets, f)
  cat(sprintf("  %-40s %2d sheets\n", basename(f), length(sheets)))
  written <- written + 1
}
cat("\nwrote", written, "Source Data workbooks\n")
