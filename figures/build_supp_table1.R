# Supplementary Table 1 - every headline quantity recomputed on nested subsets
# of the catalogue defined by caller agreement and CheckV quality.
#
# The two inputs are written by analysis/pi_response.R and
# analysis/pi_response_ibex.R; the second needs the clustering membership from
# the compute cluster, because cluster-level novelty is read from which sources
# a cluster contains rather than from a sequence-identity proxy.
#
# Column order follows the order the Results paragraph cites the numbers, so a
# reader can read across the table in the order the sentence reads.
source("scripts/eemc_theme.R")

A <- read_tsv("analysis/pi_response/item4_restriction.tsv", show_col_types = FALSE)
C <- read_tsv("analysis/pi_response/item4_cluster_novelty.tsv",
              show_col_types = FALSE) |>
  select(subset, clusters = clusters_with_catalogue_protein,
         pct_clusters_no_reference)

# Prose labels for print; the analysis files keep the short keys.
LABEL <- c(
  "full catalogue (as published)"    = "Full catalogue (as published)",
  ">=2 callers"                      = "\u2265 2 callers",
  "CheckV medium-quality or better"  = "CheckV medium quality or better",
  ">=2 callers AND CheckV medium+"   = "\u2265 2 callers and CheckV medium quality or better",
  "all 3 callers AND CheckV medium+" = "All three callers and CheckV medium quality or better",
  "CheckV high-quality or complete"  = "CheckV high quality or complete")

tab <- A |>
  left_join(C, by = "subset") |>
  transmute(
    `Subset`                                   = unname(LABEL[subset]),
    `Loci`                                     = loci,
    `Genomes`                                  = host_genomes,
    `vOTUs`                                    = votus,
    `Candidates`                               = candidates,
    `vOTUs with no species-level match (%)`    = round(pct_votus_no_ref, 2),
    `Clusters`                                 = clusters,
    `Clusters with no reference protein (%)`   = round(pct_clusters_no_reference, 1),
    `Candidates with no reference match (%)`   = round(pct_cand_no_ref, 1),
    `Leads scoring >= 8`                       = leads_score_ge_8)

stopifnot(nrow(tab) == 6, !any(is.na(tab)))
write_tsv(tab, "data/restriction_summary.tsv")

# Printed form: thousands separators on counts, fixed decimals on percentages so
# 88.0 does not print as 88 beside 87.2, and no padding inside the cells.
shown <- tab |>
  mutate(across(c(Loci, Genomes, vOTUs, Candidates, Clusters,
                  `Leads scoring >= 8`), ~comma(.x)),
         `vOTUs with no species-level match (%)` =
           sprintf("%.2f", `vOTUs with no species-level match (%)`),
         across(c(`Clusters with no reference protein (%)`,
                  `Candidates with no reference match (%)`),
                ~sprintf("%.1f", .x)))

# The markdown the Supplementary Information document includes verbatim.
md <- function(x) paste0("| ", paste(trimws(x), collapse = " | "), " |")
hdr <- names(tab)
hdr[hdr == "Leads scoring >= 8"] <- "Leads scoring ≥ 8"

lines <- c(
  "**Supplementary Table 1. Headline quantities under restrictions on prediction",
  "confidence and locus completeness.**",
  "",
  md(hdr),
  md(rep("---", length(hdr))),
  vapply(seq_len(nrow(tab)), function(i)
    md(unlist(shown[i, ])), character(1)),
  "",
  paste(
    "Subsets are nested within the full catalogue and are not mutually exclusive.",
    "Caller agreement is the number of the three prophage callers supporting a",
    "locus; CheckV quality is the tier assigned to the refined locus. A vOTU has",
    "no species-level match when it clusters with no RefSeq viral or INPHARED",
    "genome at 95% ANI over 85% alignment fraction. A cluster has no reference",
    "protein when it contains no RefSeq viral or INPHARED peptidoglycan hydrolase",
    "after clustering the three sources together at 70% identity and 80%",
    "coverage; clusters are counted only where they contain at least one",
    "catalogue protein. A candidate has no reference match when DIAMOND returns",
    "no alignment at 50% identity over 50% of the query in either reference set.",
    "Multi-caller support is itself a scoring criterion, so the prioritised leads",
    "are enriched for the confident subsets relative to the candidate set as a",
    "whole, and the restriction is not independent of the ranking."))

writeLines(lines, "manuscript/Supplementary_Table1.md")
cat("wrote data/restriction_summary.tsv\n")
cat("wrote manuscript/Supplementary_Table1.md\n")
print(as.data.frame(tab))
