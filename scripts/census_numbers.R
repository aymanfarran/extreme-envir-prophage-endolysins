# Every census-derived number quoted in the Methods and Results, in one place.
# Run before and after a census refresh and diff the two, rather than hunting
# individual figures through the manuscript.
suppressMessages({library(dplyr); library(readr)})

cg <- read_tsv("data/domain_census_genome.tsv", show_col_types = FALSE)
hq <- cg |> filter(genome_quality == "High_quality")
p  <- read_tsv("data/pg_hydrolase_panel.tsv", show_col_types = FALSE)
hol <- intersect(p$pfam_name[p$role == "holin"],   names(cg))
bnd <- intersect(p$pfam_name[p$role == "binding"], names(cg))
hq$nhol <- rowSums(hq[, hol, drop = FALSE] > 0)
hq$nbnd <- rowSums(hq[, bnd, drop = FALSE] > 0)
pc <- function(x) sprintf("%.1f%%", 100 * x)

cat("WIDER_SET          ", nrow(cg), "\n")
cat("HQ_GENOMES         ", nrow(hq), "\n")
cat("CAT_PROTEINS       ", format(sum(hq$n_catalytic_proteins), big.mark = ","), "\n")
cat("MEDIAN_PER_GENOME  ", median(hq$n_catalytic_proteins),
    " IQR ", paste(quantile(hq$n_catalytic_proteins, c(.25, .75)), collapse = "-"), "\n")
cat("CARRY_N            ", sum(hq$n_catalytic_proteins > 0),
    " (", pc(mean(hq$n_catalytic_proteins > 0)), ")\n", sep = "")
cat("MODULAR            ", format(sum(hq$n_modular_proteins), big.mark = ","),
    " (", pc(sum(hq$n_modular_proteins) / sum(hq$n_catalytic_proteins)), ")\n", sep = "")
cat("HOLIN_CARRY        ", sum(hq$nhol > 0), " (", pc(mean(hq$nhol > 0)), ")\n", sep = "")
cat("BINDING_CARRY      ", sum(hq$nbnd > 0), " (", pc(mean(hq$nbnd > 0)), ")\n", sep = "")

cat("\n-- carriage by habitat --\n")
print(as.data.frame(hq |> group_by(habitat) |>
  summarise(n = n(), carry = round(100 * mean(n_catalytic_proteins > 0), 1),
            med = median(n_catalytic_proteins), .groups = "drop") |> arrange(desc(carry))))

cat("\n-- carriage by phylum (n >= 30) --\n")
print(as.data.frame(hq |> group_by(phylum) |>
  summarise(n = n(), carry = round(100 * mean(n_catalytic_proteins > 0), 1), .groups = "drop") |>
  filter(n >= 30) |> arrange(carry)))

cat("\n-- family prevalence (%) --\n")
for (f in c("Peptidase_M23","SLT","Amidase_3","Amidase_2","SLT_2","Glucosaminidase","VanY",
            "Glyco_hydro_25","Peptidase_M15_4","Phage_lysozyme","Glyco_hydro_19",
            "LysM","PG_binding_1","SH3_3","Choline_bind_1"))
  if (f %in% names(hq)) cat(sprintf("  %-17s %5.1f\n", f, 100 * mean(hq[[f]] > 0)))
