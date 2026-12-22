# Every candidate-derived number quoted in the Methods and Results, in one place.
# Companion to census_numbers.R: run before and after a pipeline refresh and diff.
suppressMessages({library(dplyr); library(readr); library(tidyr); library(forcats)})

R <- read_tsv("data/endolysin_ranking_all.tsv", show_col_types = FALSE) |>
  mutate(family = sub(";.*", "", catalytic_family),
         cass   = as.numeric(lysis_context_score) > 0,
         mult   = as.numeric(n_tools_locus) > 1)
L <- read_tsv("data/endolysin_leads_dedup95.tsv", show_col_types = FALSE)
S <- read_tsv("data/protein_sets.tsv", show_col_types = FALSE) |>
  mutate(best = pmax(identity_refseq, identity_inphared, na.rm = TRUE),
         known = !is.na(best) & best >= 50, family = sub(";.*", "", catalytic_family))
p1 <- function(x) sprintf("%.1f", x)

cat("CANDIDATES        ", nrow(R), "\n")
cat("FAMILIES_OBSERVED ", n_distinct(R$family), "\n")
cat("MODULAR           ", sum(R$modular == "yes"), " (", p1(100*mean(R$modular=="yes")), "%)\n", sep="")
cat("CASSETTE          ", sum(R$cass), " (", p1(100*mean(R$cass)), "%)\n", sep="")
cat("MULTICALLER       ", sum(R$mult), " (", p1(100*mean(R$mult)), "%)\n", sep="")
cat("INTACT            ", sum(R$catalytic_verdict=="INTACT"), " (", p1(100*mean(R$catalytic_verdict=="INTACT")), "%)\n", sep="")
cat("PARTIAL           ", sum(R$catalytic_verdict=="PARTIAL"), " (", p1(100*mean(R$catalytic_verdict=="PARTIAL")), "%)\n", sep="")
cat("MEDIAN_AA         ", median(R$length_aa, na.rm=TRUE), " IQR ",
    paste(quantile(R$length_aa, c(.25,.75), na.rm=TRUE), collapse="-"), "\n")
cat("LEADS             ", nrow(L), "   TOP105 ", sum(L$score>=8), "\n")
cat("PL_CAND/LEAD/TOP  ", sum(grepl("^PL", R$genome)), "/", sum(grepl("^PL", L$genome)),
    "/", sum(grepl("^PL", L$genome) & L$score>=8), "\n", sep="")
cat("CL95              ", n_distinct(S$cluster95), "   CL70 ", n_distinct(S$cluster70), "\n")

cat("\n-- candidates by habitat (count, % novel proteins) --\n")
print(as.data.frame(S |> group_by(habitat) |>
  summarise(n=n(), novel=round(100*mean(!known),1), .groups="drop") |> arrange(desc(n))))

cat("\n-- top families (candidates; genome-wide context signals) --\n")
print(as.data.frame(R |> count(family, sort=TRUE) |> head(8) |>
  left_join(R |> group_by(family) |> summarise(cassette=round(100*mean(cass),1),
            modular=round(100*mean(modular=="yes"),1),
            multicaller=round(100*mean(mult),1), .groups="drop"), by="family")))

cat("\n-- family novelty by cluster threshold --\n")
for (cl in c("cluster95","cluster70")) {
  x <- S |> group_by(.data[[cl]]) |>
    summarise(family=names(sort(table(family),decreasing=TRUE))[1], known=any(known), .groups="drop")
  cat(cl, ": ", nrow(x), " clusters, ", p1(100*mean(!x$known)), "% novel\n", sep="")
  print(as.data.frame(x |> group_by(family) |> summarise(n=n(), novel=round(100*mean(!known),1),
        .groups="drop") |> arrange(desc(n)) |> head(8)))
}

cat("\n-- 95% cluster habitat specificity --\n")
h <- S |> distinct(cluster95, habitat) |> group_by(cluster95) |>
  summarise(nh=n(), habitat=first(habitat), .groups="drop")
cat("total ", nrow(h), "  single-habitat ", sum(h$nh==1), " (", p1(100*mean(h$nh==1)),
    "%)  all seven ", sum(h$nh==7), "\n", sep="")
print(as.data.frame(h |> filter(nh==1) |> count(habitat, sort=TRUE)))

cat("\n-- cluster novelty by habitat (70%) --\n")
cl <- S |> group_by(cluster70) |> summarise(known=any(known), .groups="drop")
hab <- S |> distinct(cluster70, habitat) |> left_join(cl, by="cluster70")
print(as.data.frame(hab |> group_by(habitat) |> summarise(clusters=n(),
  novel=round(100*mean(!known),1), .groups="drop") |> arrange(desc(clusters))))

cat("\n-- score criteria --\n")
LABS <- SCORE_LABS
print(as.data.frame(L |> select(protein_id, score_breakdown) |>
  separate_longer_delim(score_breakdown, ";") |> filter(score_breakdown != "") |>
  mutate(term=sub("[+-][0-9.]+$","",score_breakdown), term=sub("_?$","",term)) |>
  filter(term %in% names(LABS)) |> count(term) |>
  mutate(label=LABS[term], pct=round(100*n/nrow(L),1)) |> arrange(desc(pct)) |> select(label,n,pct)))

cat("\n-- identity: top leads vs others --\n")
LB <- L |> mutate(band=ifelse(score>=8,"top","other"),
                  ident=ifelse(is.na(identity_to_known_pct),0,identity_to_known_pct))
print(as.data.frame(LB |> group_by(band) |> summarise(n=n(), median=round(median(ident),1),
  below50=round(100*mean(ident<50),1), .groups="drop")))
cat("no viral match at all: ", sum(is.na(L$identity_to_known_pct)), "\n")

cat("\n-- top 105 by habitat / family --\n")
print(as.data.frame(L |> filter(score>=8) |> count(habitat, sort=TRUE)))
print(as.data.frame(L |> filter(score>=8) |> mutate(f=sub(";.*","",catalytic_family)) |> count(f, sort=TRUE)))
cat("top25 score range: ", min(head(arrange(L, desc(score)), 25)$score), "-",
    max(L$score), "\n", sep="")

cat("\n-- reference clustering (venn) --\n")
v  <- read_tsv("data/venn_counts.tsv", show_col_types=FALSE) |> mutate(class="All endolysins")
vc <- read_tsv("data/venn_counts_by_class.tsv", show_col_types=FALSE) |> mutate(class=tools::toTitleCase(class))
print(as.data.frame(bind_rows(v,vc) |> filter(grepl("ours",sets)) |>
  mutate(new=sets=="ours") |> group_by(class) |>
  summarise(total=sum(n_clusters), pct_new=round(100*sum(n_clusters[new])/sum(n_clusters),1), .groups="drop")))
