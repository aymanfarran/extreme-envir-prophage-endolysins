# Convert each Supplementary Data table to .xlsx, plus the contents sheet.
# Generated from the .tsv files so that the workbooks stay in step with them
# whenever the pipeline is re-run.
suppressMessages({library(readr); library(writexl); library(dplyr)})
dir.create("supp_data_xlsx", showWarnings = FALSE)

readme <- "supp_data/README_supplementary_data.tsv"
files <- setdiff(list.files("supp_data", pattern = "\\.tsv$", full.names = TRUE), readme)
ord <- order(as.integer(sub(".*SupplementaryData([0-9]+)_.*", "\\1", basename(files))))
files <- files[ord]

for (f in files) {
  nm <- sub("\\.tsv$", "", basename(f))
  d  <- suppressWarnings(read_tsv(f, show_col_types = FALSE, guess_max = 20000))
  writexl::write_xlsx(setNames(list(d), substr(nm, 1, 31)),
                      file.path("supp_data_xlsx", paste0(nm, ".xlsx")))
  cat(sprintf("  %-46s %7d rows  %3d cols\n", nm, nrow(d), ncol(d)))
}

if (file.exists(readme)) {
  writexl::write_xlsx(list(Contents = read_tsv(readme, show_col_types = FALSE)),
    "supp_data_xlsx/Description_of_Additional_Supplementary_Files.xlsx")
  cat("  Description_of_Additional_Supplementary_Files.xlsx\n")
}
