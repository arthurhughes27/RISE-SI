# Creates the folders that are not in the repository (see .gitignore) and checks that the raw data are in place.
# Run once from the project root after cloning, then again after copying the raw files into data-raw/.

folders <- c("data-raw", "data", "output")
for (d in folders) dir.create(d, showWarnings = FALSE)

raw_files <- c(
  "all_noNorm_eset.rds",                       # Immune Signatures 2 gene expression (ExpressionSet)
  "hai_2025-01-10_01-13-41.xlsx",              # haemagglutination inhibition titres
  "neut_ab_titer_2025-01-10_01-13-22.xlsx",    # neutralising antibody titres
  "BTM_for_GSEA_20131008.gmt"                  # blood transcription modules
)
missing <- raw_files[!file.exists(file.path("data-raw", raw_files))]

if (length(missing) == 0) {
  message("All raw files are in data-raw/. Next: source(\"analysis/run_main_analysis.R\")")
} else {
  message("Copy these files into data-raw/:\n", paste0("  ", missing, collapse = "\n"))
}

rm(list = ls())
