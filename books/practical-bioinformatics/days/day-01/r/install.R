# R packages for "Practical Bioinformatics in 30 Days"
# Run this script once before starting the exercises:
#   Rscript install.R

# CRAN packages
install.packages(c(
  "dplyr",
  "tidyr",
  "jsonlite",
  "httr",
  "httr2",
  "rentrez",
  "digest",
  "futile.logger",
  "ggplot2",
  "pheatmap",
  "survival",
  "survminer",
  "pROC",
  "ape",
  "ggseqlogo"
), repos = "https://cran.r-project.org")

# Bioconductor packages (optional — used in later chapters)
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cran.r-project.org")
}
BiocManager::install(c("Biostrings", "ShortRead", "GenomicRanges", "rtracklayer"), ask = FALSE)
