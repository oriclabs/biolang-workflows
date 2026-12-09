#!/usr/bin/env Rscript
# Day 10: Table Analysis Pipeline (R/dplyr equivalent)
#
# Run init.bl first to generate data files, then:
#   Rscript r/install.R
#   Rscript scripts/analysis.R

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

# A float written the way BioLang prints it: the fewest digits that read
# back as the same number, never in e-notation, 1.0 rather than 1, NA as nil
num <- function(x) vapply(x, function(v) {
  if (is.na(v)) return("nil")
  if (is.finite(v) && v == round(v) && abs(v) < 1e15) return(sprintf("%.1f", v))
  for (d in 15:17) if (as.numeric(sprintf("%.*g", d, v)) == v) break
  trimws(formatC(v, digits = d, format = "fg"))
}, "")

# Print a data frame the way BioLang prints a table
print_table <- function(df) {
  df <- as.data.frame(df)
  tag <- function(x) {
    if (is.logical(x)) "<bool>" else if (is.integer(x)) "<int>"
    else if (is.numeric(x)) "<dbl>" else "<str>"
  }
  show <- function(x) {
    if (is.logical(x)) tolower(x) else if (is.double(x)) num(x) else as.character(x)
  }
  header <- names(df)
  types <- vapply(df, tag, "")
  cells <- lapply(df, show)
  widths <- pmax(nchar(header), nchar(types), vapply(cells, function(x) max(0L, nchar(x)), 0L))
  line <- function(v) sub(" +$", "", paste(sprintf(" %-*s ", widths, v), collapse = "|"))
  cat(sprintf("Table: %d rows x %d cols\n", nrow(df), ncol(df)))
  cat(line(header), "\n", line(types), "\n", sep = "")
  rule <- paste(strrep("-", widths + 2), collapse = "+")
  cat(" ", substr(rule, 2, nchar(rule) - 1), "\n", sep = "")
  for (i in seq_len(nrow(df))) cat(line(vapply(cells, `[`, "", i)), "\n", sep = "")
  cat("\n")
}

# Add numbers one after another, as BioLang does; R's mean() and sum()
# accumulate in extended precision, so the last digit can differ
plain_mean <- function(x) Reduce(`+`, x, accumulate = FALSE) / length(x)

# Rows per value, most first; ties keep the order values first appear,
# as BioLang's count_by() gives them
count_by <- function(df, column) {
  keys <- as.character(df[[column]])
  counts <- table(factor(keys, levels = unique(keys)))
  counts <- counts[order(-counts)]  # order() is stable
  data.frame(count = as.integer(counts), key = names(counts))
}

# Per-column count, missing values, mean, sample std, min and max, as
# BioLang's describe() gives them (NA, printed nil, for text columns)
describe <- function(df) {
  do.call(rbind, lapply(names(df), function(column) {
    x <- df[[column]]
    numeric <- is.numeric(x)
    v <- x[!is.na(x)]
    m <- if (numeric) plain_mean(v) else NA_real_
    data.frame(column = column, dtype = if (numeric) "float" else "str",
               count = length(x), null_count = sum(is.na(x)), mean = m,
               std = if (numeric) sqrt(Reduce(`+`, (v - m)^2) / (length(v) - 1)) else NA_real_,
               min = if (numeric) min(v) else NA_real_,
               max = if (numeric) max(v) else NA_real_)
  }))
}

# ── Step 1: Load data ───────────────────────────────────────────────

expr <- read.csv("data/expression.csv", stringsAsFactors = FALSE,
                 colClasses = c(chr = "character"))
gene_info <- read.csv("data/gene_info.csv", stringsAsFactors = FALSE)

cat(sprintf("Expression data: %d genes x %d columns\n", nrow(expr), ncol(expr)))
cat(sprintf("Columns: %s\n", paste0("[", paste(colnames(expr), collapse = ", "), "]")))
cat(sprintf("Gene info: %d annotations\n\n", nrow(gene_info)))

# ── Step 2: Explore ─────────────────────────────────────────────────

cat("=== First 5 rows ===\n")
print_table(head(expr, 5))
cat("\n")

cat("=== Summary statistics ===\n")
print_table(describe(expr))
cat("\n")

# ── Step 3: Add derived columns ─────────────────────────────────────

analyzed <- expr %>%
  mutate(
    significant = padj < 0.05,
    direction = ifelse(log2fc > 0, "up", "down"),
    neg_log_p = -log10(pval)
  )

cat("=== With derived columns (first 5) ===\n")
print_table(head(analyzed, 5))
cat("\n")

# ── Step 4: Filter significant genes ────────────────────────────────

sig_genes <- analyzed %>% filter(significant)
cat(sprintf("Significant genes: %d of %d\n", nrow(sig_genes), nrow(analyzed)))

sig_up <- analyzed %>% filter(significant, direction == "up")
sig_down <- analyzed %>% filter(significant, direction == "down")
cat(sprintf("  Upregulated: %d\n", nrow(sig_up)))
cat(sprintf("  Downregulated: %d\n\n", nrow(sig_down)))

# ── Step 5: Count by category ──────────────────────────────────────

cat("=== Genes per chromosome ===\n")
chr_counts <- count_by(analyzed, "chr")
print_table(chr_counts)
cat("\n")

cat("=== Genes by biotype ===\n")
biotype_counts <- count_by(analyzed, "biotype")
print_table(biotype_counts)
cat("\n")

# ── Step 6: Group and summarize ─────────────────────────────────────

cat("=== Significant genes by direction ===\n")
direction_summary <- sig_genes %>%
  group_by(direction) %>%
  summarise(
    count = n(),
    mean_fc = plain_mean(log2fc),
    min_padj = min(padj),
    .groups = "drop"
  )
print_table(direction_summary)
cat("\n")

# ── Step 7: Join with annotations ───────────────────────────────────

annotated <- analyzed %>% left_join(gene_info, by = "gene")
cat(sprintf("Annotated table: %d rows x %d columns\n", nrow(annotated), ncol(annotated)))

missing <- analyzed %>% anti_join(gene_info, by = "gene")
cat(sprintf("Genes without annotations: %d\n\n", nrow(missing)))

# ── Step 8: Top 10 most significant ─────────────────────────────────

cat("=== Top 10 most significant genes ===\n")
top10 <- annotated %>%
  filter(significant) %>%
  arrange(padj) %>%
  head(10) %>%
  select(gene, log2fc, padj, direction, pathway)
print_table(top10)
cat("\n")

# ── Step 9: Pathway summary ─────────────────────────────────────────

cat("=== Pathway summary (significant genes only) ===\n")
pathway_summary <- annotated %>%
  filter(significant) %>%
  group_by(pathway) %>%
  summarise(
    n_genes = n(),
    mean_fc = plain_mean(log2fc),
    .groups = "drop"
  )
print_table(pathway_summary)
cat("\n")

# ── Step 10: Pivot demonstration ────────────────────────────────────

cat("=== Pivot: long to wide ===\n")
long_data <- tibble(
  gene = c("BRCA1", "BRCA1", "TP53", "TP53", "EGFR", "EGFR"),
  sample = c("Control", "Treated", "Control", "Treated", "Control", "Treated"),
  expression = c(5.2, 8.1, 3.4, 7.6, 2.1, 9.3)
)

cat("Long format:\n")
print_table(long_data)

wide_data <- long_data %>%
  pivot_wider(names_from = sample, values_from = expression)
cat("Wide format:\n")
print_table(wide_data)

back_to_long <- wide_data %>%
  pivot_longer(cols = c(Control, Treated), names_to = "sample", values_to = "expression")
cat("Back to long:\n")
print_table(back_to_long)
cat("\n")

# ── Step 11: Window functions ───────────────────────────────────────

cat("=== Ranked by significance ===\n")
ranked <- sig_genes %>%
  arrange(padj) %>%
  mutate(row_number = row_number()) %>%
  select(gene, log2fc, padj, row_number) %>%
  head(5)
print_table(ranked)
cat("\n")

# ── Step 12: Export results ─────────────────────────────────────────

dir.create("results", showWarnings = FALSE)
write.csv(annotated, "results/annotated_results.csv", row.names = FALSE)
cat("Saved: results/annotated_results.csv\n")
cat("Done!\n")
