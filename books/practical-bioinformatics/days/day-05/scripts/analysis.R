#!/usr/bin/env Rscript
# Day 5: Data Structures for Biology — R equivalent
#
# Demonstrates vectors, lists, data.frames, sets, and interval overlaps
# using base R and dplyr.

suppressPackageStartupMessages(library(dplyr))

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

# A vector written as a BioLang list
show_list <- function(x) sprintf("[%s]", paste(if (is.double(x)) num(x) else x, collapse = ", "))

cat(strrep("=", 60), "\n")
cat("Day 5: Data Structures for Biology\n")
cat(strrep("=", 60), "\n")

# ============================================================
# 1. VECTORS (LISTS): Ordered Collections
# ============================================================
cat("\n--- 1. Lists: Ordered Collections ---\n")

expression <- c(2.1, 5.4, 3.2, 8.7, 1.1, 6.3)
cat(sprintf("Expression values: %s\n", show_list(expression)))
cat(sprintf("Mean: %s\n", num(round(mean(expression), 2))))
cat(sprintf("Median: %s\n", num(round(median(expression), 2))))
cat(sprintf("Stdev: %s\n", num(round(sd(expression), 2))))
cat(sprintf("Min: %.1f, Max: %.1f\n", min(expression), max(expression)))

sorted_expr <- sort(expression, decreasing = TRUE)
top3 <- head(sorted_expr, 3)
cat(sprintf("Top 3 values: %s\n", show_list(top3)))

# Sample filtering
samples <- c("control_1", "control_2", "treated_1", "treated_2", "treated_3")
treated <- samples[grepl("treated", samples)]
cat(sprintf("Treated samples: %s\n", show_list(treated)))
cat(sprintf("Total: %d, Treated: %d\n", length(samples), length(treated)))

# Matrix (nested structure equivalent)
data_matrix <- matrix(
  c(2.1, 3.4, 5.6,
    1.8, 4.2, 6.1,
    3.0, 2.9, 4.8),
  nrow = 3, byrow = TRUE
)
cat(sprintf("Sample 2, Gene 3: %.1f\n", data_matrix[2, 3]))

# ============================================================
# 2. LISTS (RECORDS): Structured Metadata
# ============================================================
cat("\n--- 2. Records: Structured Metadata ---\n")

gene <- list(
  symbol = "BRCA1",
  name = "BRCA1 DNA repair associated",
  chromosome = "17",
  start = 43044295,
  end = 43125483,
  strand = "+",
  biotype = "protein_coding"
)

cat(sprintf("%s on chr%s\n", gene$symbol, gene$chromosome))
cat(sprintf("Length: %d bp\n", gene$end - gene$start))
# BioLang lists record keys sorted
cat(sprintf("Keys: %s\n", show_list(sort(names(gene)))))
cat(sprintf("Has strand: %s\n", tolower("strand" %in% names(gene))))
cat(sprintf("Has expression: %s\n", tolower("expression" %in% names(gene))))

# Data frame from list of records
variants <- data.frame(
  chrom = c("chr17", "chr17", "chr7"),
  pos = c(43091434, 7674220, 55249071),
  ref_allele = c("A", "C", "C"),
  alt_allele = c("G", "T", "T"),
  gene = c("BRCA1", "TP53", "EGFR"),
  stringsAsFactors = FALSE
)

chr17_vars <- variants %>% filter(chrom == "chr17")
cat(sprintf("Chr17 variants: %d\n", nrow(chr17_vars)))

genes <- variants$gene
cat(sprintf("Affected genes: %s\n", show_list(genes)))

# ============================================================
# 3. DATA FRAMES: The Workhorse
# ============================================================
cat("\n--- 3. Tables: Analysis Results ---\n")

results <- data.frame(
  gene = c("BRCA1", "TP53", "EGFR", "MYC", "KRAS"),
  log2fc = c(2.4, -1.1, 3.8, 1.9, -0.3),
  pval = c(0.001, 0.23, 0.000001, 0.04, 0.67),
  stringsAsFactors = FALSE
)

cat(sprintf("Rows: %d, Columns: %d\n", nrow(results), ncol(results)))
cat(sprintf("Columns: %s\n", show_list(colnames(results))))

# Filter and sort
significant <- results %>%
  filter(pval < 0.05) %>%
  arrange(log2fc)
cat("Significant genes (sorted by log2fc):\n")
print_table(significant)

# Select columns
gene_pvals <- results %>% select(gene, pval)
cat("Gene-pval pairs:\n")
print_table(head(gene_pvals, 3))

# Mutate — add column
annotated <- results %>% mutate(significant = pval < 0.05)
cat("With significance flag:\n")
print_table(head(annotated, 3))

# Group by direction
direction_counts <- results %>%
  mutate(direction = ifelse(log2fc > 0, "up", "down")) %>%
  group_by(direction) %>%
  summarize(count = n(), .groups = "drop")
cat("Counts by direction:\n")
print_table(direction_counts)

# ============================================================
# 4. SETS: Unique Membership and Comparisons
# ============================================================
cat("\n--- 4. Sets: Venn Diagram Logic ---\n")

experiment_a <- c("BRCA1", "TP53", "EGFR", "MYC", "KRAS")
experiment_b <- c("TP53", "EGFR", "PTEN", "RB1", "MYC")

shared <- intersect(experiment_a, experiment_b)
only_a <- setdiff(experiment_a, experiment_b)
only_b <- setdiff(experiment_b, experiment_a)
all_genes <- union(experiment_a, experiment_b)

# BioLang prints a set as #{...}
cat(sprintf("Experiment A: #{%s}\n", paste(experiment_a, collapse = ", ")))
cat(sprintf("Experiment B: #{%s}\n", paste(experiment_b, collapse = ", ")))
cat(sprintf("Shared genes: #{%s}\n", paste(shared, collapse = ", ")))
cat(sprintf("Only in A: #{%s}\n", paste(only_a, collapse = ", ")))
cat(sprintf("Only in B: #{%s}\n", paste(only_b, collapse = ", ")))
cat(sprintf("Total unique: %d\n", length(all_genes)))

# ============================================================
# 5. GENOMIC INTERVALS: Coordinates and Overlaps
# ============================================================
cat("\n--- 5. Genomic Intervals ---\n")

regions <- data.frame(
  chrom = c("chr17", "chr17", "chr17"),
  start = c(43125283L, 43124017L, 43125000L),
  end = c(43125483L, 43124115L, 43125600L),
  name = c("promoter", "exon1", "enhancer"),
  stringsAsFactors = FALSE
)

# BioLang shows an interval's strand after it; (.) means none
cat(sprintf("Promoter: chr17:%d-%d(.)\n", regions$start[1], regions$end[1]))
cat(sprintf("Exon 1: chr17:%d-%d(.)\n", regions$start[2], regions$end[2]))
cat(sprintf("Enhancer: chr17:%d-%d(.)\n", regions$start[3], regions$end[3]))

# Query overlaps manually (GenomicRanges would be used in practice)
q_chrom <- "chr17"
q_start <- 43125300
q_end <- 43125400

hits <- regions %>%
  filter(chrom == q_chrom & start < q_end & end > q_start) %>%
  arrange(start)  # BioLang's interval tree returns the hits sorted by start
cat(sprintf("Regions overlapping %s:%d-%d: %d\n", q_chrom, q_start, q_end, nrow(hits)))
print_table(hits)

# ============================================================
# 6. COMBINING STRUCTURES: Real Analysis Pattern
# ============================================================
cat("\n--- 6. Combining Structures ---\n")

samples_list <- list(
  list(id = "S1", condition = "control", genes = c("BRCA1", "TP53", "EGFR")),
  list(id = "S2", condition = "treated", genes = c("TP53", "MYC", "KRAS", "EGFR")),
  list(id = "S3", condition = "treated", genes = c("BRCA1", "TP53", "PTEN"))
)

# Core genes across all samples
all_gene_sets <- lapply(samples_list, function(s) s$genes)
common <- Reduce(intersect, all_gene_sets)
cat(sprintf("Core genes (in all samples): #{%s}\n", paste(common, collapse = ", ")))

# Treatment-specific genes
treated_sets <- lapply(
  Filter(function(s) s$condition == "treated", samples_list),
  function(s) s$genes
)
control_sets <- lapply(
  Filter(function(s) s$condition == "control", samples_list),
  function(s) s$genes
)
treated_genes <- Reduce(union, treated_sets)
control_genes <- Reduce(union, control_sets)
treatment_specific <- setdiff(treated_genes, control_genes)
cat(sprintf("Treatment-specific genes: #{%s}\n", paste(treatment_specific, collapse = ", ")))

# Summary
summary_df <- data.frame(
  category = c("Core (all samples)", "Treatment-specific", "Control genes", "Treated genes"),
  count = c(length(common), length(treatment_specific), length(control_genes), length(treated_genes)),
  stringsAsFactors = FALSE
)
cat("Summary:\n")
print_table(summary_df)

cat("\n", strrep("=", 60), "\n", sep = "")
cat("Day 5 complete! Week 1 foundations finished.\n")
cat(strrep("=", 60), "\n")
