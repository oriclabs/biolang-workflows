#!/usr/bin/env Rscript
# Day 13: Gene Expression and RNA-seq — R equivalent
#
# Uses base R: per-gene Welch t-tests and Benjamini-Hochberg correction,
# the analysis BioLang's diff_expr() runs. For real experiments DESeq2 or
# edgeR model counts properly (negative binomial) and give other numbers.
#
# Usage:
#   cd days/day-13
#   Rscript scripts/analysis.R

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

cat("=== Step 1: Loading Count Matrix ===\n")

counts <- read.csv("data/counts.csv", stringsAsFactors = FALSE)
cat(sprintf("Genes: %d\n", nrow(counts)))
cat(sprintf("Columns: %s\n", paste0("[", paste(colnames(counts), collapse = ", "), "]")))
print_table(head(counts, 5))
cat("\n")

# ── Step 2: Library Sizes ─────────────────────────────────────────────────

cat("=== Step 2: Library Sizes ===\n")

samples <- c("normal_1", "normal_2", "normal_3", "tumor_1", "tumor_2", "tumor_3")
lib_sizes <- data.frame(
  sample = samples,
  total = as.integer(colSums(counts[, samples]))
)
print_table(lib_sizes)
cat("\n")

# ── Step 3: CPM Normalization ─────────────────────────────────────────────

cat("=== Step 3: CPM Normalization ===\n")

count_matrix <- as.matrix(counts[, samples])
rownames(count_matrix) <- counts$gene

# CPM = count / total reads in the sample x 1,000,000 (edgeR::cpm() gives the same)
cpm_manual <- sweep(count_matrix, 2, colSums(count_matrix), "/") * 1e6

cat("CPM normalized (first 5 genes):\n")
print_table(data.frame(gene = counts$gene, round(cpm_manual, 1))[1:5, ])
cat(sprintf("cpm() for BRCA1 in normal_1: %s\n", num(round(cpm_manual["BRCA1", "normal_1"], 1))))
cat("\n")

# ── Step 4: TPM Normalization ─────────────────────────────────────────────

cat("=== Step 4: TPM Normalization ===\n")

gene_lengths <- read.csv("data/gene_lengths.csv", stringsAsFactors = FALSE)
# Match order
gene_order <- match(counts$gene, gene_lengths$gene)
lengths_kb <- gene_lengths$length[gene_order] / 1000

# RPK: reads per kilobase
rpk <- sweep(count_matrix, 1, lengths_kb, "/")
# TPM: normalize RPK to sum to 1M per sample
tpm_matrix <- sweep(rpk, 2, colSums(rpk), "/") * 1e6

cat("TPM normalized (first 5 genes):\n")
print_table(data.frame(gene = counts$gene, round(tpm_matrix, 1))[1:5, ])
cat("\n")

# ── Step 5: Mean Expression per Condition ─────────────────────────────────

cat("=== Step 5: Mean Expression per Condition ===\n")

normals <- c("normal_1", "normal_2", "normal_3")
tumors <- c("tumor_1", "tumor_2", "tumor_3")

gene_means <- data.frame(
  gene = counts$gene,
  normal_mean = round(rowMeans(count_matrix[, normals]), 1),
  tumor_mean = round(rowMeans(count_matrix[, tumors]), 1)
)
print_table(gene_means)
cat("\n")

# ── Step 6: Fold Change ──────────────────────────────────────────────────

cat("=== Step 6: Fold Change ===\n")

normal_means <- rowMeans(count_matrix[, normals])
tumor_means <- rowMeans(count_matrix[, tumors])
log2fc <- log2(tumor_means / normal_means)

fc_table <- data.frame(
  gene = counts$gene,
  normal_mean = round(normal_means, 1),
  tumor_mean = round(tumor_means, 1),
  log2fc = round(log2fc, 2)
)
cat("Fold changes (first 10):\n")
print_table(head(fc_table, 10))
cat("\n")

# ── Step 7: Differential Expression ─────────────────────────────────────

cat("=== Step 7: Differential Expression ===\n")

# Welch's t-test per gene (t.test() does not assume equal variances), as
# BioLang's diff_expr() runs it; log2 fold change with a pseudocount of 1
pvalues <- sapply(seq_len(nrow(count_matrix)), function(i) {
  t.test(count_matrix[i, normals], count_matrix[i, tumors])$p.value
})

de <- data.frame(
  gene = counts$gene,
  log2fc = log2((tumor_means + 1) / (normal_means + 1)),
  pvalue = pvalues,
  padj = p.adjust(pvalues, method = "BH"),
  mean_a = normal_means,
  mean_b = tumor_means
)

# Round the columns of the DE table, for display
show_de <- function(table) {
  transform(table, log2fc = round(log2fc, 2), pvalue = round(pvalue, 6),
            padj = round(padj, 6), mean_a = round(mean_a, 1), mean_b = round(mean_b, 1))
}

cat(sprintf("DE results: %d genes\n", nrow(de)))
print_table(show_de(head(de, 5)))
cat("\n")

# ── Step 8: Filter Significant Results ───────────────────────────────────

cat("=== Step 8: Significant DE Genes ===\n")

significant <- de[!is.na(de$padj) & de$padj < 0.05 & abs(de$log2fc) > 1.0, ]
significant <- significant[order(significant$padj), ]  # order() is stable

cat(sprintf("Significant DE genes (|log2FC| > 1, padj < 0.05): %d\n", nrow(significant)))
print_table(show_de(significant))

up <- sum(significant$log2fc > 0)
down <- sum(significant$log2fc < 0)
cat(sprintf("Upregulated in tumor: %d\n", up))
cat(sprintf("Downregulated in tumor: %d\n", down))
cat("\n")

# ── Step 9: Multiple Testing Correction Demo ─────────────────────────────

cat("=== Step 9: Multiple Testing Correction ===\n")

raw_pvals <- c(0.001, 0.01, 0.03, 0.04, 0.049, 0.06, 0.1)
adj <- p.adjust(raw_pvals, method = "BH")
cat("Raw vs Adjusted p-values:\n")
for (i in seq_along(raw_pvals)) {
  cat(sprintf("  %s -> %s\n", raw_pvals[i], num(round(adj[i], 4))))
}
cat("\n")

# ── Step 10: Visualization ───────────────────────────────────────────────

cat("=== Step 10: Visualization ===\n")
dir.create("results", showWarnings = FALSE)

cat("Generating volcano plot...\n")
svg("results/volcano.svg", width = 8, height = 6)
hit <- de$padj < 0.05 & abs(de$log2fc) > 1
plot(de$log2fc, -log10(de$padj), col = ifelse(hit, "firebrick", "gray"), pch = 16,
     xlab = "log2 fold change", ylab = "-log10 adjusted p", main = "Tumor vs Normal DE")
abline(v = c(-1, 1), lty = 2)
abline(h = -log10(0.05), lty = 2)
invisible(dev.off())

# The MA plot's x-axis is mean expression across both groups
cat("Generating MA plot...\n")
svg("results/ma_plot.svg", width = 8, height = 6)
plot((de$mean_a + de$mean_b) / 2, de$log2fc, pch = 16, col = "gray",
     xlab = "base_mean", ylab = "log2 fold change", main = "Tumor vs Normal MA plot")
abline(h = 0)
invisible(dev.off())
cat("Saved results/volcano.svg and results/ma_plot.svg\n")
cat("\n")

# ── Step 11: Export Results ──────────────────────────────────────────────

cat("=== Step 11: Export Results ===\n")

write.csv(significant, "results/significant_genes.csv", row.names = FALSE)
cat(sprintf("Saved %d significant genes to results/significant_genes.csv\n", nrow(significant)))

write.csv(data.frame(gene = counts$gene, normal_mean = normal_means,
                     tumor_mean = tumor_means, log2fc = log2fc),
          "results/fold_changes.csv", row.names = FALSE)
cat(sprintf("Saved fold changes for %d genes to results/fold_changes.csv\n", nrow(fc_table)))

cat("\n=== Pipeline complete ===\n")
