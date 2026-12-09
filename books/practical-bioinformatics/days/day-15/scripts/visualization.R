#!/usr/bin/env Rscript
# Day 15: Publication-Quality Visualization — R equivalent
#
# Figures are drawn with ggplot2 and saved as SVG with R's own svg() device
# (ggsave's default SVG writer needs the svglite package). The quick terminal
# plots BioLang draws (histogram, bar chart, boxplot, heatmap, sparklines,
# dotplot, quality and coverage tracks) are drawn by small functions below,
# character for character.

suppressPackageStartupMessages({
  library(ggplot2)
  library(Biostrings)
})

dir.create("figures", showWarnings = FALSE)

SPARK <- strsplit("▁▂▃▄▅▆▇█", "")[[1]]
BLOCK <- "█"

# Round half away from zero, as BioLang does (R's round() rounds half to even)
half_up <- function(x) sign(x) * floor(abs(x) + 0.5)

save_svg <- function(plot, path, width = 8, height = 6) {
  ggsave(path, plot, width = width, height = height, device = svg)
}

sparkline <- function(values) {
  lo <- min(values)
  span <- max(values) - lo
  if (span < 1e-15) return(strrep(SPARK[4], length(values)))
  paste(SPARK[pmin(half_up((values - lo) / span * 7), 7) + 1], collapse = "")
}

text_histogram <- function(values, bins) {
  lo_all <- min(values)
  width <- (max(values) - lo_all) / bins
  idx <- pmin(floor((values - lo_all) / width), bins - 1)
  counts <- tabulate(idx + 1, nbins = bins)
  cat(sprintf("Histogram (n=%d, bins=%d):\n", length(values), bins))
  for (i in seq_len(bins)) {
    lo <- lo_all + (i - 1) * width
    bar <- strrep(BLOCK, floor(counts[i] / max(counts) * 40))
    cat(sprintf("  [%8.1f, %8.1f%s |%s %d\n", lo, lo + width,
                if (i == bins) "]" else ")", bar, counts[i]))
  }
}

# One bar per entry, in the order given, the largest 40 characters long
text_bar_chart <- function(counts) {
  label_width <- max(nchar(names(counts)))
  for (label in names(counts)) {
    bar <- strrep(BLOCK, half_up(counts[[label]] / max(counts) * 40))
    cat(sprintf("  %*s |%s %d\n", label_width, label, bar, counts[[label]]))
  }
}

# Box from Q1 to Q3 with the median; Tukey whiskers (1.5 IQR)
text_boxplot <- function(name, values, width = 60) {
  s <- sort(values)
  # Linear interpolation (quantile() type 7), in the arithmetic BioLang uses,
  # so values that land on a rounding edge (5.175) print the same
  q <- sapply(c(0.25, 0.5, 0.75), function(p) {
    h <- (length(s) - 1) * p
    lower <- floor(h) + 1
    upper <- min(lower + 1, length(s))
    s[lower] + (h - floor(h)) * (s[upper] - s[lower])
  })
  iqr <- q[3] - q[1]
  fences <- c(q[1] - 1.5 * iqr, q[3] + 1.5 * iqr)
  whisker_lo <- min(s[s >= fences[1]][1], q[1])
  whisker_hi <- max(rev(s[s <= fences[2]])[1], q[3])
  outliers <- s[s < fences[1] | s > fences[2]]
  at <- function(v) half_up((v - s[1]) / (s[length(s)] - s[1]) * (width - 1)) + 1
  chars <- rep(" ", width)
  chars[at(outliers)] <- "o"
  chars[at(whisker_lo):at(whisker_hi)] <- "─"
  chars[at(whisker_lo)] <- "├"
  chars[at(whisker_hi)] <- "┤"
  chars[at(q[1])] <- "["
  chars[at(q[3])] <- "]"
  chars[at(q[2])] <- "|"
  lo <- sprintf("%.2f", s[1])
  cat(sprintf("  %s\n", name))
  cat("  ", sub(" +$", "", paste(chars, collapse = "")), "\n", sep = "")
  cat(sprintf("  %s%*s\n", lo, width - nchar(lo), sprintf("%.2f", s[length(s)])))
  cat(sprintf("  n=%d  mean=%.2f  median=%.2f  Q1=%.2f  Q3=%.2f%s\n", length(s), mean(s),
              q[2], q[1], q[3], if (length(outliers)) sprintf("  outliers=%d", length(outliers)) else ""))
}

# One shade per cell, scaled over the whole table; rows are numbered
text_heatmap <- function(m) {
  shades <- c(" ", "░", "▒", "▓", "█")
  lo <- min(m, na.rm = TRUE)
  hi <- max(m, na.rm = TRUE)
  names <- sprintf("row%d", seq_len(nrow(m)) - 1)
  w <- max(nchar(names))
  cat("  ", strrep(" ", w), "  ", paste0(substr(colnames(m), 1, 2), " ", collapse = ""), "\n", sep = "")
  for (r in seq_len(nrow(m))) {
    cells <- shades[pmin(half_up((m[r, ] - lo) / (hi - lo) * 4), 4) + 1]
    cat(sprintf("  %*s  %s\n", w, names[r], paste0(cells, "  ", collapse = "")))
  }
}

# A dot where a window of seq1 and one of seq2 agree in >= threshold bases
text_dotplot <- function(seq1, seq2, window = 3, threshold = 3) {
  windows <- function(s) substring(s, 1:(nchar(s) - window + 1), window:nchar(s))
  w1 <- windows(seq1)
  w2 <- windows(seq2)
  cat("  Dotplot\n")
  cat(sprintf("  seq1: %d bp  seq2: %d bp  window=%d\n", nchar(seq1), nchar(seq2), window))
  for (b in w2) {
    same <- sapply(w1, function(a) sum(strsplit(a, "")[[1]] == strsplit(b, "")[[1]]))
    cat("  ", paste(ifelse(same >= threshold, "●", "·"), collapse = ""), "\n", sep = "")
  }
}

# Per-base quality as a sparkline (scores capped at 42), with a summary
text_quality <- function(quals) {
  cat("  Quality per base position\n")
  cat(sprintf("  %s\n", sparkline(pmin(pmax(quals / 42, 0), 1) * 42)))
  cat(sprintf("  n=%d min=%.0f max=%.0f mean=%.1f\n", length(quals), min(quals),
              max(quals), mean(quals)))
}

# Read depth over the region the intervals span, binned to `width` characters
text_coverage <- function(intervals, width = 80) {
  start <- min(intervals[, 1])
  end <- max(intervals[, 2])
  span <- max(end - start, 1)
  depth <- integer(span)
  for (k in seq_len(nrow(intervals))) {
    from <- max(intervals[k, 1] - start, 0)
    to <- min(intervals[k, 2] - start, span)
    if (to > from) depth[(from + 1):to] <- depth[(from + 1):to] + 1L
  }
  bin_size <- max(span / width, 1)
  binned <- c()
  i <- 0
  while (floor(i) < span) {
    lo <- floor(i)
    hi <- min(floor(i + bin_size), span)
    if (lo < hi) binned <- c(binned, mean(depth[(lo + 1):hi]))
    i <- i + bin_size
  }
  cat(sprintf("  region:%d-%d\n", start, end))
  cat(sprintf("  %s\n", sparkline(binned)))
  cat(sprintf("  max_depth=%d  mean_depth=%.1f  intervals=%d\n", max(depth),
              mean(depth), nrow(intervals)))
}

de_class <- function(de) {
  ifelse(de$padj < 0.05 & de$log2fc > 1, "Up",
         ifelse(de$padj < 0.05 & de$log2fc < -1, "Down", "NS"))
}

volcano <- function(de, path, title) {
  p <- ggplot(transform(de, sig = de_class(de)), aes(x = log2fc, y = -log10(padj), color = sig)) +
    geom_point(alpha = 0.7) +
    scale_color_manual(values = c("Up" = "red", "Down" = "blue", "NS" = "grey60")) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey50") +
    labs(title = title, x = "log2 Fold Change", y = "-log10(adjusted p-value)") +
    theme_minimal()
  save_svg(p, path)
}

ma_plot <- function(de, path, title) {
  p <- ggplot(transform(de, sig = de_class(de)), aes(x = log10(baseMean), y = log2fc, color = sig)) +
    geom_point(alpha = 0.7) +
    scale_color_manual(values = c("Up" = "red", "Down" = "blue", "NS" = "grey60")) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    labs(title = title, x = "log10(baseMean)", y = "log2 Fold Change") +
    theme_minimal()
  save_svg(p, path)
}

heatmap_svg <- function(m, path, title) {
  long <- data.frame(row = rep(rownames(m), ncol(m)), column = rep(colnames(m), each = nrow(m)),
                     value = as.vector(m))
  long$row <- factor(long$row, levels = rev(rownames(m)))
  p <- ggplot(long, aes(x = column, y = row, fill = value)) +
    geom_tile() +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal()
  save_svg(p, path, width = 6, height = max(3, nrow(m) * 0.3))
}

# ── Step 1: Basic plots ────────────────────────────────────────────

cat("=== Step 1: Basic Plots ===\n\n")

cat("--- Scatter Plot ---\n")
scatter_df <- data.frame(x = c(1, 2, 3, 4, 5), y = c(2.1, 3.9, 6.2, 7.8, 10.1))
p <- ggplot(scatter_df, aes(x = x, y = y)) +
  geom_point(color = "steelblue", size = 3) +
  labs(title = "Gene Expression Correlation") +
  theme_minimal()
save_svg(p, "figures/scatter.svg", width = 6, height = 4)
cat("Saved figures/scatter.svg\n\n")

values <- c(2.1, 3.5, 4.2, 5.8, 6.1, 7.3, 3.8, 5.5, 4.9, 6.7, 3.2, 5.1)
cat("--- Histogram ---\n")
text_histogram(values, 6)
cat("\n")

cat("--- Bar Chart ---\n")
text_bar_chart(c(SNP = 3500, Insertion = 450, Deletion = 520, MNV = 30))
cat("\n")

groups <- list(
  control = c(5.2, 4.8, 5.1, 4.9, 5.3, 5.0),
  treated = c(8.1, 7.9, 8.5, 7.6, 8.3, 8.0),
  resistant = c(5.5, 5.3, 5.8, 5.1, 5.6, 5.4)
)
cat("--- Boxplot ---\n")
for (name in names(groups)) text_boxplot(name, groups[[name]])
cat("\n")

# ── Step 2: Bioinformatics-specific plots ──────────────────────────

cat("=== Step 2: Bioinformatics-Specific Plots ===\n\n")

de <- read.csv("data/de_results.csv")
cat(sprintf("Loaded DE results: %d genes\n\n", nrow(de)))

cat("--- Volcano Plot ---\n")
volcano(de, "figures/volcano.svg", "Basal vs Luminal A")
cat("Saved figures/volcano.svg\n\n")

cat("--- MA Plot ---\n")
ma_plot(de, "figures/ma_plot.svg", "MA Plot - Basal vs Luminal A")
cat("Saved figures/ma_plot.svg\n\n")

gwas <- read.csv("data/gwas_results.csv")
cat(sprintf("Loaded GWAS results: %d variants\n", nrow(gwas)))
cat("--- Manhattan Plot ---\n")
gwas <- gwas[order(gwas$chr, gwas$pos), ]
gwas$index <- seq_len(nrow(gwas))
p <- ggplot(gwas, aes(x = index, y = -log10(pvalue), color = factor(chr %% 2))) +
  geom_point(size = 1.5) +
  scale_color_manual(values = c("steelblue", "navy"), guide = "none") +
  geom_hline(yintercept = -log10(5e-8), linetype = "dashed", color = "red") +
  labs(title = "GWAS Results", x = "Chromosome", y = "-log10(p)") +
  theme_minimal()
save_svg(p, "figures/manhattan.svg", width = 10, height = 4)
cat("Saved figures/manhattan.svg\n\n")

expr_matrix <- rbind(
  BRCA1 = c(S1 = 2.4, S2 = 3.1, S3 = 1.8),
  TP53 = c(S1 = -1.2, S2 = -0.8, S3 = -1.5),
  EGFR = c(S1 = 4.1, S2 = 3.8, S3 = 4.5),
  MYC = c(S1 = 1.9, S2 = 2.2, S3 = 1.7)
)
cat("--- Heatmap ---\n")
heatmap_svg(expr_matrix, "figures/heatmap.svg", "Expression Heatmap")
cat("Saved figures/heatmap.svg\n")
cat("Quick look in the terminal (rows in table order: BRCA1, TP53, EGFR, MYC):\n")
text_heatmap(expr_matrix)
cat("\n")

features <- data.frame(
  name = c("BRCA1", "NBR2", "variant1"),
  start = c(43044295, 43170245, 43104956),
  end = c(43125483, 43176514, 43104960),
  strand = c("+", "-", "+"),
  lane = 1:3
)
cat("--- Genome Track ---\n")
p <- ggplot(features) +
  geom_rect(aes(xmin = start, xmax = pmax(end, start + 300), ymin = lane, ymax = lane + 0.6,
                fill = strand)) +
  geom_text(aes(x = start, y = lane + 0.8, label = name), hjust = 0, size = 3) +
  labs(title = "BRCA1 Locus", x = "chr17 position", y = NULL) +
  theme_minimal()
save_svg(p, "figures/genome_track.svg", width = 10, height = 2.5)
cat("Saved figures/genome_track.svg\n\n")

# ── Step 3: Quick visualization tools ──────────────────────────────

cat("=== Step 3: Quick Visualization Tools ===\n\n")

cat(sprintf("Sparkline: %s\n", sparkline(c(3, 5, 2, 8, 4, 7, 1, 6))))
cat(sprintf("Quality:   %s\n", sparkline(c(30, 32, 35, 34, 33, 31, 28, 25, 22, 18))))
cat("\n")

cat("--- Dotplot ---\n")
text_dotplot("ATCGATCGATCG", "ATCGTTGATCG", window = 3)
cat("\n")

first_read <- readQualityScaledDNAStringSet("data/sample.fastq")[1]
cat("--- Quality Plot (first read) ---\n")
text_quality(as(quality(first_read), "IntegerList")[[1]])
cat("\n")

cat("--- Coverage ---\n")
text_coverage(rbind(c(100, 300), c(200, 500), c(250, 400), c(600, 800)))
cat("\n")

# ── Step 4: SVG export ─────────────────────────────────────────────

cat("=== Step 4: SVG Export ===\n\n")

volcano(de, "figures/fig1_volcano.svg", "A) Differential Expression")
cat("Saved figures/fig1_volcano.svg\n")
ma_plot(de, "figures/fig2_ma.svg", "B) MA Plot")
cat("Saved figures/fig2_ma.svg\n")
top <- de[de$padj < 0.01, ]
top <- head(top[order(top$padj), ], 20)
heatmap_svg(matrix(top$log2fc, dimnames = list(top$gene, "log2fc")),
            "figures/fig3_heatmap.svg", "C) Top 20 DE Genes (log2FC)")
cat("Saved figures/fig3_heatmap.svg\n")
p <- ggplot(data.frame(x = values), aes(x = x)) +
  geom_histogram(bins = 6, fill = "steelblue", color = "white") +
  labs(title = "D) Expression Distribution", x = "Expression", y = "Count") +
  theme_minimal()
save_svg(p, "figures/fig4_histogram.svg", width = 6, height = 4)
cat("Saved figures/fig4_histogram.svg\n\n")

# ── Step 5: DE summary ─────────────────────────────────────────────

cat("=== Step 5: DE Summary ===\n\n")

up <- sum(de$padj < 0.05 & de$log2fc > 1)
down <- sum(de$padj < 0.05 & de$log2fc < -1)
ns <- nrow(de) - up - down
cat(sprintf("Upregulated (padj<0.05, log2FC>1):   %d\n", up))
cat(sprintf("Downregulated (padj<0.05, log2FC<-1): %d\n", down))
cat(sprintf("Not significant:                      %d\n", ns))
cat("\n")
text_bar_chart(c(Up = up, Down = down, NS = ns))
cat("\nDone. All figures saved to figures/\n")
