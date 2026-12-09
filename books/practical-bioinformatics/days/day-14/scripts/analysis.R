#!/usr/bin/env Rscript
# Day 14: Statistics for Bioinformatics — R equivalent

# A float written the way BioLang prints it: the fewest digits that read
# back as the same number, never in e-notation, 1.0 rather than 1, NA as nil
num <- function(x) vapply(x, function(v) {
  if (is.na(v)) return("nil")
  if (is.finite(v) && v == round(v) && abs(v) < 1e15) return(sprintf("%.1f", v))
  for (d in 15:17) if (as.numeric(sprintf("%.*g", d, v)) == v) break
  trimws(formatC(v, digits = d, format = "fg"))
}, "")

# Round as BioLang does: x * 10^places to the nearest whole number, halves
# away from zero. (R's round() works on the exact binary value, so it gives
# 3.92 for a 3.925 that BioLang shows as 3.93.)
bl_round <- function(x, places) {
  factor <- 10^places
  sign(x) * floor(abs(x) * factor + 0.5) / factor
}

# Linear interpolation between order statistics (quantile() type 7, R's
# default), written as BioLang computes it
quantile7 <- function(x, q) {
  x <- sort(x)
  pos <- q * (length(x) - 1)
  frac <- pos - floor(pos)
  x[floor(pos) + 1] * (1 - frac) + x[ceiling(pos) + 1] * frac
}

# Add numbers one after another, as BioLang does; R's sum() accumulates in
# extended precision, so the last digit can differ
plain_sum <- function(x) Reduce(`+`, x, accumulate = FALSE)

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

# Per-column count, missing values, mean, sample std, min and max, as
# BioLang's describe() gives them (NA, printed nil, for text columns)
describe <- function(df) {
  do.call(rbind, lapply(names(df), function(column) {
    x <- df[[column]]
    numeric <- is.numeric(x)
    v <- if (numeric) as.numeric(x[!is.na(x)]) else numeric(0)
    m <- if (numeric) plain_sum(v) / length(v) else NA_real_
    data.frame(column = column,
               dtype = if (is.integer(x)) "int" else if (numeric) "float" else "str",
               count = length(x), null_count = sum(is.na(x)), mean = m,
               std = if (numeric) sqrt(plain_sum((v - m)^2) / (length(v) - 1)) else NA_real_,
               min = if (numeric) min(v) else NA_real_,
               max = if (numeric) max(v) else NA_real_)
  }))
}

# Step 1: Descriptive statistics
cat("=== Step 1: Descriptive Statistics ===\n\n")

expression <- c(5.2, 8.1, 3.4, 6.7, 4.1, 9.3, 7.5, 2.8)
cat(sprintf("Mean:     %s\n", num(bl_round(mean(expression), 2))))
cat(sprintf("Median:   %s\n", num(bl_round(median(expression), 2))))
cat(sprintf("Stdev:    %s\n", num(bl_round(sd(expression), 2))))
cat(sprintf("Variance: %s\n", num(bl_round(var(expression), 2))))
cat(sprintf("Min:      %s\n", num(min(expression))))
cat(sprintf("Max:      %s\n", num(max(expression))))
cat(sprintf("Range:    %s\n", num(bl_round(max(expression) - min(expression), 2))))
cat(sprintf("Q25:      %s\n", num(bl_round(quantile7(expression, 0.25), 2))))
cat(sprintf("Q75:      %s\n", num(bl_round(quantile7(expression, 0.75), 2))))
cat("\n")

data <- read.csv("data/experiment.csv", stringsAsFactors = FALSE)
cat("Experiment data summary:\n")
print_table(describe(data))
cat("\n")

# Step 2: t-tests (t.test() is Welch's unless var.equal = TRUE)
cat("=== Step 2: t-tests ===\n\n")

normal <- c(5.2, 4.8, 5.1, 4.9, 5.3)
tumor <- c(8.1, 7.9, 8.5, 7.6, 8.3)
result <- t.test(normal, tumor)
cat("Two-sample t-test:\n")
cat(sprintf("  t-statistic: %s\n", num(bl_round(result$statistic[[1]], 3))))
cat(sprintf("  p-value: %.6e\n", result$p.value))
cat(sprintf("  Significant: %s\n", tolower(result$p.value < 0.05)))
cat("\n")

before <- c(10.2, 8.5, 12.1, 9.8, 11.3)
after <- c(7.1, 6.2, 8.5, 7.0, 8.8)
result <- t.test(before, after, paired = TRUE)
cat(sprintf("Paired t-test p-value: %.6e\n", result$p.value))
cat("\n")

observed <- c(2.1, 1.9, 2.3, 2.0, 2.2)
result <- t.test(observed, mu = 2.0)
cat(sprintf("One-sample t-test p-value: %.6e\n", result$p.value))
cat("\n")

# Step 3: Wilcoxon rank-sum (exact for small samples without ties)
cat("=== Step 3: Wilcoxon Rank-Sum Test ===\n\n")

control <- c(1.2, 3.5, 2.1, 4.8, 1.5)
treated <- c(5.2, 8.1, 6.3, 9.5, 7.2)
result <- wilcox.test(control, treated)
cat(sprintf("Wilcoxon p-value: %s\n", num(result$p.value)))
cat("\n")

# Step 4: ANOVA
cat("=== Step 4: ANOVA ===\n\n")

ctrl <- c(5.0, 4.8, 5.2, 4.9)
low_dose <- c(6.5, 7.1, 6.8, 6.3)
high_dose <- c(9.2, 8.8, 9.5, 9.0)
groups <- factor(rep(c("ctrl", "low", "high"), each = 4))
values <- c(ctrl, low_dose, high_dose)
result <- summary(aov(values ~ groups))
cat(sprintf("ANOVA F-statistic: %s\n", num(bl_round(result[[1]]$`F value`[1], 2))))
cat(sprintf("ANOVA p-value: %.6e\n", result[[1]]$`Pr(>F)`[1]))
cat("\n")

# Follow-up pairwise comparisons
pairs <- list(
  list(name = "control vs low", a = ctrl, b = low_dose),
  list(name = "control vs high", a = ctrl, b = high_dose),
  list(name = "low vs high", a = low_dose, b = high_dose)
)
raw_ps <- sapply(pairs, function(p) t.test(p$a, p$b)$p.value)
adj_ps <- p.adjust(raw_ps, method = "BH")
cat("Pairwise comparisons (BH-adjusted):\n")
for (i in seq_along(pairs)) {
  cat(sprintf("  %s: p = %s\n", pairs[[i]]$name, num(bl_round(adj_ps[i], 4))))
}
cat("\n")

# Step 5: Correlation
cat("=== Step 5: Correlation ===\n\n")

gene_a <- c(2.1, 3.5, 4.2, 5.8, 6.1, 7.3)
gene_b <- c(1.8, 3.2, 3.9, 5.5, 6.4, 7.0)
cat(sprintf("Pearson r: %s\n", num(bl_round(cor(gene_a, gene_b), 3))))
cat(sprintf("Spearman rho: %s\n", num(bl_round(cor(gene_a, gene_b, method = "spearman"), 3))))
cat(sprintf("Kendall tau: %s\n", num(bl_round(cor(gene_a, gene_b, method = "kendall"), 3))))
cat("\n")

# Step 6: Linear regression
cat("=== Step 6: Linear Regression ===\n\n")

x <- c(1.0, 2.0, 3.0, 4.0, 5.0, 6.0)
y <- c(2.1, 3.9, 6.2, 7.8, 10.1, 12.3)
model <- lm(y ~ x)
s <- summary(model)
cat(sprintf("Slope: %s\n", num(bl_round(coef(model)[[2]], 3))))
cat(sprintf("Intercept: %s\n", num(bl_round(coef(model)[[1]], 3))))
cat(sprintf("R-squared: %s\n", num(bl_round(s$r.squared, 3))))
cat(sprintf("p-value: %.6e\n", s$coefficients[2, 4]))
cat("\n")

# Step 7: Multiple testing correction
cat("=== Step 7: Multiple Testing Correction ===\n\n")

raw_pvals <- c(0.001, 0.005, 0.01, 0.03, 0.04, 0.049, 0.06, 0.1, 0.5, 0.9)
bh <- p.adjust(raw_pvals, method = "BH")
bonf <- p.adjust(raw_pvals, method = "bonferroni")
cat("Raw       | BH        | Bonferroni\n")
cat("----------|-----------|----------\n")
for (i in seq_along(raw_pvals)) {
  cat(sprintf("%s    | %s   | %s\n", raw_pvals[i], num(bl_round(bh[i], 4)),
              num(bl_round(bonf[i], 4))))
}
cat("\n")

# Step 8: Categorical tests
cat("=== Step 8: Categorical Tests ===\n\n")

# Goodness of fit: are mutations spread evenly over 4 gene regions?
result <- chisq.test(c(30, 15, 25, 10), p = c(20, 20, 20, 20) / 80)
cat(sprintf("Chi-square statistic: %s\n", num(bl_round(result$statistic[[1]], 2))))
cat(sprintf("Chi-square p-value: %.6e\n", result$p.value))
# 2x2 table: mutated 8 responded / 2 did not; wild-type 1 / 9
result <- fisher.test(matrix(c(8, 1, 2, 9), nrow = 2))
cat(sprintf("Fisher's exact p-value: %.6e\n", result$p.value))
cat("\n")

# Step 9: Full experiment analysis
cat("=== Step 9: Complete Experiment Analysis ===\n\n")

control_cols <- c("control_1", "control_2", "control_3")
treated_cols <- c("treated_1", "treated_2", "treated_3")

ctrl_means <- rowMeans(data[, control_cols])
trt_means <- rowMeans(data[, treated_cols])
pvals <- sapply(seq_len(nrow(data)), function(i) {
  t.test(as.numeric(data[i, control_cols]), as.numeric(data[i, treated_cols]))$p.value
})
adj_pvals <- p.adjust(pvals, method = "BH")
log2fcs <- bl_round(log2(trt_means / ctrl_means), 2)

cat("Per-gene test results:\n")
cat("gene       | ctrl_mean | trt_mean | log2fc | raw_p    | adj_p\n")
cat("-----------|-----------|----------|--------|----------|------\n")
for (i in seq_len(nrow(data))) {
  cat(sprintf("%s  | %s  | %s  | %s  | %s  | %s\n", data$gene[i],
              num(bl_round(ctrl_means[i], 1)), num(bl_round(trt_means[i], 1)),
              num(log2fcs[i]), num(bl_round(pvals[i], 4)), num(bl_round(adj_pvals[i], 4))))
}

sig <- adj_pvals < 0.05
cat(sprintf("\nSignificant genes (FDR < 0.05): %d\n", sum(sig)))
cat(sprintf("  Upregulated: %d\n", sum(sig & log2fcs > 0)))
cat(sprintf("  Downregulated: %d\n", sum(sig & log2fcs <= 0)))

r <- cor(data$control_1, data$control_2)
cat(sprintf("\nReplicate correlation (control_1 vs control_2): r = %s\n", num(bl_round(r, 3))))

model <- lm(trt_means ~ ctrl_means)
cat("\nLinear model (control -> treated):\n")
cat(sprintf("  Slope: %s\n", num(bl_round(coef(model)[[2]], 3))))
cat(sprintf("  R-squared: %s\n", num(bl_round(summary(model)$r.squared, 3))))

cat("\n=== Analysis complete ===\n")
