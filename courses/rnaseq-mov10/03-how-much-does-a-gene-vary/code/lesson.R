# How deeply was each sample sequenced, and how much does each gene vary
# between samples of one group? The model of the first lesson needs both.
# Counts of study GSE50499: three control samples, two with MOV10 knocked down
# and three that make too much of it.
library(biolang)

counts <- read.delim("data/GSE50499_GEO_Ceman_counts.txt.gz", check.names = FALSE)
samples <- data.frame(
  sample = c("KD.2", "KD.3", "OE.1", "OE.2", "OE.3", "IR.1", "IR.2", "IR.3"),
  group = rep(c("knockdown", "overexpression", "control"), c(2, 3, 3))
)
ids <- samples$sample
cat(sprintf("genes %d samples %d\n", nrow(counts), nrow(samples)))

# Look at how the counts are spread.
# Most genes have few reads and a few very many. Between samples of one group,
# a count would vary as much as its mean if it were Poisson: the red line.
invisible(bl$save_svg(bl$histogram(counts[["OE.1"]], list(bins = 200L, theme = "ggplot", title = "",
  xlabel = "Raw expression counts", ylabel = "Number of genes", width = 600, height = 400)), "counts.svg"))
controls <- as.matrix(counts[c("IR.1", "IR.2", "IR.3")])
spread <- data.frame(ID = counts$ID, mean_counts = rowMeans(controls), variance_counts = apply(controls, 1, var))
read <- spread[spread$mean_counts > 0, ]
cat(sprintf("variance over mean, median of %d genes: %.2f\n", nrow(read), median(read$variance_counts / read$mean_counts)))
invisible(bl$save_png(bl$layered_plot(spread, list(
  x = "mean_counts", y = "variance_counts", x_scale = "log10", y_scale = "log10",
  x_limits = c(1, 1e9), y_limits = c(1, 1e9), expand = 0.05, x_breaks = c(100, 1e5, 1e8),
  y_breaks = c(100, 1e5, 1e8), theme = "grey", width = 600, height = 400, names = FALSE,
  layers = list(list(geom = "point"), list(geom = "abline", intercept = 0, slope = 1, color = "red", linewidth = 1.5)))),
  "mean_variance.png"))

# Correct for how deeply each sample was sequenced.
factors <- unlist(bl$size_factors(counts))
cat("size factors", sprintf("%.4f", factors))
cat("\n")
normalized <- counts
normalized[ids] <- sweep(as.matrix(counts[ids]), 2, factors, "/")
cat("reads in millions", sprintf("%.2f", colSums(counts[ids]) / 1000000))
cat("\n")
cat("normalized in millions", sprintf("%.2f", colSums(normalized[ids]) / 1000000))
cat("\n")

# Estimate how much each gene varies.
design <- bl$model_matrix(samples, "~ group", list(rows = "sample", reference = list(group = "control")))
fit <- bl$nb_fit(counts, design)
genes <- fit$genes
tested <- genes[!is.na(genes$gene_dispersion), ]
cat(sprintf("genes with reads: %d\n", nrow(tested)))
cat(sprintf("kept their own value: %d genes\n", sum(tested$dispersion_outlier)))
cat(sprintf("typical dispersion: %.4f\n", median(tested$dispersion)))

# Plot the dispersions.
# As DESeq2's plotDispEsts draws them: each gene's own estimate in black, the
# curve in red, the final values in blue, those that kept their own circled.
invisible(bl$save_png(bl$dispersion_plot(fit), "dispersions.png"))

# Save the results.
names(spread)[1] <- "gene"
write.csv(spread, "spread.csv", row.names = FALSE)
names(normalized)[1] <- "gene"
write.csv(normalized, "normalized.csv", row.names = FALSE)
write.csv(genes[c("gene", "base_mean", "gene_dispersion", "trend_dispersion", "dispersion")], "dispersions.csv", row.names = FALSE)
cat("saved spread.csv normalized.csv dispersions.csv and the plots\n")
