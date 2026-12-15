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
estimates <- c(gene_dispersion = "gene's own", trend_dispersion = "curve", dispersion = "final")
points <- do.call(rbind, lapply(names(estimates), function(column) {
  data.frame(gene = tested$gene, mean = tested$base_mean, dispersion = tested[[column]],
             estimate = estimates[[column]], order = seq_len(nrow(tested)))
}))
points <- points[order(points$order), c("gene", "mean", "dispersion", "estimate")]
invisible(bl$save_png(bl$layered_plot(points, list(x = "mean", y = "dispersion", color_by = "estimate",
  x_scale = "log10", y_scale = "log10", layers = list(list(geom = "point", alpha = 0.3)),
  title = "Dispersion of each gene")), "dispersions.png"))

# Save the results.
names(normalized)[1] <- "gene"
write.csv(normalized, "normalized.csv", row.names = FALSE)
write.csv(genes[c("gene", "base_mean", "gene_dispersion", "trend_dispersion", "dispersion")], "dispersions.csv", row.names = FALSE)
cat("saved normalized.csv dispersions.csv and the plot\n")
