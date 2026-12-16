# How large is each change, and how sure is it? A gene with few reads can
# show a large change by chance; shrinking says how large it surely is.
# Counts of study GSE50499: three control samples, two with MOV10 knocked down
# and three that make too much of it.
library(biolang)

counts <- read.delim("data/GSE50499_GEO_Ceman_counts.txt.gz", check.names = FALSE)
samples <- data.frame(
  sample = c("KD.2", "KD.3", "OE.1", "OE.2", "OE.3", "IR.1", "IR.2", "IR.3"),
  group = rep(c("knockdown", "overexpression", "control"), c(2, 3, 3))
)
cat(sprintf("genes %d samples %d\n", nrow(counts), nrow(samples)))

# Test the overexpression against the control.
design <- bl$model_matrix(samples, "~ group", list(rows = "sample", reference = list(group = "control")))
fit <- bl$nb_fit(counts, design)
test <- bl$nb_test(fit, "groupoverexpression", list(alpha = 0.05))
s <- test$summary
cat(sprintf("no reads: %d genes\n", s$no_counts))
cat(sprintf("an outlying count: %d genes\n", s$outliers))
cat(sprintf("too few reads to count: %d genes\n", s$low_mean))
cat(sprintf("change: %d genes, %d up and %d down\n", s$significant, s$up, s$down))

# Shrink the changes where the evidence is weak.
shrunk <- bl$nb_shrink(fit, "groupoverexpression")
# Both tables have a row for each gene, in the same order.
genes <- test$results
genes$shrunk <- shrunk$results$log2fc
genes$shrunk_sd <- shrunk$results$posterior_sd
tested <- genes[!is.na(genes$padj), ]
cat(sprintf("more than doubled or halved: %d genes, %d after shrinking\n",
            sum(abs(tested$log2fc) > 1), sum(abs(tested$shrunk) > 1)))

# Draw the changes against the mean level.
# As DESeq2's plotMA draws them: genes with padj below 0.05 in blue,
# and changes beyond 2 as triangles at the edge.
ma <- function(column, title) {
  bl$ma_plot(genes, list(a = "base_mean", m = column, alpha = 0.05, y_limits = c(-2, 2), x_scale = "log10",
    xlabel = "mean of normalized counts", ylabel = "log2 fold change", title = title))
}
invisible(bl$save_png(ma("log2fc", "Overexpression against control"), "ma.png"))
invisible(bl$save_png(ma("shrunk", "The same changes, shrunk"), "ma_shrunk.png"))

# Save the results.
write.csv(genes[c("gene", "base_mean", "log2fc", "se", "pvalue", "padj", "shrunk", "shrunk_sd")], "overexpression.csv", row.names = FALSE)
cat("saved overexpression.csv and the plots\n")
