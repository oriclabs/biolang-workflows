# Which genes change when cells make more, or less, of the protein MOV10?
# Counts of study GSE50499: three control samples, two with MOV10 knocked down
# and three that make too much of it.
library(biolang)

counts <- read.delim("data/GSE50499_GEO_Ceman_counts.txt.gz", check.names = FALSE)
samples <- data.frame(
  sample = c("KD.2", "KD.3", "OE.1", "OE.2", "OE.3", "IR.1", "IR.2", "IR.3"),
  group = rep(c("knockdown", "overexpression", "control"), c(2, 3, 3))
)
cat(sprintf("genes %d samples %d\n", nrow(counts), nrow(samples)))

# Compare every group with the control.
design <- bl$model_matrix(samples, "~ group", list(rows = "sample", reference = list(group = "control")))
fit <- bl$nb_fit(counts, design)
cat("size factors", sprintf("%.4f", fit$size_factors), fill = FALSE)
cat("\n")

# How many genes change in each group?
results <- list()
for (group in c("overexpression", "knockdown")) {
  results[[group]] <- bl$nb_test(fit, paste0("group", group), list(alpha = 0.05))$results
  found <- subset(results[[group]], padj < 0.05)
  up <- sum(found$log2fc > 0)
  cat(sprintf("%s: %d genes change, %d up and %d down\n", group, nrow(found), up, nrow(found) - up))
}

# Genes that differ between any of the three groups.
same <- bl$model_matrix(samples, "~ 1", list(rows = "sample"))
any_group <- bl$nb_test(fit, list(reduced = same), list(alpha = 0.05))
cat(sprintf("any difference: %d genes\n", any_group$summary$significant))

# The surest changes of the overexpression.
cat("gene log2fc stat\n")
surest <- subset(results$overexpression, !is.na(padj))
surest <- head(surest[order(-abs(surest$stat)), ], 5)
cat(sprintf("%s %.3f %.1f\n", surest$gene, surest$log2fc, surest$stat), sep = "")

# Save every gene.
results$any <- any_group$results
for (name in names(results)) write.csv(results[[name]], paste0(name, ".csv"), row.names = FALSE)
cat("saved overexpression.csv knockdown.csv any.csv\n")
