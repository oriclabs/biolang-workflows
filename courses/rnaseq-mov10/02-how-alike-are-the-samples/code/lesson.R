# Are the samples what they say they are? Samples of one group should be alike,
# and the groups should be the largest difference between them.
# Counts of study GSE50499: three control samples, two with MOV10 knocked down
# and three that make too much of it.
library(biolang)

counts <- read.delim("data/GSE50499_GEO_Ceman_counts.txt.gz", check.names = FALSE)
samples <- data.frame(
  sample = c("KD.2", "KD.3", "OE.1", "OE.2", "OE.3", "IR.1", "IR.2", "IR.3"),
  group = rep(c("knockdown", "overexpression", "control"), c(2, 3, 3))
)
cat(sprintf("genes %d samples %d\n", nrow(counts), nrow(samples)))

# Put the counts on a scale where a gene's spread does not grow with its level.
level <- bl$vst(counts)

# The principal components of the 500 genes that vary the most.
spread <- apply(level, 1, var)
top <- level[order(-spread)[1:500], ]
p <- bl$pca(t(top), 2L)
share <- p$explained_variance_ratio
cat(sprintf("PC1 %.1f%% PC2 %.1f%%\n", share[[1]] * 100, share[[2]] * 100))
scores <- do.call(rbind, lapply(p$scores, unlist))
# The sign of a component means nothing: turn each so that OE.1 is positive.
scores <- sweep(scores, 2, ifelse(scores[3, ] < 0, -1, 1), "*")
places <- data.frame(samples, PC1 = scores[, 1], PC2 = scores[, 2])
cat(sprintf("%s %s %.2f %.2f\n", places$sample, places$group, places$PC1, places$PC2), sep = "")
invisible(bl$save_svg(bl$pca_plot(places, list(precomputed = TRUE, color = "group", title = "Samples",
  pc1_variance_percent = share[[1]] * 100, pc2_variance_percent = share[[2]] * 100)), "pca.svg"))

# How alike is every pair of samples, over all genes?
alike <- bl$cor_matrix(level)
same <- outer(samples$group, samples$group, "==") & !diag(nrow(samples))
cat(sprintf("least alike in a group: %.4f\n", min(alike[same])))
invisible(bl$save_svg(bl$clustered_heatmap(alike, list(order = "hierarchical", title = "Correlation of the samples")), "heatmap.svg"))

# Save the results.
write.csv(places, "pca.csv", row.names = FALSE)
write.csv(data.frame(sample = rownames(alike), alike, check.names = FALSE), "correlation.csv", row.names = FALSE)
write.csv(data.frame(gene = rownames(level), level, check.names = FALSE), "vst.csv", row.names = FALSE)
cat("saved pca.csv correlation.csv vst.csv pca.svg heatmap.svg\n")
