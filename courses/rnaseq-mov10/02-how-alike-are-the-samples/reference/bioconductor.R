# The same question with DESeq2. Adapted from the course: lesson 03 of
# "Introduction to DGE" by the Harvard Chan Bioinformatics Core (CC BY 4.0).
# Changed: the study's own counts from GEO instead of the course's Salmon files,
# whose link no longer works; the variance-stabilising transformation instead
# of rlog(), as the course's own note suggests, on all genes: vst() is the same
# with its curve fitted on 1000 of them, to be faster; the printed summary and
# the saved tables; the plots drawn with each component turned as the others are.
suppressPackageStartupMessages({ library(DESeq2); library(pheatmap) })

data <- read.delim("data/GSE50499_GEO_Ceman_counts.txt.gz", row.names = 1, check.names = FALSE)
sampletype <- factor(c(rep("knockdown", 2), rep("overexpression", 3), rep("control", 3)),
                     levels = c("control", "knockdown", "overexpression"))
meta <- data.frame(sampletype, row.names = colnames(data))
cat(sprintf("genes %d samples %d\n", nrow(data), nrow(meta)))

## Put the counts on a scale where a gene's spread does not grow with its level.
dds <- DESeqDataSetFromMatrix(data, colData = meta, design = ~ sampletype)
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)

## The principal components of the 500 genes that vary the most.
pca <- plotPCA(vsd, intgroup = "sampletype", ntop = 500, returnData = TRUE)
share <- attr(pca, "percentVar")
cat(sprintf("PC1 %.1f%% PC2 %.1f%%\n", 100 * share[1], 100 * share[2]))
# The sign of a component means nothing: turn each so that OE.1 is positive.
for (pc in c("PC1", "PC2")) if (pca["OE.1", pc] < 0) pca[[pc]] <- -pca[[pc]]
cat(sprintf("%s %s %.2f %.2f\n", rownames(pca), pca$sampletype, pca$PC1, pca$PC2), sep = "")
# plotPCA's own drawing, of the same turned places, so the plots of every tool can be laid side by side.
drawn <- plotPCA(vsd, intgroup = "sampletype")
drawn$data[c("PC1", "PC2")] <- pca[rownames(drawn$data), c("PC1", "PC2")]
svg("pca.svg", width = 6, height = 4); print(drawn); invisible(dev.off())

## The third and fourth components, over all genes.
# As the course's note does it: prcomp() on every gene, drawn with ggplot.
vsd_mat <- assay(vsd)
all_pca <- prcomp(t(vsd_mat))
more <- summary(all_pca)$importance["Proportion of Variance", ]
cat(sprintf("PC3 %.1f%% PC4 %.1f%%\n", 100 * more[3], 100 * more[4]))
df <- cbind(meta, all_pca$x[, c("PC3", "PC4")])
for (pc in c("PC3", "PC4")) if (df["OE.1", pc] < 0) df[[pc]] <- -df[[pc]]
svg("pca34.svg", width = 6, height = 4)
print(ggplot2::ggplot(df) + ggplot2::geom_point(ggplot2::aes(x = PC3, y = PC4, color = sampletype)))
invisible(dev.off())

## How alike is every pair of samples, over all genes?
vsd_cor <- cor(vsd_mat)
least <- min(sapply(levels(sampletype), function(g) { m <- vsd_cor[sampletype == g, sampletype == g]; min(m[upper.tri(m)]) }))
cat(sprintf("least alike in a group: %.4f\n", least))

svg("heatmap.svg"); pheatmap(vsd_cor, annotation = meta); invisible(dev.off())
# The course's note: six blues and no borders.
heat.colors <- RColorBrewer::brewer.pal(6, "Blues")
svg("heatmap_blues.svg"); pheatmap(vsd_cor, annotation = meta, color = heat.colors, border_color = NA, fontsize = 10, fontsize_row = 10); invisible(dev.off())

## Save the results.
write.csv(data.frame(sample = rownames(pca), group = pca$sampletype, PC1 = pca$PC1, PC2 = pca$PC2), "pca.csv", row.names = FALSE)
write.csv(data.frame(sample = rownames(df), group = df$sampletype, PC3 = df$PC3, PC4 = df$PC4), "pca34.csv", row.names = FALSE)
write.csv(data.frame(sample = rownames(vsd_cor), vsd_cor, check.names = FALSE), "correlation.csv", row.names = FALSE)
write.csv(data.frame(gene = rownames(vsd_mat), vsd_mat, check.names = FALSE), "vst.csv", row.names = FALSE)
cat("saved pca.csv pca34.csv correlation.csv vst.csv pca.svg pca34.svg heatmap.svg heatmap_blues.svg\n")
# For the proof: the curve vst() fitted, of how much a gene varies with its mean.
# blind = TRUE fits it as for a design of ~ 1.
blind <- estimateDispersions(estimateSizeFactors(DESeqDataSetFromMatrix(data, colData = meta, design = ~ 1)), quiet = TRUE)
curve <- attr(dispersionFunction(blind), "coefficients")
write.csv(data.frame(asymptotic = curve[["asymptDisp"]], extra = curve[["extraPois"]]), "trend.csv", row.names = FALSE)
