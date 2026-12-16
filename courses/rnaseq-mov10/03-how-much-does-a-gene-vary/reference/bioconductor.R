# The same question with DESeq2. Adapted from the course: lessons 01c, 02 and 04b of
# "Introduction to DGE" by the Harvard Chan Bioinformatics Core (CC BY 4.0).
# Changed: the study's own counts from GEO instead of the course's Salmon files,
# whose link no longer works; the printed summary and the saved tables.
suppressPackageStartupMessages({ library(DESeq2); library(ggplot2) })

data <- read.delim("data/GSE50499_GEO_Ceman_counts.txt.gz", row.names = 1, check.names = FALSE)
sampletype <- factor(c(rep("knockdown", 2), rep("overexpression", 3), rep("control", 3)),
                     levels = c("control", "knockdown", "overexpression"))
meta <- data.frame(sampletype, row.names = colnames(data))
cat(sprintf("genes %d samples %d\n", nrow(data), nrow(meta)))

## Look at how the counts are spread.
# As the course draws them: one sample's counts, and the mean against the
# variance of the three controls (columns 6 to 8), with y = x in red.
svg("counts.svg", width = 6, height = 4)
print(ggplot(data) + geom_histogram(aes(x = OE.1), stat = "bin", bins = 200) +
  xlab("Raw expression counts") + ylab("Number of genes"))
invisible(dev.off())
mean_counts <- apply(data[, 6:8], 1, mean)
variance_counts <- apply(data[, 6:8], 1, var)
df <- data.frame(mean_counts, variance_counts)
read <- df$mean_counts > 0
cat(sprintf("variance over mean, median of %d genes: %.2f\n", sum(read), median(df$variance_counts[read] / df$mean_counts[read])))
png("mean_variance.png", width = 1200, height = 800, res = 200)
print(ggplot(df) + geom_point(aes(x = mean_counts, y = variance_counts)) +
  scale_y_log10(limits = c(1, 1e9)) + scale_x_log10(limits = c(1, 1e9)) +
  geom_abline(intercept = 0, slope = 1, color = "red"))
invisible(dev.off())

## Correct for how deeply each sample was sequenced.
dds <- DESeqDataSetFromMatrix(data, colData = meta, design = ~ sampletype)
dds <- estimateSizeFactors(dds)
cat("size factors", sprintf("%.4f", sizeFactors(dds)))
cat("\n")
normalized_counts <- counts(dds, normalized = TRUE)
cat("reads in millions", sprintf("%.2f", colSums(counts(dds)) / 1e6))
cat("\n")
cat("normalized in millions", sprintf("%.2f", colSums(normalized_counts) / 1e6))
cat("\n")

## Estimate how much each gene varies.
dds <- DESeq(dds, quiet = TRUE)
genes <- mcols(dds)
tested <- !is.na(genes$dispGeneEst)
cat(sprintf("genes with reads: %d\n", sum(tested)))
cat(sprintf("kept their own value: %d genes\n", sum(genes$dispOutlier[tested])))
cat(sprintf("typical dispersion: %.4f\n", median(genes$dispersion[tested])))

## Plot the dispersions.
png("dispersions.png", width = 1200, height = 900, res = 150); plotDispEsts(dds); invisible(dev.off())

## Save the results.
write.csv(data.frame(gene = rownames(df), df), "spread.csv", row.names = FALSE)
write.csv(data.frame(gene = rownames(normalized_counts), normalized_counts, check.names = FALSE), "normalized.csv", row.names = FALSE)
write.csv(data.frame(gene = rownames(dds), base_mean = genes$baseMean, gene_dispersion = genes$dispGeneEst,
                     trend_dispersion = genes$dispFit, dispersion = genes$dispersion), "dispersions.csv", row.names = FALSE)
cat("saved spread.csv normalized.csv dispersions.csv and the plots\n")
