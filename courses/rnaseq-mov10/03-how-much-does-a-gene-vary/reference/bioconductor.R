# The same question with DESeq2. Adapted from the course: lessons 02 and 04b of
# "Introduction to DGE" by the Harvard Chan Bioinformatics Core (CC BY 4.0).
# Changed: the study's own counts from GEO instead of the course's Salmon files,
# whose link no longer works; the printed summary and the saved tables.
suppressPackageStartupMessages(library(DESeq2))

data <- read.delim("data/GSE50499_GEO_Ceman_counts.txt.gz", row.names = 1, check.names = FALSE)
sampletype <- factor(c(rep("knockdown", 2), rep("overexpression", 3), rep("control", 3)),
                     levels = c("control", "knockdown", "overexpression"))
meta <- data.frame(sampletype, row.names = colnames(data))
cat(sprintf("genes %d samples %d\n", nrow(data), nrow(meta)))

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
write.csv(data.frame(gene = rownames(normalized_counts), normalized_counts, check.names = FALSE), "normalized.csv", row.names = FALSE)
write.csv(data.frame(gene = rownames(dds), base_mean = genes$baseMean, gene_dispersion = genes$dispGeneEst,
                     trend_dispersion = genes$dispFit, dispersion = genes$dispersion), "dispersions.csv", row.names = FALSE)
cat("saved normalized.csv dispersions.csv and the plot\n")
