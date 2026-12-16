# The same question with DESeq2. Adapted from the course: lessons 05b and 05c of
# "Introduction to DGE" by the Harvard Chan Bioinformatics Core (CC BY 4.0).
# Changed: the study's own counts from GEO instead of the course's Salmon files,
# whose link no longer works; the printed summary and the saved table.
suppressPackageStartupMessages(library(DESeq2))

data <- read.delim("data/GSE50499_GEO_Ceman_counts.txt.gz", row.names = 1, check.names = FALSE)
sampletype <- factor(c(rep("knockdown", 2), rep("overexpression", 3), rep("control", 3)),
                     levels = c("control", "knockdown", "overexpression"))
meta <- data.frame(sampletype, row.names = colnames(data))
cat(sprintf("genes %d samples %d\n", nrow(data), nrow(meta)))

## Test the overexpression against the control.
dds <- DESeq(DESeqDataSetFromMatrix(data, colData = meta, design = ~ sampletype), quiet = TRUE)
res <- results(dds, contrast = c("sampletype", "overexpression", "control"), alpha = 0.05)
cat(sprintf("no reads: %d genes\n", sum(res$baseMean == 0)))
cat(sprintf("an outlying count: %d genes\n", sum(is.na(res$pvalue) & res$baseMean > 0)))
cat(sprintf("too few reads to count: %d genes\n", sum(!is.na(res$pvalue) & is.na(res$padj))))
changed <- which(res$padj < 0.05)
cat(sprintf("change: %d genes, %d up and %d down\n", length(changed),
            sum(res$log2FoldChange[changed] > 0), sum(res$log2FoldChange[changed] < 0)))

## Shrink the changes where the evidence is weak.
shrunk <- lfcShrink(dds, coef = "sampletype_overexpression_vs_control", type = "apeglm", quiet = TRUE)
tested <- !is.na(res$padj)
cat(sprintf("more than doubled or halved: %d genes, %d after shrinking\n",
            sum(abs(res$log2FoldChange[tested]) > 1), sum(abs(shrunk$log2FoldChange[tested]) > 1)))

## Draw the changes against the mean level.
png("ma.png", width = 1200, height = 900, res = 150); plotMA(res, ylim = c(-2, 2)); invisible(dev.off())
png("ma_shrunk.png", width = 1200, height = 900, res = 150); plotMA(shrunk, ylim = c(-2, 2)); invisible(dev.off())

## Save the results.
write.csv(data.frame(gene = rownames(res), base_mean = res$baseMean, log2fc = res$log2FoldChange, se = res$lfcSE,
                     pvalue = res$pvalue, padj = res$padj, shrunk = shrunk$log2FoldChange, shrunk_sd = shrunk$lfcSE),
          "overexpression.csv", row.names = FALSE)
# The dispersions, for the check that BioLang shrinks as apeglm does given the same ones.
write.csv(data.frame(gene = rownames(dds), dispersion = dispersions(dds)), "dispersions.csv", row.names = FALSE)
cat("saved overexpression.csv and the plots\n")
