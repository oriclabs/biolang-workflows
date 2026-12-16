# The same question with DESeq2. Adapted from the course: the steps of "Introduction to DGE" by the
# Harvard Chan Bioinformatics Core (CC BY 4.0), lessons 01b, 02, 04b, 05b, 05c
# and 08a put together. Changed: the study's own counts from GEO instead of the
# course's Salmon files, whose link no longer works, and the printed summary.
suppressPackageStartupMessages(library(DESeq2))

## Create a sampletable/metadata
data <- read.delim("data/GSE50499_GEO_Ceman_counts.txt.gz", row.names = 1, check.names = FALSE)
sampletype <- factor(c(rep("MOV10_knockdown", 2), rep("MOV10_overexpression", 3), rep("control", 3)),
                     levels = c("control", "MOV10_knockdown", "MOV10_overexpression"))
meta <- data.frame(sampletype, row.names = colnames(data))
cat(sprintf("genes %d samples %d\n", nrow(data), nrow(meta)))

## Compare every group with the control.
dds <- DESeqDataSetFromMatrix(data, colData = meta, design = ~ sampletype)
dds <- DESeq(dds, quiet = TRUE)
cat("size factors", sprintf("%.4f", sizeFactors(dds)))
cat("\n")

## How many genes change in each group?
padj.cutoff <- 0.05
res <- list()
for (group in c("overexpression", "knockdown")) {
  contrast <- c("sampletype", paste0("MOV10_", group), "control")
  res[[group]] <- results(dds, contrast = contrast, alpha = 0.05)
  sig <- subset(as.data.frame(res[[group]]), padj < padj.cutoff)
  up <- sum(sig$log2FoldChange > 0)
  cat(sprintf("%s: %d genes change, %d up and %d down\n", group, nrow(sig), up, nrow(sig) - up))
}

## Genes that differ between any of the three groups.
dds_lrt <- DESeq(dds, test = "LRT", reduced = ~ 1, quiet = TRUE)
res_LRT <- results(dds_lrt, alpha = 0.05)
cat(sprintf("any difference: %d genes\n", sum(res_LRT$padj < padj.cutoff, na.rm = TRUE)))

## The surest changes of the overexpression.
cat("gene log2fc stat\n")
top <- subset(as.data.frame(res$overexpression), !is.na(padj))
top <- head(top[order(-abs(top$stat)), ], 5)
cat(sprintf("%s %.3f %.1f\n", rownames(top), top$log2FoldChange, top$stat), sep = "")

## Save every gene.
res$any <- res_LRT
for (name in names(res)) write.csv(as.data.frame(res[[name]]), paste0(name, ".csv"))
cat("saved overexpression.csv knockdown.csv any.csv\n")
write.csv(data.frame(gene = rownames(dds), dispersion = dispersions(dds)), "dispersions.csv", row.names = FALSE)
