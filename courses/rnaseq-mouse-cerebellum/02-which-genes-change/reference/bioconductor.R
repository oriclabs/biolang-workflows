# The course's own code (episode "Differential expression analysis" of
# "RNA-seq analysis with Bioconductor"), each plot saved at 7 by 7 inches, with
# the numbers and tables the other programs print and write. Run from the
# lesson's folder, with data/ beside it.
# Changed: the course reads a saved SummarizedExperiment; here it is built
# from the same files, as the course's episode 3 builds it. The heatmap's
# annotation colours are fixed instead of random.
suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(DESeq2)
  library(ComplexHeatmap)
  library(apeglm)
})
# The plots of many points as PNG, the heatmap as SVG.
save <- function(file, draw_it) {
  if (endsWith(file, ".png")) png(file, width = 7, height = 7, units = "in", res = 100) else svg(file, width = 7, height = 7)
  draw_it()
  invisible(dev.off())
}

counts <- read.csv("data/GSE96870_counts_cerebellum.csv.gz", row.names = 1)
coldata <- read.csv("data/GSE96870_coldata_cerebellum.csv", row.names = 1)
rowranges <- read.delim("data/GSE96870_rowranges.tsv.gz", sep = "\t", colClasses = c(ENTREZID = "character"),
                        header = TRUE, quote = "", row.names = 5)

# Put the samples in order and leave out genes with too few reads.
coldata <- coldata[match(colnames(counts), rownames(coldata)), ]
se <- SummarizedExperiment(assays = list(counts = as.matrix(counts)),
                           rowRanges = as(rowranges, "GRanges"), colData = coldata)
se$Label <- paste(se$sex, se$time, se$mouse, sep = "_")
colnames(se) <- se$Label
se$Group <- factor(paste(se$sex, se$time, sep = "_"),
                   levels = c("Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8"))
se <- se[, order(se$Group)]
se <- se[rowSums(assay(se, "counts")) > 5, ]
cat(sprintf("genes %d samples %d\n", nrow(se), ncol(se)))

# Fit the model.
dds <- DESeq2::DESeqDataSet(se, design = ~ sex + time)
dds <- estimateSizeFactors(dds)
dds <- estimateDispersions(dds)
save("dispersions.png", function() plotDispEsts(dds))
dds <- nbinomWaldTest(dds)
cat(sprintf("coefficients [%s]\n", paste(resultsNames(dds), collapse = ", ")))

# Test day 8 against day 0.
show <- function(name, res) {
  found <- !is.na(res$padj) & res$padj < 0.1
  cat(sprintf("%s: up %d down %d outliers %d low mean %d\n", name,
              sum(found & res$log2FoldChange > 0), sum(found & res$log2FoldChange < 0),
              sum(res$baseMean > 0 & is.na(res$pvalue)), sum(!is.na(res$pvalue) & is.na(res$padj))))
}
resTime <- results(dds, contrast = c("time", "Day8", "Day0"))
summary(resTime)
show("day 8 against day 0", resTime)
top <- head(resTime[order(resTime$pvalue), ], 6)
for (g in rownames(top)) {
  cat(sprintf("  %s mean %s log2fc %s p %.3e\n", g, round(top[g, "baseMean"], 1),
              round(top[g, "log2FoldChange"], 3), top[g, "pvalue"]))
}

# Test male against female.
resSex <- results(dds, contrast = c("sex", "Male", "Female"))
show("male against female", resSex)

# Leave out no genes before the adjustment.
resTimeNotFiltered <- results(dds, contrast = c("time", "Day8", "Day0"), independentFiltering = FALSE)
show("day 8, nothing left out", resTimeNotFiltered)

# Draw the changes against the mean.
save("ma.png", function() plotMA(resTime))
resTimeLfc <- lfcShrink(dds, coef = "time_Day8_vs_Day0", res = resTime, quiet = TRUE)
save("ma_shrunk.png", function() plotMA(resTimeLfc))

# Draw the ten genes that change most surely.
vsd <- vst(dds, blind = TRUE)
genes <- resTime[order(resTime$pvalue), ] |>
         head(10) |>
         rownames()
heatmapData <- assay(vsd)[genes, ]
heatmapData <- t(scale(t(heatmapData)))
heatmapColAnnot <- data.frame(colData(vsd)[, c("time", "sex")])
heatmapColAnnot <- HeatmapAnnotation(df = heatmapColAnnot,
  col = list(time = c(Day0 = "#E69F00", Day4 = "#56B4E9", Day8 = "#009E73"),
             sex = c(Female = "#CC79A7", Male = "#0072B2")))
save("top_genes.svg", function() draw(ComplexHeatmap::Heatmap(heatmapData, name = "scaled vst",
                                         top_annotation = heatmapColAnnot,
                                         cluster_rows = TRUE, cluster_columns = FALSE)))

# Save the results.
# The course's Day8vsDay0.csv, with the other programs' column names.
place <- as.data.frame(rowRanges(se))
out <- data.frame(gene = rownames(resTime), base_mean = resTime$baseMean, log2fc = resTime$log2FoldChange,
                  se = resTime$lfcSE, stat = resTime$stat, pvalue = resTime$pvalue, padj = resTime$padj,
                  shrunk = resTimeLfc$log2FoldChange,
                  place[rownames(resTime), c("seqnames", "start", "end", "strand", "ENTREZID", "product", "gbkey")])
write.csv(out, "Day8vsDay0.csv", row.names = FALSE, na = "")
ten <- resTime[genes, ]
write.csv(data.frame(gene = genes, base_mean = ten$baseMean, log2fc = ten$log2FoldChange,
                     pvalue = ten$pvalue, padj = ten$padj), "top_genes.csv", row.names = FALSE, na = "")
cat("saved Day8vsDay0.csv, top_genes.csv and the plots\n")
