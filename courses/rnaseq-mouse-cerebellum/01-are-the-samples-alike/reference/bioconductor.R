# The course's own code (episodes "Importing and annotating quantified data
# into R" and "Exploratory analysis and quality control" of "RNA-seq analysis
# with Bioconductor"), each plot saved at 7 by 7 inches, with the numbers and
# tables the other programs print and write. Run from the lesson's folder,
# with data/ beside it.
# Changed: the course reads a saved SummarizedExperiment; here it is built
# from the same files. The PCA exercise shuffles the days with sample(); here
# one shuffle is fixed so every program draws the same plot.
suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(DESeq2)
  library(ggplot2)
  library(vsn)
  library(ComplexHeatmap)
  library(RColorBrewer)
  library(hexbin)
})
save <- function(plot, file) {
  svg(file, width = 7, height = 7)
  print(plot)
  invisible(dev.off())
}

counts <- read.csv("data/GSE96870_counts_cerebellum.csv.gz", row.names = 1)
coldata <- read.csv("data/GSE96870_coldata_cerebellum.csv", row.names = 1)
rowranges <- read.delim("data/GSE96870_rowranges.tsv.gz", sep = "\t", colClasses = c(ENTREZID = "character"),
                        header = TRUE, quote = "", row.names = 5)
cat(sprintf("genes %d samples %d\n", nrow(counts), nrow(coldata)))

# Put the samples in order and name them.
cat(sprintf("every sample has counts: %s\n", tolower(all(rownames(coldata) %in% colnames(counts)))))
coldata <- coldata[match(colnames(counts), rownames(coldata)), ]
se <- SummarizedExperiment(assays = list(counts = as.matrix(counts)),
                           rowRanges = as(rowranges, "GRanges"), colData = coldata)
se$Label <- paste(se$sex, se$time, se$mouse, sep = "_")
colnames(se) <- se$Label
se$Group <- paste(se$sex, se$time, sep = "_")
se$Group <- factor(se$Group, levels = c("Female_Day0", "Male_Day0", "Female_Day4",
                                        "Male_Day4", "Female_Day8", "Male_Day8"))
se <- se[, order(se$Group)]
se$Label <- factor(se$Label, levels = se$Label)

# Leave out genes with too few reads.
all_genes <- se
se <- se[rowSums(assay(se, "counts")) > 5, ]
cat(sprintf("genes with more than 5 reads: %d\n", nrow(se)))
cat(sprintf("more than 10: %d, more than 20: %d\n", sum(rowSums(assay(all_genes)) > 10),
            sum(rowSums(assay(all_genes)) > 20)))
kinds <- table(rowData(se)$gbkey)
for (k in names(kinds)) cat(sprintf("  %s: %d\n", k, kinds[[k]]))

# Compare the library sizes.
se$libSize <- colSums(assay(se))
save(colData(se) |>
  as.data.frame() |>
  ggplot(aes(x = Label, y = libSize / 1e6, fill = Group)) +
  geom_bar(stat = "identity") + theme_bw() +
  labs(x = "Sample", y = "Total count in millions") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)), "lib_size.svg")
cat(sprintf("library sizes from %.1f to %.1f million\n", min(se$libSize) / 1e6, max(se$libSize) / 1e6))

# Work out the size factors.
dds <- DESeq2::DESeqDataSet(se, design = ~ sex + time)
dds <- estimateSizeFactors(dds)
cat("size factors", sprintf("%.4f", sizeFactors(dds)), "\n")
save(ggplot(data.frame(libSize = colSums(assay(dds)),
                       sizeFactor = sizeFactors(dds),
                       Group = dds$Group),
            aes(x = libSize, y = sizeFactor, col = Group)) +
  geom_point(size = 5) + theme_bw() +
  labs(x = "Library size", y = "Size factor"), "size_factors.svg")

# See how the spread grows with the mean.
save(meanSdPlot(assay(dds), ranks = FALSE, plot = FALSE)$gg, "mean_sd_raw.svg")
vsd <- DESeq2::vst(dds, blind = TRUE)
save(meanSdPlot(assay(vsd), ranks = FALSE, plot = FALSE)$gg, "mean_sd_vst.svg")

# Measure how far apart the samples are.
dst <- dist(t(assay(vsd)))
colors <- colorRampPalette(brewer.pal(9, "Blues"))(255)
svg("distances.svg", width = 7, height = 7)
draw(ComplexHeatmap::Heatmap(
    as.matrix(dst),
    col = colors,
    name = "Euclidean\ndistance",
    cluster_rows = hclust(dst),
    cluster_columns = hclust(dst),
    bottom_annotation = columnAnnotation(
        sex = vsd$sex,
        time = vsd$time,
        col = list(sex = c(Female = "red", Male = "blue"),
                   time = c(Day0 = "yellow", Day4 = "forestgreen", Day8 = "purple")))
))
invisible(dev.off())
d <- as.matrix(dst); diag(d) <- Inf
nearest <- apply(d, 1, which.min)
cat(sprintf("samples whose nearest is of their own group: %d of %d\n",
            sum(vsd$Group == vsd$Group[nearest]), ncol(vsd)))

# Find the main directions of variation.
pcaData <- DESeq2::plotPCA(vsd, intgroup = c("sex", "time"), returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
cat(sprintf("PC1 %.1f%% PC2 %.1f%% of the variance\n", 100 * attr(pcaData, "percentVar")[1],
            100 * attr(pcaData, "percentVar")[2]))
save(ggplot(pcaData, aes(x = PC1, y = PC2)) +
    geom_point(aes(color = sex, shape = time), size = 5) +
    theme_minimal() +
    xlab(paste0("PC1: ", percentVar[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar[2], "% variance")) +
    coord_fixed() +
    scale_color_manual(values = c(Male = "blue", Female = "red")), "pca.svg")
vsd_ex <- vsd
vsd_ex$sample <- vsd_ex$Group
levels(vsd_ex$sample) <- c("sampleA", "sampleB", "sampleC",
                              "sampleD", "sampleE", "sampleF")
vsd_ex$time <- vsd_ex$time[c(9, 4, 7, 1, 2, 22, 12, 3, 18, 10, 6, 21, 17, 20, 19, 13, 14, 5, 11, 16, 8, 15)]
pcaDataEx <- DESeq2::plotPCA(vsd_ex, intgroup = c("sample", "time"),
                             returnData = TRUE)
percentVar <- round(100 * attr(pcaDataEx, "percentVar"))
save(ggplot(pcaDataEx, aes(x = PC1, y = PC2)) +
    geom_point(aes(color = sample, shape = time), size = 5) +
    theme_minimal() +
    xlab(paste0("PC1: ", percentVar[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar[2], "% variance")) +
    coord_fixed(), "pca_exercise.svg")

# Colour the samples by library size.
pcaDataVst <- DESeq2::plotPCA(vsd, intgroup = c("libSize"),
                              returnData = TRUE)
percentVar <- round(100 * attr(pcaDataVst, "percentVar"))
save(ggplot(pcaDataVst, aes(x = PC1, y = PC2)) +
    geom_point(aes(color = libSize / 1e6), size = 5) +
    theme_minimal() +
    xlab(paste0("PC1: ", percentVar[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar[2], "% variance")) +
    coord_fixed() +
    scale_color_continuous("Total count in millions", type = "viridis"), "pca_lib.svg")
pcaDataCts <- DESeq2::plotPCA(DESeqTransform(se), intgroup = c("libSize"),
                              returnData = TRUE)
cat(sprintf("raw counts: PC1 %.1f%% PC2 %.1f%%\n", 100 * attr(pcaDataCts, "percentVar")[1],
            100 * attr(pcaDataCts, "percentVar")[2]))
percentVar <- round(100 * attr(pcaDataCts, "percentVar"))
save(ggplot(pcaDataCts, aes(x = PC1, y = PC2)) +
    geom_point(aes(color = libSize / 1e6), size = 5) +
    theme_minimal() +
    xlab(paste0("PC1: ", percentVar[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar[2], "% variance")) +
    coord_fixed() +
    scale_color_continuous("Total count in millions", type = "viridis"), "pca_lib_counts.svg")

# Save the results.
# plotPCA's signs are its own; the other programs turn theirs to match these.
write.csv(data.frame(sample = colData(vsd)$geo_accession, label = as.character(vsd$Label),
                     group = as.character(vsd$Group), lib_size_millions = vsd$libSize / 1e6,
                     size_factor = sizeFactors(dds), PC1 = pcaData$PC1, PC2 = pcaData$PC2),
          "samples.csv", row.names = FALSE)
write.csv(data.frame(gbkey = names(kinds), genes = as.vector(kinds)), "gene_types.csv", row.names = FALSE)
cat("saved samples.csv, gene_types.csv and the plots\n")
