# The course's own code (lesson 02b), each plot saved, and the tables the other programs write.
suppressPackageStartupMessages({
  library(dplyr); library(stringr); library(ggplot2)  # the parts of tidyverse the course uses
  library(pheatmap); library(RColorBrewer); library(DESeq2); library(ggrepel)
})
save <- function(file, plot, w = 7, h = 5) { svg(file, w, h); print(plot); invisible(dev.off()) }

# Read the reads in bins of the genome.
counts <- read.delim(gzfile("data/multiBAMsummary_noinput.tab.gz"), sep="\t")
plot_counts <- data.frame(counts[, 4:ncol(counts)])
colnames(plot_counts) <- colnames(plot_counts) %>% str_replace( "X.", "") %>% str_remove( "\\.$")
rownames(plot_counts) <- paste0(counts[[1]], ":", counts[[2]])
meta <- data.frame(row.names = colnames(plot_counts),
                   genotype=colnames(plot_counts) %>% str_remove("\\_[0-9]"))
cat(sprintf("bins %d samples %d\n", nrow(plot_counts), ncol(plot_counts)))

# Where does each sample sit on the principal components?
dds <- DESeqDataSetFromMatrix(plot_counts, meta, design = ~genotype)
vst <- vst(dds)
vst_counts <- assay(vst)
pc <- prcomp(t(vst_counts))
share <- summary(pc)$importance[2, ]
cat(sprintf("PC1 %.1f%% PC2 %.1f%%\n", share[1] * 100, share[2] * 100))
plot_pca <- data.frame(pc$x, meta)
# The sign of a component means nothing: turn PC1 so that WT_3 is positive, and PC2 so that WT_1 is.
if (plot_pca["WT_3", "PC1"] < 0) plot_pca$PC1 <- -plot_pca$PC1
if (plot_pca["WT_1", "PC2"] < 0) plot_pca$PC2 <- -plot_pca$PC2
cat(sprintf("%s %.2f %.2f\n", rownames(plot_pca), plot_pca$PC1, plot_pca$PC2), sep = "")
save("pca.svg", ggplot(plot_pca, aes(PC1, PC2, color = genotype, label = rownames(plot_pca)), size = 3 ) +
  theme_bw() + geom_point() + geom_text_repel() +
  xlab('PC1 (33% of variance)') + ylab('PC2 (22% of variance)') +
  scale_x_continuous(expand = c(0.3,  0.3)) +
  theme(plot.title = element_text(size = rel(1.5)),
        axis.title = element_text(size = rel(1.5)),
        axis.text = element_text(size = rel(1.25))))

# How alike is every pair of samples?
alike <- cor(vst_counts)
same <- outer(meta$genotype, meta$genotype, "==") & !diag(nrow(meta))
cat(sprintf("least alike in a group: %.4f\n", min(alike[same])))
annotation <- meta
heat.colors <- brewer.pal(6, "YlOrRd")
svg("heatmap.svg", 7, 6)
pheatmap(cor(vst_counts), color=heat.colors, annotation=annotation)
invisible(dev.off())

# How strong are each sample's peaks?
sample_files <- list.files(path = "./data", pattern = "narrowPeak", full.names = T)
# The course's str_remove("./data/macs2/narrowPeak//"), for the files of this lesson's folder.
vars <- basename(sample_files) %>% str_remove("_peaks.narrowPeak.gz")
for(r in 1:length(sample_files)){
  peaks <- read.delim(gzfile(sample_files[r]), header = FALSE)
  df <- data.frame(peak_enrichment = peaks$V7, peak_rank = rank(dplyr::desc(peaks$V7))) %>%
    dplyr::arrange(peak_rank)
  assign(vars[r], df)
}
wt <- bind_rows("WT_H3K27ac_ChIPseq_REP1" = WT_H3K27ac_ChIPseq_REP1,
                "WT_H3K27ac_ChIPseq_REP2" = WT_H3K27ac_ChIPseq_REP2,
                "WT_H3K27ac_ChIPseq_REP3" = WT_H3K27ac_ChIPseq_REP3, .id = "reps")
rank_plot <- function(t, title) ggplot(t, aes(peak_rank, peak_enrichment, color = reps)) +
  geom_line() + ggtitle(title) + theme_bw() +
  geom_hline(yintercept=4, linetype='dashed', color="red") +
  theme(plot.title = element_text(hjust = 0.5), legend.title = element_blank(),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
  xlab("Peak rank") + ylab("Peak enrichment")
save("wt_rank.svg", rank_plot(wt, "WT samples"))
cko <- bind_rows("cKO_H3K27ac_ChIPseq_REP1" = cKO_H3K27ac_ChIPseq_REP1,
                 "cKO_H3K27ac_ChIPseq_REP2" = cKO_H3K27ac_ChIPseq_REP2,
                 "cKO_H3K27ac_ChIPseq_REP3" = cKO_H3K27ac_ChIPseq_REP3, .id = "reps")
save("cko_rank.svg", rank_plot(cko, "cKO samples"))
allreps <- rbind(wt, cko)
strength <- allreps %>% group_by(sample = reps) %>%
  summarise(peaks = n(), median_enrichment = median(peak_enrichment), above_4 = sum(peak_enrichment >= 4)) %>%
  mutate(genotype = str_split_fixed(sample, "_", 2)[, 1], .after = sample) %>%
  arrange(match(sample, c(paste0("cKO_H3K27ac_ChIPseq_REP", 1:3), paste0("WT_H3K27ac_ChIPseq_REP", 1:3))))
cat(sprintf("%s peaks %d median %.2f at least 4: %d\n", strength$sample, strength$peaks, strength$median_enrichment, strength$above_4), sep = "")

# How are the enrichments spread in each genotype?
allreps$genotype <- str_split_fixed(allreps$reps, "_", 4)[,1]
cat(sprintf("median line at %.4f\n", median(df$peak_enrichment)))
save("histogram.svg", ggplot(allreps, aes(peak_enrichment, fill = genotype)) +
  geom_histogram(aes(peak_enrichment)) + ggtitle("Histogram of peak enrichment values") + theme_bw() +
  geom_vline(xintercept=median(df$peak_enrichment), linetype='dashed') +
  geom_vline(xintercept=4, linetype='dashed', color="red") +
  theme(plot.title = element_text(hjust = 0.5), legend.title = element_blank(),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
  xlab("Peak enrichment"))

# Save the results.
write.csv(data.frame(sample = rownames(plot_pca), genotype = plot_pca$genotype, PC1 = plot_pca$PC1, PC2 = plot_pca$PC2),
          "pca.csv", row.names = FALSE)
write.csv(data.frame(sample = rownames(alike), alike, check.names = FALSE), "correlation.csv", row.names = FALSE)
write.csv(strength, "enrichment.csv", row.names = FALSE)
write.csv(data.frame(bin = rownames(vst_counts), vst_counts, check.names = FALSE), "vst.csv", row.names = FALSE)
cat("saved pca.csv correlation.csv enrichment.csv vst.csv\n")
