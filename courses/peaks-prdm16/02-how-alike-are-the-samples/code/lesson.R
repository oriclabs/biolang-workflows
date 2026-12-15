# How alike are the samples? Reads across the whole genome first, then the
# strength of each sample's peaks.
# ChIP-seq of H3K27ac in mouse cortex: three normal (WT) samples and three without PRDM16 (cKO).
library(biolang)

# Read the reads in bins of the genome.
# deepTools multiBamSummary counted each sample's reads in 10 kb bins; its names keep their quotes.
raw <- read.delim(gzfile("data/multiBAMsummary_noinput.tab.gz"), check.names = FALSE)
names <- c("cKO_1", "cKO_2", "cKO_3", "WT_1", "WT_2", "WT_3")
counts <- data.frame(bin = paste0(raw[[1]], ":", raw[["'start'"]]), raw[paste0("'", names, "'")], check.names = FALSE)
colnames(counts) <- c("bin", names)
genotype <- sub("_.*", "", names)
cat(sprintf("bins %d samples %d\n", nrow(counts), length(names)))

# Where does each sample sit on the principal components?
# The counts on a scale where a bin's spread does not grow with its level, as DESeq2's vst() makes it.
level <- bl$vst(counts, list(nsub = 1000L))
p <- bl$pca(t(level), 2L)
share <- p$explained_variance_ratio
cat(sprintf("PC1 %.1f%% PC2 %.1f%%\n", share[[1]] * 100, share[[2]] * 100))
scores <- do.call(rbind, lapply(p$scores, unlist))
# The sign of a component means nothing: turn PC1 so that WT_3 is positive, and PC2 so that WT_1 is.
turn <- c(if (scores[6, 1] < 0) -1 else 1, if (scores[4, 2] < 0) -1 else 1)
places <- data.frame(sample = names, genotype = genotype, PC1 = scores[, 1] * turn[1], PC2 = scores[, 2] * turn[2])
cat(sprintf("%s %.2f %.2f\n", places$sample, places$PC1, places$PC2), sep = "")
invisible(bl$save_svg(bl$layered_plot(places, list(
  x = "PC1", y = "PC2", color_by = "genotype", theme = "bw", width = 700L, height = 500L,
  xlabel = sprintf("PC1 (%d%% of variance)", round(share[[1]] * 100)),
  ylabel = sprintf("PC2 (%d%% of variance)", round(share[[2]] * 100)),
  x_expand = c(0.3, 0.3), axis_size = 22.9, tick_size = 19.1,
  layers = list(list(geom = "point"), list(geom = "text", label = "sample", repel = TRUE)))), "pca.svg"))

# How alike is every pair of samples?
# The correlation of the transformed counts over all bins, clustered, with each genotype above its column.
alike <- bl$cor_matrix(level)
same <- outer(genotype, genotype, "==") & !diag(length(names))
cat(sprintf("least alike in a group: %.4f\n", min(alike[same])))
yl_or_rd <- c("#FFFFB2", "#FED976", "#FEB24C", "#FD8D3C", "#F03B20", "#BD0026")
invisible(bl$save_svg(bl$clustered_heatmap(alike, list(
  order = "hierarchical", title = "", theme = "ggplot", colors = yl_or_rd, border = "#999999",
  column_annotations = list(genotype = genotype), palette = "ggplot", legend_title = "",
  annotation_colors = list(genotype = list(cKO = "#00DAE0", WT = "#FF9289")),
  row_labels_side = "right", column_label_angle = 90L, width = 700L, height = 600L)), "heatmap.svg"))

# How strong are each sample's peaks?
# Each sample's peaks, strongest first: the signal column of the narrowPeak file against its rank.
samples <- c(paste0("cKO_H3K27ac_ChIPseq_REP", 1:3), paste0("WT_H3K27ac_ChIPseq_REP", 1:3))
ranked <- lapply(samples, function(s) {
  enrichment <- read.delim(gzfile(sprintf("data/%s_peaks.narrowPeak.gz", s)), header = FALSE)$V7
  data.frame(reps = s, peak_enrichment = enrichment, peak_rank = rank(-enrichment))
})
every <- do.call(rbind, ranked)
rank_plot <- function(t, title) bl$layered_plot(t, list(
  x = "peak_rank", y = "peak_enrichment", color_by = "reps", theme = "bw", width = 700L, height = 500L,
  title = title, title_align = "center", xlabel = "Peak rank", ylabel = "Peak enrichment", legend_title = "",
  vertical_grid = FALSE, horizontal_grid = FALSE,
  layers = list(list(geom = "line"), list(geom = "hline", yintercept = 4, linetype = "dashed", color = "red"))))
invisible(bl$save_svg(rank_plot(every[startsWith(every$reps, "WT"), ], "WT samples"), "wt_rank.svg"))
invisible(bl$save_svg(rank_plot(every[startsWith(every$reps, "cKO"), ], "cKO samples"), "cko_rank.svg"))
strength <- data.frame(
  sample = samples, genotype = sub("_.*", "", samples),
  peaks = sapply(ranked, nrow),
  median_enrichment = sapply(ranked, function(t) median(t$peak_enrichment)),
  above_4 = sapply(ranked, function(t) sum(t$peak_enrichment >= 4)))
cat(sprintf("%s peaks %d median %.2f at least 4: %d\n", strength$sample, strength$peaks,
            strength$median_enrichment, strength$above_4), sep = "")

# How are the enrichments spread in each genotype?
# The course's dashed black line is the median of the last file it read, WT replicate 3.
middle <- median(ranked[[6]]$peak_enrichment)
cat(sprintf("median line at %.4f\n", middle))
both <- transform(every, genotype = sub("_.*", "", reps))
invisible(bl$save_svg(bl$layered_plot(both, list(
  x = "peak_enrichment", fill_by = "genotype", theme = "bw", width = 700L, height = 500L,
  title = "Histogram of peak enrichment values", title_align = "center", xlabel = "Peak enrichment",
  legend_title = "", vertical_grid = FALSE, horizontal_grid = FALSE,
  layers = list(list(geom = "histogram"), list(geom = "vline", xintercept = middle, linetype = "dashed"),
                list(geom = "vline", xintercept = 4, linetype = "dashed", color = "red")))), "histogram.svg"))

# Save the results.
write.csv(places, "pca.csv", row.names = FALSE)
write.csv(data.frame(sample = rownames(alike), alike, check.names = FALSE), "correlation.csv", row.names = FALSE)
write.csv(strength, "enrichment.csv", row.names = FALSE)
write.csv(data.frame(bin = rownames(level), level, check.names = FALSE), "vst.csv", row.names = FALSE)
cat("saved pca.csv correlation.csv enrichment.csv vst.csv pca.svg heatmap.svg wt_rank.svg cko_rank.svg histogram.svg\n")
