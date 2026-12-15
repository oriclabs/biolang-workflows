# Are the samples alike? Read counts of mouse cerebellum, before and 4 and 8
# days after influenza infection, looked at before any test.
# Study GSE96870: 22 samples, female and male mice at day 0, 4 and 8.
library(biolang)

counts_all <- read.csv("data/GSE96870_counts_cerebellum.csv.gz", check.names = FALSE)
samples <- read.csv("data/GSE96870_coldata_cerebellum.csv")
genes_info <- read.delim("data/GSE96870_rowranges.tsv.gz", quote = "")
cat(sprintf("genes %d samples %d\n", nrow(counts_all), nrow(samples)))

# Put the samples in order and name them.
# The course orders them by group, female before male, day 0 to day 8, and
# names each by sex, day and mouse.
groups <- c("Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8")
samples$Label <- paste(samples$sex, samples$time, samples$mouse, sep = "_")
samples$Group <- paste(samples$sex, samples$time, sep = "_")
info <- samples[order(match(samples$Group, groups)), ]
names <- info$sample
labels <- info$Label
cat(sprintf("every sample has counts: %s\n", tolower(all(names %in% colnames(counts_all)))))

# Leave out genes with too few reads.
# A gene needs more than 5 reads over all 22 samples.
total <- rowSums(counts_all[names])
counts <- counts_all[total > 5, c("gene", names)]
cat(sprintf("genes with more than 5 reads: %d\n", nrow(counts)))
cat(sprintf("more than 10: %d, more than 20: %d\n", sum(total > 10), sum(total > 20)))
kinds <- as.data.frame(table(gbkey = merge(counts["gene"], genes_info[c("gene", "gbkey")])$gbkey),
                       responseName = "genes", stringsAsFactors = FALSE)
cat(sprintf("  %s: %d\n", kinds$gbkey, kinds$genes), sep = "")

# Compare the library sizes.
# The reads counted in each sample, in millions, coloured by group.
lib <- colSums(counts[names])
by_sample <- data.frame(info, libSize = lib / 1e6)
invisible(bl$save_svg(bl$layered_plot(by_sample, list(
  x = "Label", y = "libSize", fill_by = "Group", x_levels = labels, color_levels = groups,
  legend_title = "Group", layers = list(list(geom = "col")), theme = "bw", xlabel = "Sample",
  ylabel = "Total count in millions", x_tick_angle = 45, x_tick_hjust = 1, x_tick_vjust = 1,
  width = 700L, height = 700L)), "lib_size.svg"))
cat(sprintf("library sizes from %.1f to %.1f million\n", min(lib) / 1e6, max(lib) / 1e6))

# Work out the size factors.
# DESeq2's median of ratios: each sample against the geometric mean of every gene.
factors <- unlist(bl$size_factors(counts))
cat("size factors", sprintf("%.4f", factors), "\n")
sized <- data.frame(info, libSize = lib, sizeFactor = factors)
invisible(bl$save_svg(bl$layered_plot(sized, list(
  x = "libSize", y = "sizeFactor", color_by = "Group", color_levels = groups,
  layers = list(list(geom = "point", size = 5)), theme = "bw", minor_grid = TRUE,
  xlabel = "Library size", ylabel = "Size factor", width = 700L, height = 700L)), "size_factors.svg"))

# See how the spread grows with the mean.
# meanSdPlot of vsn: each gene's standard deviation over the samples against
# its mean, counted in hexagons, with the running median in red.
mean_sd <- function(values, file) {
  genes <- data.frame(mean = rowMeans(values), sd = apply(values, 1, sd))
  # The running median: genes ranked by mean, the median sd in windows of
  # a tenth of them, every fortieth.
  ranked_sd <- genes$sd[order(genes$mean)]
  n <- nrow(genes)
  mids <- (1:39) * 0.025
  line <- list(mean = unname(quantile(genes$mean, mids)),
               sd = sapply(mids, function(m) median(ranked_sd[abs((1:n) / n - m) <= 0.05])))
  invisible(bl$save_svg(bl$layered_plot(genes, list(
    x = "mean", y = "sd", fill_scale = "log",
    layers = list(list(geom = "hex", bins = 50L), list(geom = "line", data = line, color = "red")),
    width = 700L, height = 700L)), file))
}
mean_sd(as.matrix(counts[names]), "mean_sd_raw.svg")
# The variance stabilising transformation evens the spread out, as DESeq2's
# vst() with its 1000 spread genes.
level <- bl$vst(counts, list(nsub = 1000L))
mean_sd(level, "mean_sd_vst.svg")

# Measure how far apart the samples are.
# Euclidean distances between the samples' transformed levels, clustered.
apart <- bl$dist_matrix(t(level), "euclidean")
blues <- list("#F7FBFF", "#DEEBF7", "#C6DBEF", "#9ECAE1", "#6BAED6", "#4292C6", "#2171B5", "#08519C", "#08306B")
invisible(bl$save_svg(bl$clustered_heatmap(apart, list(
  order = "hierarchical", distance = "given", linkage = "complete", style = "complexheatmap",
  row_labels = labels, col_labels = labels, colors = blues, legend_title = "Euclidean\ndistance",
  column_annotations = list(sex = info$sex, time = info$time),
  annotation_order = list("sex", "time"), annotation_side = "bottom",
  annotation_colors = list(sex = list(Female = "red", Male = "blue"),
                           time = list(Day0 = "yellow", Day4 = "forestgreen", Day8 = "#A020F0")),
  width = 700L, height = 700L)), "distances.svg"))
d <- as.matrix(apart)
diag(d) <- Inf
nearest <- apply(d, 1, which.min)
cat(sprintf("samples whose nearest is of their own group: %d of %d\n",
            sum(info$Group == info$Group[nearest]), length(names)))

# Find the main directions of variation.
# PCA of the 500 genes whose levels vary most, centred, as DESeq2's plotPCA.
top_pca <- function(values) {
  spread <- apply(values, 1, var)
  bl$pca(t(values[order(-spread)[1:500], ]), 2L)
}
# A component's sign means nothing: turn each so Female_Day0_9 lies below
# and left, as in the course.
places_of <- function(p) {
  scores <- do.call(rbind, lapply(p$scores, unlist))
  first <- match("Female_Day0_9", labels)
  scores <- sweep(scores, 2, ifelse(scores[first, ] > 0, -1, 1), "*")
  data.frame(info, libSize = lib / 1e6, PC1 = scores[, 1], PC2 = scores[, 2])
}
p <- top_pca(level)
share <- unlist(p$explained_variance_ratio)
cat(sprintf("PC1 %.1f%% PC2 %.1f%% of the variance\n", share[1] * 100, share[2] * 100))
places <- places_of(p)
axes <- list(xlabel = sprintf("PC1: %d%% variance", round(share[1] * 100)),
             ylabel = sprintf("PC2: %d%% variance", round(share[2] * 100)),
             theme = "minimal", minor_grid = TRUE, coord_fixed = TRUE,
             layers = list(list(geom = "point", size = 5)), width = 700L, height = 700L)
invisible(bl$save_svg(bl$layered_plot(places, c(list(x = "PC1", y = "PC2", color_by = "sex", shape_by = "time",
  palette = list(Male = "blue", Female = "red")), axes)), "pca.svg"))
# The exercise: the groups renamed sampleA to sampleF and the days shuffled,
# as if each "sample" were one donor measured at several times.
shuffle <- c(9, 4, 7, 1, 2, 22, 12, 3, 18, 10, 6, 21, 17, 20, 19, 13, 14, 5, 11, 16, 8, 15)
letters6 <- c("sampleA", "sampleB", "sampleC", "sampleD", "sampleE", "sampleF")
exercise <- places
exercise$sample <- letters6[match(places$Group, groups)]
exercise$time <- places$time[shuffle]
invisible(bl$save_svg(bl$layered_plot(exercise, c(list(x = "PC1", y = "PC2", color_by = "sample", shape_by = "time"),
  axes)), "pca_exercise.svg"))

# Colour the samples by library size.
# On the transformed levels the library size does not line up with the
# components; on the raw counts it is the first one.
by_size <- list(x = "PC1", y = "PC2", color_by = "libSize", palette = "viridis", legend_title = "Total count in millions")
invisible(bl$save_svg(bl$layered_plot(places, c(by_size, axes)), "pca_lib.svg"))
raw <- top_pca(as.matrix(counts[names]))
raw_share <- unlist(raw$explained_variance_ratio)
cat(sprintf("raw counts: PC1 %.1f%% PC2 %.1f%%\n", raw_share[1] * 100, raw_share[2] * 100))
raw_axes <- modifyList(axes, list(xlabel = sprintf("PC1: %d%% variance", round(raw_share[1] * 100)),
                                  ylabel = sprintf("PC2: %d%% variance", round(raw_share[2] * 100))))
invisible(bl$save_svg(bl$layered_plot(places_of(raw), c(by_size, raw_axes)), "pca_lib_counts.svg"))

# Save the results.
write.csv(data.frame(sample = places$sample, label = places$Label, group = places$Group,
                     lib_size_millions = places$libSize, size_factor = factors, PC1 = places$PC1, PC2 = places$PC2),
          "samples.csv", row.names = FALSE)
write.csv(kinds, "gene_types.csv", row.names = FALSE)
cat("saved samples.csv, gene_types.csv and the plots\n")
