#!/usr/bin/env Rscript
# Day 19: Biological Data Visualization — R equivalent
# Requires: ggplot2, survival, survminer, pROC, pheatmap, ape, ggseqlogo
# Every figure is written as SVG to figures/, one per BioLang plot function.
# SVGs come from R's own svg() device (ggsave's default SVG writer needs svglite).

suppressPackageStartupMessages({
  library(ggplot2)
  library(survival)
  library(survminer)
  library(pROC)
  library(pheatmap)
  library(ape)
  library(ggseqlogo)
})

dir.create("figures", showWarnings = FALSE)

save_figure <- function(plot, name, width = 8, height = 5) {
  path <- sprintf("figures/%s.svg", name)
  svg(path, width = width, height = height)
  if (is.function(plot)) plot() else print(plot)
  invisible(dev.off())
  cat(sprintf("Saved %s\n", path))
}

# Round half away from zero, as BioLang does (R's round() rounds half to even)
bl_round <- function(x, places) sign(x) * floor(abs(x) * 10^places + 0.5) / 10^places

# A float the way BioLang prints it: 1.0 rather than 1, else the shortest digits
num <- function(v) {
  if (v == round(v)) return(sprintf("%.1f", v))
  for (d in 15:17) if (as.numeric(sprintf("%.*g", d, v)) == v) break
  sprintf("%.*g", d, v)
}

cat(strrep("=", 60), "\n", sep = "")
cat("Day 19: Biological Data Visualization\n")
cat(strrep("=", 60), "\n", sep = "")

# ── GWAS ──────────────────────────────────────────────────────────────

cat("\n── GWAS Visualization ──\n\n")

gwas <- read.csv("data/gwas.csv")
cat(sprintf("Loaded GWAS data: %d variants\n", nrow(gwas)))
# 3.0e-398 is below the smallest double and reads as 0; -log10(0) is infinite
cat(sprintf("P-values that underflowed to 0: %d (capped at 1e-300)\n", sum(gwas$pvalue == 0)))
gwas$pvalue[gwas$pvalue == 0] <- 1e-300
cat(sprintf("Genome-wide significant (p < 5e-8): %d\n", sum(gwas$pvalue < 5e-8)))

chrom_order <- c(paste0("chr", 1:22), "chrX")
gwas$chrom <- factor(gwas$chrom, levels = chrom_order)
gwas <- gwas[order(gwas$chrom, gwas$pos), ]
max_pos <- tapply(gwas$pos, gwas$chrom, max)
max_pos[is.na(max_pos)] <- -1e6
offset <- cumsum(c(0, head(max_pos + 1e6, -1)))
names(offset) <- chrom_order
gwas$genome_pos <- gwas$pos + offset[as.character(gwas$chrom)]
p <- ggplot(gwas, aes(x = genome_pos, y = -log10(pvalue), color = chrom)) +
  geom_point(size = 1) +
  geom_hline(yintercept = -log10(5e-8), color = "red", linetype = "dashed") +
  scale_color_manual(values = rep(c("#1f77b4", "#aec7e8"), 12), guide = "none") +
  labs(x = "Chromosome", y = "-log10(p-value)", title = "Genome-Wide Association Study") +
  theme_minimal()
save_figure(p, "manhattan", width = 14)

# Genomic inflation: median of the 1-df chi-square statistics over its
# expected value under the null (0.4549...)
lambda_gc <- median(qnorm(gwas$pvalue / 2)^2) / qchisq(0.5, 1)
cat(sprintf("Genomic inflation factor (lambda GC): %s\n", num(bl_round(lambda_gc, 2))))
n <- nrow(gwas)
qq <- data.frame(expected = -log10(seq_len(n) / (n + 1)), observed = -log10(sort(gwas$pvalue)))
p <- ggplot(qq, aes(x = expected, y = observed)) +
  geom_point(size = 1) +
  geom_abline(slope = 1, intercept = 0, color = "red", linetype = "dashed") +
  labs(x = "Expected -log10(p)", y = "Observed -log10(p)",
       title = "QQ Plot - Observed vs Expected") +
  theme_minimal()
save_figure(p, "qq_plot", width = 6, height = 6)

# ── Expression ────────────────────────────────────────────────────────

cat("\n── Expression Visualization ──\n\n")

violin_df <- data.frame(
  group = factor(rep(c("control", "low_dose", "high_dose"), each = 8),
                 levels = c("control", "low_dose", "high_dose")),
  value = c(5.2, 4.8, 5.1, 4.9, 5.3, 5.0, 4.7, 5.4,
            6.5, 7.1, 6.8, 6.3, 7.0, 6.6, 6.9, 7.2,
            9.2, 8.8, 9.5, 9.0, 8.6, 9.3, 8.9, 9.1)
)
p <- ggplot(violin_df, aes(x = group, y = value, fill = group)) +
  geom_violin() +
  labs(title = "Expression by Treatment Group") +
  theme_minimal() +
  theme(legend.position = "none")
save_figure(p, "violin")

values <- c(2.1, 3.5, 4.2, 5.8, 6.1, 7.3, 3.8, 5.5, 4.9, 6.7, 3.2, 5.1, 4.5, 6.0, 7.8)
p <- ggplot(data.frame(x = values), aes(x = x)) +
  geom_density(fill = "steelblue", alpha = 0.5) +
  labs(title = "Expression Density", x = "Expression", y = "Density") +
  theme_minimal()
save_figure(p, "density")

expr <- read.csv("data/expression_matrix.csv", row.names = 1)
cat(sprintf("Expression matrix: %d genes x %d tissues\n", nrow(expr), ncol(expr)))
# Genes are the observations and tissues the features, as in BioLang's
# pca_plot (centred, not scaled)
pca <- prcomp(expr, center = TRUE, scale. = FALSE)
pct <- pca$sdev^2 / sum(pca$sdev^2) * 100
cat(sprintf("PC1 explains %s%% of the variance, PC2 %s%%\n",
            num(bl_round(pct[1], 1)), num(bl_round(pct[2], 1))))
scores <- data.frame(pca$x[, 1:2], gene = rownames(expr))
p <- ggplot(scores, aes(x = PC1, y = PC2, label = gene)) +
  geom_point() +
  geom_text(size = 2.5, vjust = -0.8) +
  labs(x = sprintf("PC1 (%.1f%%)", pct[1]), y = sprintf("PC2 (%.1f%%)", pct[2]),
       title = "PCA — Genes by Tissue Profile") +
  theme_minimal()
save_figure(p, "pca", height = 6)

heatmap <- pheatmap(as.matrix(expr), main = "Hierarchical Clustering", silent = TRUE)
save_figure(function() grid::grid.draw(heatmap$gtable), "clustered_heatmap", height = 10)

# ── Clinical ──────────────────────────────────────────────────────────

cat("\n── Clinical Visualization ──\n\n")

km_data <- data.frame(time = c(12, 24, 36, 8, 48, 15, 30, 20, 42, 6),
                      event = c(1, 1, 0, 1, 0, 1, 0, 1, 0, 1))
fit <- survfit(Surv(time, event) ~ 1, data = km_data)
save_figure(ggsurvplot(fit, data = km_data, title = "Overall Survival", legend = "none"),
            "kaplan_meier")

pred <- data.frame(score = c(0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1),
                   label = c(1, 1, 0, 1, 0, 0, 0, 1, 0))
roc_obj <- roc(pred$label, pred$score, levels = c(0, 1), direction = "<", quiet = TRUE)
cat(sprintf("ROC AUC: %s\n", num(as.numeric(auc(roc_obj)))))
save_figure(function() plot(roc_obj, main = "Classifier Performance", print.auc = TRUE),
            "roc_curve", width = 6, height = 6)

studies <- data.frame(
  study = factor(c("Smith 2020", "Jones 2021", "Chen 2022", "Patel 2023"),
                 levels = rev(c("Smith 2020", "Jones 2021", "Chen 2022", "Patel 2023"))),
  effect = c(1.5, 1.8, 1.2, 1.6),
  lower = c(1.1, 1.3, 0.8, 1.2),
  upper = c(2.0, 2.5, 1.8, 2.1)
)
p <- ggplot(studies, aes(x = effect, y = study)) +
  geom_pointrange(aes(xmin = lower, xmax = upper), shape = 15) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  scale_x_log10() +
  labs(x = "Effect size (log scale)", y = NULL, title = "Meta-Analysis: Gene X Association") +
  theme_minimal()
save_figure(p, "forest_plot", height = 4)

# ── Genomic structure ─────────────────────────────────────────────────

cat("\n── Genomic Structure Visualization ──\n\n")

bands <- data.frame(start = c(0, 25000000, 43000000), end = c(25000000, 43000000, 83257441),
                    band = c("p13.3", "p11.2", "q25.3"), stain = c("gneg", "gpos50", "gneg"))
p <- ggplot(bands) +
  geom_rect(aes(xmin = start, xmax = end, ymin = 0, ymax = 1, fill = stain), color = "black") +
  geom_text(aes(x = (start + end) / 2, y = 1.3, label = band), size = 3) +
  scale_fill_manual(values = c(gneg = "white", gpos50 = "grey50"), guide = "none") +
  labs(title = "Chromosome 17", x = NULL, y = NULL) +
  theme_void()
save_figure(p, "ideogram", width = 10, height = 2)

chromosomes <- data.frame(chrom = c("chr1", "chr2", "chr3"),
                          length = c(248956422, 242193529, 198295559))
chromosomes$offset <- cumsum(c(0, head(chromosomes$length, -1)))
signal <- data.frame(chrom = c("chr1", "chr2", "chr3"), start = c(1000000, 500000, 2000000),
                     end = c(2000000, 1500000, 3000000), value = c(3.5, 2.8, 4.1))
signal$pos <- signal$start + chromosomes$offset[match(signal$chrom, chromosomes$chrom)]
p <- ggplot() +
  geom_rect(data = chromosomes, aes(xmin = offset, xmax = offset + length * 0.99,
                                    ymin = 4, ymax = 4.3, fill = chrom)) +
  geom_rect(data = signal, aes(xmin = pos, xmax = pos + 5e6, ymin = 2.5, ymax = 2.5 + value / 4.1)) +
  coord_polar() +
  ylim(0, 4.3) +
  labs(title = "Genome-Wide View") +
  theme_void()
save_figure(p, "circos", width = 6, height = 6)

mutations <- data.frame(position = c(248, 273, 175, 245, 282), count = c(45, 38, 30, 25, 18),
                        label = c("R248W", "R273H", "R175H", "G245S", "R282W"))
p <- ggplot(mutations, aes(x = position, y = count)) +
  geom_segment(aes(xend = position, yend = 0), color = "grey50") +
  geom_point(size = 3, color = "steelblue") +
  geom_text(aes(label = label), vjust = -1, size = 3) +
  labs(x = "Protein position", y = "Mutation count", title = "TP53 Hotspot Mutations") +
  theme_minimal()
save_figure(p, "lollipop", width = 10, height = 4)

# ── Sequences ─────────────────────────────────────────────────────────

cat("\n── Sequence Visualization ──\n\n")

sequences <- rep(c("TATAAAGC", "TATAATGC"), 4)
# ggseqlogo still calls ggplot2 functions that ggplot2 has deprecated; the
# warnings are about the package, not this plot
suppressWarnings(save_figure(ggseqlogo(sequences, method = "bits") + ggtitle("TATA Box Motif"),
                             "sequence_logo", height = 3))

tree <- read.tree(text = "((Human:0.1,Chimp:0.12):0.08,(Mouse:0.25,Rat:0.23):0.15,Zebrafish:0.45);")
save_figure(function() { plot(tree); title("Species Phylogeny") }, "phylo_tree", width = 7, height = 4)

# ── Specialized genomic plots ─────────────────────────────────────────

cat("\n── Specialized Genomic Plots ──\n\n")

sets <- list(
  "Experiment A" = c("BRCA1", "TP53", "EGFR", "MYC", "KRAS"),
  "Experiment B" = c("TP53", "EGFR", "PTEN", "RB1", "MYC"),
  "Experiment C" = c("BRCA1", "MYC", "APC", "PTEN", "TP53")
)
a <- sets[[1]]; b <- sets[[2]]; c3 <- sets[[3]]
circle <- function(cx, cy, name) {
  t <- seq(0, 2 * pi, length.out = 100)
  data.frame(x = cx + cos(t), y = cy + sin(t), set = name)
}
circles <- rbind(circle(-0.6, 0.35, names(sets)[1]), circle(0.6, 0.35, names(sets)[2]),
                 circle(0, -0.6, names(sets)[3]))
region_counts <- data.frame(
  x = c(-1, 1, 0, 0, -0.6, 0.6, 0), y = c(0.6, 0.6, -1.1, 0.75, -0.35, -0.35, 0),
  n = c(length(setdiff(a, union(b, c3))), length(setdiff(b, union(a, c3))),
        length(setdiff(c3, union(a, b))), length(setdiff(intersect(a, b), c3)),
        length(setdiff(intersect(a, c3), b)), length(setdiff(intersect(b, c3), a)),
        length(Reduce(intersect, sets)))
)
p <- ggplot() +
  geom_polygon(data = circles, aes(x, y, fill = set), alpha = 0.3) +
  geom_text(data = region_counts, aes(x, y, label = n)) +
  coord_equal() +
  labs(title = "Gene Overlap Across Experiments", fill = NULL) +
  theme_void()
save_figure(p, "venn", width = 6, height = 6)

# Upset: one bar per exact combination of sets a gene belongs to
genes <- sort(unique(unlist(sets)))
combo <- vapply(genes, function(g) paste(names(sets)[vapply(sets, function(s) g %in% s, TRUE)],
                                          collapse = " & "), "")
combo_counts <- sort(table(combo), decreasing = TRUE)
upset_df <- data.frame(combination = factor(names(combo_counts), levels = names(combo_counts)),
                       size = as.integer(combo_counts))
p <- ggplot(upset_df, aes(x = combination, y = size)) +
  geom_col(fill = "black") +
  labs(x = NULL, y = "Intersection size", title = "Set Intersections") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_figure(p, "upset")

alterations <- data.frame(
  sample = c("sample1", "sample2", "sample4", "sample2", "sample3", "sample1", "sample4"),
  gene = c("TP53", "TP53", "TP53", "KRAS", "KRAS", "EGFR", "EGFR"),
  type = c("Missense", "Nonsense", "Missense", "Missense", "Missense", "Amplification", "Deletion")
)
p <- ggplot(alterations, aes(x = sample, y = factor(gene, levels = rev(unique(gene))), fill = type)) +
  geom_tile(color = "white") +
  labs(x = NULL, y = NULL, title = "Mutation Landscape") +
  theme_minimal()
save_figure(p, "oncoprint", width = 6, height = 3)

# ── RNA-seq ───────────────────────────────────────────────────────────

cat("\n── RNA-seq Specific Plots ──\n\n")

junctions <- data.frame(start = c(43100000, 43105000, 43100000),
                        end = c(43105000, 43110000, 43110000), count = c(25, 18, 5))
p <- ggplot(junctions) +
  geom_curve(aes(x = start, xend = end, y = 0, yend = 0, linewidth = count), curvature = -0.4) +
  geom_text(aes(x = (start + end) / 2, y = 0.3, label = count)) +
  ylim(-0.5, 1) +
  labs(x = "chr17", y = NULL, title = "Splice Junctions — BRCA1") +
  theme_minimal()
save_figure(p, "sashimi", width = 10, height = 4)

contacts <- matrix(c(100, 50, 20, 5, 50, 100, 40, 10, 20, 40, 100, 30, 5, 10, 30, 100), 4)
p <- ggplot(data.frame(row = rep(1:4, 4), col = rep(1:4, each = 4), value = as.vector(contacts)),
            aes(x = col, y = row, fill = value)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "red") +
  scale_y_reverse() +
  labs(title = "Chromatin Contacts") +
  theme_minimal()
save_figure(p, "hic_map", width = 5, height = 4)

# ── Additional genomic plots ──────────────────────────────────────────

cat("\n── Additional Genomic Plots ──\n\n")

cnv <- data.frame(chrom = c("chr1", "chr1", "chr2", "chr3"),
                  start = c(1000000, 5000000, 2000000, 1000000),
                  end = c(5000000, 10000000, 8000000, 6000000),
                  log2ratio = c(0.5, -0.8, 1.2, -0.3))
p <- ggplot(cnv) +
  geom_segment(aes(x = start, xend = end, y = log2ratio, yend = log2ratio,
                   color = log2ratio > 0), linewidth = 2) +
  geom_hline(yintercept = 0, color = "grey50") +
  facet_wrap(~chrom, scales = "free_x") +
  scale_color_manual(values = c("blue", "red"), guide = "none") +
  labs(x = NULL, y = "log2 ratio", title = "Copy Number Alterations") +
  theme_minimal()
save_figure(p, "cnv_plot", width = 10, height = 3)

positions <- data.frame(chrom = c("chr1", "chr1", "chr1", "chr1", "chr2", "chr2"),
                        pos = c(100000, 100050, 100120, 500000, 200000, 800000))
# Distance from each mutation to the one before it on the same chromosome
positions$distance <- ave(positions$pos, positions$chrom, FUN = function(x) c(NA, diff(x)))
shown <- positions[!is.na(positions$distance), ]
shown$index <- seq_len(nrow(shown))
p <- ggplot(shown, aes(x = index, y = log10(distance), color = chrom)) +
  geom_point(size = 3) +
  labs(x = "Mutation (genome order)", y = "log10(distance to previous)",
       title = "Mutation Clustering") +
  theme_minimal()
save_figure(p, "rainfall", height = 4)

cat("\n", strrep("=", 60), "\n", sep = "")
cat("Day 19 complete!\n")
cat("Saved SVG figures for 21 bio visualization functions to figures/.\n")
cat(strrep("=", 60), "\n", sep = "")
