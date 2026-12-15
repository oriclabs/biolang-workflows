# How many peaks do the replicates share? Peaks found in every replicate are the
# ones to trust; the others may be noise of one sample.
# ChIP-seq of H3K27ac in mouse cortex: the three normal (WT) replicates.
library(biolang)

# Read the peaks of each replicate.
# Only where each peak is matters here: chromosome, start and end.
reps <- c("WT_H3K27ac_ChIPseq_REP1", "WT_H3K27ac_ChIPseq_REP2", "WT_H3K27ac_ChIPseq_REP3")
wt <- lapply(setNames(reps, reps), function(r) {
  p <- read.delim(gzfile(sprintf("data/%s_peaks.narrowPeak.gz", r)), header = FALSE)
  data.frame(chrom = p[[1]], start = p[[2]], end = p[[3]])
})
cat(sprintf("%s %d peaks\n", reps, sapply(wt, nrow)), sep = "")

# Merge the peaks into regions and see which replicates have each.
# Peaks that overlap by a base or more join into one region, as ChIPpeakAnno's findOverlapsOfPeaks merges them.
m <- bl$interval_membership(wt)
cat(sprintf("regions %d\n", nrow(m)))
inside <- as.matrix(m[reps])
group <- apply(inside, 1, function(row) paste(sub("WT_H3K27ac_ChIPseq_", "", reps[row]), collapse = "&"))
counts <- as.data.frame(table(group = factor(group, levels = unique(group))), responseName = "count")
counts <- counts[order(-counts$count), ]
cat(sprintf("%s %d\n", counts$group, counts$count), sep = "")
cat(sprintf("in all three: %d of %d regions\n", sum(m$n_sets == 3), nrow(m)))

# Draw the overlaps as a Venn diagram.
# In the colours of the course, one circle for each replicate; the circles are not drawn to scale.
invisible(bl$save_svg(bl$venn(m, list(
  sets = reps, title = "", width = 700L, height = 700L,
  fill = c("#CC79A7", "#56B4E9", "#F0E442"), border = c("#D55E00", "#0072B2", "#E69F00"),
  name_colors = c("#D55E00", "#0072B2", "#E69F00"), opacity = 0.5, line_width = 1.5, name_size = 18L, count_size = 16L)),
  "venn.svg"))

# Draw them as an UpSet plot.
# One column for each combination of replicates, the largest first, as UpSetR orders them by frequency.
invisible(bl$save_svg(bl$upset_plot(m, list(sets = reps, order_by = "freq", text_scale = 1.5, width = 700L, height = 500L)),
  "upset.svg"))

# Save the results.
# The regions with a peak in at least two replicates are the course's merged peaks.
shared <- m[m$n_sets > 1, ]
shared <- data.frame(region = sprintf("%s:%d-%d", shared$chrom, shared$start, shared$end),
                     chrom = shared$chrom, start = shared$start, end = shared$end, replicates = shared$n_sets)
write.csv(counts, "counts.csv", row.names = FALSE, quote = FALSE)
write.csv(shared, "shared.csv", row.names = FALSE, quote = FALSE)
cat(sprintf("saved counts.csv shared.csv (%d regions) venn.svg upset.svg\n", nrow(shared)))
