# The course's own code (lesson 03), each figure saved, and the tables the other programs write.
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(stringr)  # the parts of tidyverse the course uses
  library(ChIPpeakAnno); library(UpSetR)
})

# Read the peaks of each replicate.
sample_files <- list.files(path = "./data", pattern = "^WT_.*narrowPeak", full.names = T)
# The course's str_remove("./data/macs2/narrowPeak//"), for the files of this lesson's folder.
vars <- basename(sample_files) %>% str_remove("_peaks.narrowPeak.gz")
for(r in 1:length(sample_files)){
  obj <- ChIPpeakAnno::toGRanges(gzfile(sample_files[r]), format="narrowPeak", header=FALSE)
  assign(vars[r], obj)
}
for (v in vars) cat(v, length(get(v)), "peaks\n")

# Merge the peaks into regions and see which replicates have each.
olaps_wt <- findOverlapsOfPeaks(WT_H3K27ac_ChIPseq_REP1,
                                WT_H3K27ac_ChIPseq_REP2,
                                WT_H3K27ac_ChIPseq_REP3, connectedPeaks = "merge")
set_counts <- olaps_wt$venn_cnt[, colnames(olaps_wt$venn_cnt)] %>%
  as.data.frame() %>%
  mutate(group_number = row_number()) %>%
  pivot_longer(!Counts & !group_number, names_to = 'sample', values_to = 'member') %>%
  filter(member > 0) %>%
  group_by(Counts, group_number) %>%
  summarize(group = paste(sample, collapse = '&'), .groups = "drop")
counts <- data.frame(group = str_remove_all(set_counts$group, "WT_H3K27ac_ChIPseq_"), count = set_counts$Counts) %>%
  arrange(desc(count))
cat(sprintf("regions %d\n", sum(counts$count)))
cat(sprintf("%s %d\n", counts$group, counts$count), sep = "")
cat(sprintf("in all three: %d of %d regions\n", counts$count[counts$group == "REP1&REP2&REP3"], sum(counts$count)))

# Draw the overlaps as a Venn diagram.
svg("venn.svg", 7, 7)
venstats <- makeVennDiagram(olaps_wt, connectedPeaks = "merge",
                            fill=c("#CC79A7", "#56B4E9", "#F0E442"), # circle fill color
                            col=c("#D55E00", "#0072B2", "#E69F00"), #circle border color
                            cat.col=c("#D55E00", "#0072B2", "#E69F00")) # category name color
invisible(dev.off())

# Draw them as an UpSet plot.
set_counts_upset <- set_counts$Counts
names(set_counts_upset) <- set_counts$group
svg("upset.svg", 7, 5)
print(upset(fromExpression(set_counts_upset), order.by = "freq", text.scale = 1.5))
invisible(dev.off())

# Save the results.
merged <- olaps_wt$mergedPeaks
# A merged region joins every peak it overlaps, so a replicate is in it when one of its peaks overlaps it.
replicates <- rowSums(sapply(list(WT_H3K27ac_ChIPseq_REP1, WT_H3K27ac_ChIPseq_REP2, WT_H3K27ac_ChIPseq_REP3),
                             function(p) overlapsAny(merged, p)))
shared <- data.frame(chrom = as.character(seqnames(merged)), start = start(merged), end = end(merged), replicates = replicates)
shared <- data.frame(region = sprintf("%s:%d-%d", shared$chrom, shared$start, shared$end), shared)
write.csv(counts, "counts.csv", row.names = FALSE)
write.csv(shared, "shared.csv", row.names = FALSE)
cat(sprintf("saved counts.csv shared.csv (%d regions) venn.svg upset.svg\n", nrow(shared)))
