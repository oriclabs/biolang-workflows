# Are the peaks good? A peak file first, then the quality of every sample.
# ChIP-seq of H3K27ac in mouse cortex: three normal (WT) samples and three
# without PRDM16 (cKO), each with an input sample of the same chromatin.
library(biolang)

metrics <- read.csv("data/metrics.csv")
cat(sprintf("samples %d\n", nrow(metrics)))

# Read a peak file and see what each peak holds.
# A narrowPeak file is BED with four more columns; it has no header line.
peaks <- read.delim(gzfile("data/WT_H3K27ac_ChIPseq_REP1_peaks.narrowPeak.gz"), header = FALSE,
                    col.names = c("chrom", "start", "end", "name", "score", "strand", "signal", "p", "q", "summit"))
peaks$width <- peaks$end - peaks$start
cat(sprintf("peaks %d\n", nrow(peaks)))
cat(sprintf("median width %.0f\n", median(peaks$width)))
cat(sprintf("widest %d\n", max(peaks$width)))
top <- peaks[order(-peaks$signal, method = "radix"), ][1, ]
cat(sprintf("strongest %s:%d\n", top$chrom, top$start + top$summit))

# Did every sample get enough reads, and did they map?
# Samples in R's order (letters before case), last first, as the course's plots show them.
bars <- function(t, y, title, axis, more, legend) bl$layered_plot(t, list(
  x = "sample", y = y, flip = TRUE, x_levels = rev(t$sample[order(tolower(t$sample), method = "radix")]),
  theme = "bw", minor_grid = TRUE, width = 700L, height = 450L,
  title = title, title_align = "center", xlabel = "", ylabel = axis,
  legend = legend, legend_title = "Antibody", legend_title_align = "center",
  layers = c(list(list(geom = "col", fill_by = "antibody")), more)))
dashed <- function(at, colour) list(geom = "hline", yintercept = at, color = colour, linetype = "dashed", linewidth = 1.5)
qc <- transform(metrics, millions = total_reads / 1e6)
invisible(bl$save_svg(bars(qc, "millions", "Total reads", "Millions of reads", list(dashed(20, "black")), TRUE), "total_reads.svg"))
invisible(bl$save_svg(bars(qc, "mapped_reads_pct", "Mapping Rate", "Percent of Reads Mapped", list(dashed(70, "black")), TRUE), "mapping_rate.svg"))
cat(sprintf("under 20 million reads: %d\n", sum(qc$millions < 20)))
cat(sprintf("lowest mapping rate %g%%\n", min(qc$mapped_reads_pct)))

# Is there more signal than noise?
# Strand cross-correlation and the reads in peaks exist only for the ChIP samples.
chip <- qc[qc$antibody != "input", ]
invisible(bl$save_svg(bars(chip, "nsc", "Normalized Strand Cross-Correlation", "NSC coefficient", list(), FALSE), "nsc.svg"))
invisible(bl$save_svg(bars(chip, "rsc", "Relative Strand Cross-Correlation", "RSC Coefficient", list(), FALSE), "rsc.svg"))
invisible(bl$save_svg(bars(chip, "frip", "Fraction of Reads in Peaks", "FRiP", list(), FALSE), "frip.svg"))
cat(sprintf("lowest NSC %s lowest RSC %s\n", min(chip$nsc), min(chip$rsc)))
cat(sprintf("FRiP from %s to %s\n", min(chip$frip), max(chip$frip)))

# Is each library complex enough, and are the peak counts alike?
invisible(bl$save_svg(bars(qc, "nrf", "Non-Redundant Fraction", "Non-Redundant Fraction",
  list(dashed(0.9, "#00ff00"), dashed(0.8, "orange"), dashed(0.5, "red")), TRUE), "nrf.svg"))
invisible(bl$save_svg(bars(chip, "peak_count", "Number of Peaks", "Number of Peaks", list(), FALSE), "peaks.svg"))
cat(sprintf("lowest NRF %.3f\n", min(qc$nrf)))
cat(sprintf("peaks from %d to %d\n", min(chip$peak_count), max(chip$peak_count)))

# Save the results.
# One row per sample, with ENCODE's guidelines for reads, mapping and library complexity.
checked <- transform(qc, enough_reads = millions >= 20, mapped = mapped_reads_pct >= 70,
  library = ifelse(nrf > 0.9, "ideal", ifelse(nrf >= 0.8, "compliant", ifelse(nrf >= 0.5, "acceptable", "concerning"))))
checked <- checked[c("sample", "antibody", "genotype", "millions", "mapped_reads_pct", "nsc", "rsc", "frip", "nrf", "peak_count",
                     "enough_reads", "mapped", "library")]
write.csv(checked, "quality.csv", row.names = FALSE, na = "")
cat("saved quality.csv total_reads.svg mapping_rate.svg nsc.svg rsc.svg frip.svg nrf.svg peaks.svg\n")
