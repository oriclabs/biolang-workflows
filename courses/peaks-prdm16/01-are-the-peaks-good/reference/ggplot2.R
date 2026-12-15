# The course's own code (lesson 02a), each plot saved, and the table the other programs write.
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })  # the parts of tidyverse the course uses

metrics <- read.csv("data/metrics.csv")
cat("samples", nrow(metrics), "\n")

# Read a peak file and see what each peak holds.
peaks <- read.table(gzfile("data/WT_H3K27ac_ChIPseq_REP1_peaks.narrowPeak.gz"), sep = "\t",
                    col.names = c("chrom", "start", "end", "name", "score", "strand", "signal", "p", "q", "summit"))
peaks$width <- peaks$end - peaks$start
cat("peaks", nrow(peaks), "\n")
cat("median width", median(peaks$width), "\n")
cat("widest", max(peaks$width), "\n")
top <- peaks[order(-peaks$signal), ][1, ]
cat(sprintf("strongest %s:%d\n", top$chrom, top$start + top$summit))

# Did every sample get enough reads, and did they map?
svg("total_reads.svg", width = 7, height = 4.5)
print(metrics %>%
  ggplot(aes(x = sample, y = total_reads/1e6, fill = antibody)) +
  geom_bar(stat = "identity") +
  theme_bw() +
  coord_flip() +
  scale_y_continuous(name = "Millions of reads") +
  scale_x_discrete(limits = rev) +
  xlab("") +
  ggtitle("Total reads") +
  theme(plot.title = element_text(hjust = 0.5)) +
  labs(fill = "Antibody") +
  theme(legend.title = element_text(hjust = 0.5)) +
  geom_hline(yintercept=20, color = "black", linetype = "dashed", linewidth=.5))
invisible(dev.off())
svg("mapping_rate.svg", width = 7, height = 4.5)
print(metrics %>%
  ggplot(aes(x = sample, y = mapped_reads_pct, fill = antibody)) +
  geom_bar(stat = "identity") +
  theme_bw() +
  coord_flip() +
  scale_y_continuous(name = "Percent of Reads Mapped") +
  scale_x_discrete(limits = rev) +
  xlab("") +
  ggtitle("Mapping Rate") +
  theme(plot.title = element_text(hjust = 0.5)) +
  labs(fill = "Antibody") +
  theme(legend.title = element_text(hjust = 0.5)) +
  geom_hline(yintercept=70, color = "black", linetype = "dashed", linewidth=.5))
invisible(dev.off())
cat("under 20 million reads:", sum(metrics$total_reads / 1e6 < 20), "\n")
cat(sprintf("lowest mapping rate %s%%\n", min(metrics$mapped_reads_pct)))

# Is there more signal than noise?
chip_plot <- function(file, column, title, axis) {
  svg(file, width = 7, height = 4.5)
  print(metrics %>%
    filter(antibody != "input") %>%
    ggplot(aes(x = sample, y = .data[[column]], fill = antibody)) +
    geom_bar(stat = "identity") +
    theme_bw() +
    coord_flip() +
    scale_y_continuous(name = axis) +
    scale_x_discrete(limits = rev) +
    xlab("") +
    ggtitle(title) +
    theme(plot.title = element_text(hjust = 0.5)) +
    theme(legend.position = "none"))
  invisible(dev.off())
}
chip_plot("nsc.svg", "nsc", "Normalized Strand Cross-Correlation", "NSC coefficient")
chip_plot("rsc.svg", "rsc", "Relative Strand Cross-Correlation", "RSC Coefficient")
chip_plot("frip.svg", "frip", "Fraction of Reads in Peaks", "FRiP")
chip <- metrics %>% filter(antibody != "input")
cat("lowest NSC", min(chip$nsc), "lowest RSC", min(chip$rsc), "\n")
cat("FRiP from", min(chip$frip), "to", max(chip$frip), "\n")

# Is each library complex enough, and are the peak counts alike?
svg("nrf.svg", width = 7, height = 4.5)
print(metrics %>%
  ggplot(aes(x = sample, y = nrf, fill = antibody)) +
  geom_bar(stat = "identity") +
  theme_bw() +
  coord_flip() +
  scale_y_continuous(name = "Non-Redundant Fraction") +
  scale_x_discrete(limits = rev) +
  xlab("") +
  ggtitle("Non-Redundant Fraction") +
  theme(plot.title = element_text(hjust = 0.5)) +
  labs(fill = "Antibody") +
  theme(legend.title = element_text(hjust = 0.5)) +
  geom_hline(yintercept = 0.9, linetype = "dashed", color="green") +
  geom_hline(yintercept = 0.8, linetype = "dashed", color="orange") +
  geom_hline(yintercept = 0.5, linetype = "dashed", color="red"))
invisible(dev.off())
chip_plot("peaks.svg", "peak_count", "Number of Peaks", "Number of Peaks")
cat(sprintf("lowest NRF %.3f\n", min(metrics$nrf)))
cat("peaks from", min(chip$peak_count), "to", max(chip$peak_count), "\n")

# Save the results.
checked <- metrics %>%
  mutate(millions = total_reads / 1e6,
         enough_reads = millions >= 20,
         mapped = mapped_reads_pct >= 70,
         library = ifelse(nrf > 0.9, "ideal", ifelse(nrf >= 0.8, "compliant", ifelse(nrf >= 0.5, "acceptable", "concerning")))) %>%
  select(sample, antibody, genotype, millions, mapped_reads_pct, nsc, rsc, frip, nrf, peak_count, enough_reads, mapped, library)
write.csv(checked, "quality.csv", row.names = FALSE, na = "")
cat("saved quality.csv\n")
