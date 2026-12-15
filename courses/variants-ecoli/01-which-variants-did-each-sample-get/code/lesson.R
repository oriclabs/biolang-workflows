# Which variants did each sample get? A table of variant calls, the bases
# the SNPs change to, and the counts that sum up each sample.
# Three E. coli samples from a long-term evolution experiment, each called
# against the ancestor's genome. One row per variant of a sample.
library(biolang)

variants <- read.csv("data/combined_tidy_vcf.csv")
cat(sprintf("variants %d columns %d\n", nrow(variants), ncol(variants)))

# Which bases do the SNPs change to?
# A SNP's ALT is one base; an indel's is longer. Bars as R's plot() of a factor draws them.
snps <- variants[variants$ALT %in% c("A", "C", "G", "T"), "ALT", drop = FALSE]
counts <- table(snps$ALT)
bases <- data.frame(base = names(counts), count = as.integer(counts))
for (i in seq_len(nrow(bases))) cat(sprintf("%s %d\n", bases$base[i], bases$count[i]))
bars <- function(levels) bl$layered_plot(snps, list(
  x = "ALT", x_levels = levels, theme = "base", width = 504L, height = 504L,
  xlabel = "", ylabel = "", legend = FALSE, layers = list(list(geom = "bar"))))
invisible(bl$save_svg(bars(bases$base), "snps.svg"))
# The same bars from the rarest base to the commonest.
rising <- bases[order(bases$count), ]
invisible(bl$save_svg(bars(rising$base), "snps_ordered.svg"))
cat(sprintf("rarest %s commonest %s\n", rising$base[1], rising$base[4]))

# Which calls pass a filter?
# Each filter keeps the rows for which its test is true.
first <- variants[variants$sample_id == "SRR2584863", ]
cat(sprintf("SRR2584863 %d\n", nrow(first)))
cat(sprintf("SRR2584863 with QUAL >= 100: %d\n", sum(first$QUAL >= 100)))
cat(sprintf("SRR2584863 with MQ >= 50 or QUAL >= 100: %d\n", sum(first$MQ >= 50 | first$QUAL >= 100)))
window <- variants[variants$POS >= 1e6 & variants$POS <= 2e6 & variants$QUAL > 200 & !variants$INDEL, ]
cat(sprintf("SNPs between 1 and 2 Mb with QUAL > 200: %d\n", nrow(window)))

# How sure is each call?
# QUAL is PHRED-scaled: the chance that the site does not vary is 10^(-QUAL/10).
sure <- transform(variants, POLPROB = 1 - 10^(-QUAL / 10))
least <- sure[which.min(sure$POLPROB), ]
cat(sprintf("least sure: QUAL %s POLPROB %.4f\n", format(least$QUAL, digits = 15), least$POLPROB))

# How many variants does each sample have, and how deep are they?
# DP is the number of reads that cover the site.
samples <- do.call(rbind, lapply(split(variants, variants$sample_id), function(rows) data.frame(
  sample_id = rows$sample_id[1], variants = nrow(rows), indels = sum(rows$INDEL),
  mean_DP = mean(rows$DP), median_DP = median(rows$DP), min_DP = min(rows$DP), max_DP = max(rows$DP))))
for (i in seq_len(nrow(samples))) cat(sprintf("%s %d variants, %d indels, mean DP %.2f\n",
  samples$sample_id[i], samples$variants[i], samples$indels[i], samples$mean_DP[i]))
cat(sprintf("indels %d\n", sum(variants$INDEL)))

# Save the results.
write.csv(bases, "alt_bases.csv", row.names = FALSE)
write.csv(samples, "samples.csv", row.names = FALSE)
cat("saved alt_bases.csv samples.csv snps.svg snps_ordered.svg\n")
