# The course's own code (episodes "R Basics continued - factors and data
# frames" and "Data Wrangling and Analyses with Tidyverse"), with the tables
# the other programs write. Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages(library(dplyr))

variants <- read.csv("data/combined_tidy_vcf.csv")
cat(sprintf("variants %d columns %d\n", nrow(variants), ncol(variants)))

# Which bases do the SNPs change to?
subset <- data.frame(variants[, c(1:3, 6)])
alt_alleles <- subset$ALT
snps <- c(alt_alleles[alt_alleles == "A"],
  alt_alleles[alt_alleles=="T"],
  alt_alleles[alt_alleles=="G"],
  alt_alleles[alt_alleles=="C"])
factor_snps <- factor(snps)
counts <- summary(factor_snps)
for (b in names(counts)) cat(sprintf("%s %d\n", b, counts[[b]]))
svg("snps.svg", 7, 7)
plot(factor_snps)
invisible(dev.off())
ordered_factor_snps <- factor(factor_snps, levels = names(sort(table(factor_snps))))
svg("snps_ordered.svg", 7, 7)
plot(ordered_factor_snps)
invisible(dev.off())
cat(sprintf("rarest %s commonest %s\n", levels(ordered_factor_snps)[1], levels(ordered_factor_snps)[4]))

# Which calls pass a filter?
first <- filter(variants, sample_id == "SRR2584863")
cat(sprintf("SRR2584863 %d\n", nrow(first)))
cat(sprintf("SRR2584863 with QUAL >= 100: %d\n", nrow(filter(variants, sample_id == "SRR2584863", QUAL >= 100))))
cat(sprintf("SRR2584863 with MQ >= 50 or QUAL >= 100: %d\n",
  nrow(filter(variants, sample_id == "SRR2584863", (MQ >= 50 | QUAL >= 100)))))
cat(sprintf("SNPs between 1 and 2 Mb with QUAL > 200: %d\n",
  nrow(filter(variants, POS >= 1e6 & POS <= 2e6, QUAL > 200, !INDEL))))

# How sure is each call?
sure <- variants %>%
  mutate(POLPROB = 1 - 10 ^ -(QUAL/10)) %>%
  select(sample_id, POS, QUAL, POLPROB)
least <- sure[which.min(sure$POLPROB), ]
cat(sprintf("least sure: QUAL %s POLPROB %.4f\n", format(least$QUAL, digits = 15), least$POLPROB))

# How many variants does each sample have, and how deep are they?
samples <- variants %>%
  group_by(sample_id) %>%
  summarize(
    variants = n(),
    indels = sum(INDEL),
    mean_DP = mean(DP),
    median_DP = median(DP),
    min_DP = min(DP),
    max_DP = max(DP))
for (i in seq_len(nrow(samples))) cat(sprintf("%s %d variants, %d indels, mean DP %.2f\n",
  samples$sample_id[i], samples$variants[i], samples$indels[i], samples$mean_DP[i]))
indels <- variants %>% count(INDEL)
cat(sprintf("indels %d\n", indels$n[indels$INDEL]))

# Save the results.
write.csv(data.frame(base = names(counts), count = as.integer(counts)), "alt_bases.csv", row.names = FALSE)
write.csv(samples, "samples.csv", row.names = FALSE)
cat("saved alt_bases.csv samples.csv snps.svg snps_ordered.svg\n")
