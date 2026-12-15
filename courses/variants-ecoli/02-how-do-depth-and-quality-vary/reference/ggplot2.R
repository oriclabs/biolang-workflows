# The course's own code (episode "Data Visualization with ggplot2"), each plot
# saved at 7 by 5 inches, with the tables the other programs write. Run from
# the lesson's folder, with data/ beside it.
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})
variants <- read.csv("data/combined_tidy_vcf.csv")
cat(sprintf("variants %d\n", nrow(variants)))
save <- function(plot, file) {
  svg(file, width = 7, height = 5)
  print(plot)
  invisible(dev.off())
}

# Plot the read depth along the genome.
save(ggplot(data = variants, aes(x = POS, y = DP)) +
  geom_point(), "depth.svg")
save(ggplot(data = variants, aes(x = POS, y = DP)) +
  geom_point(alpha = 0.5), "depth_alpha.svg")
save(ggplot(data = variants, aes(x = POS, y = DP)) +
  geom_point(alpha = 0.5, color = "blue"), "depth_blue.svg")
cat(sprintf("deepest %d at %d\n", max(variants$DP), variants$POS[which.max(variants$DP)]))

# Colour the points by sample.
save(ggplot(data = variants, aes(x = POS, y = DP, color = sample_id)) +
  geom_point(alpha = 0.5), "depth_samples.svg")
save(ggplot(data = variants, aes(x = POS, y = DP, color = sample_id)) +
  geom_line(alpha = 0.5), "depth_lines.svg")

# Name the axes and give the plot a title.
save(ggplot(data = variants, aes(x = POS, y = DP, color = sample_id)) +
  geom_point(alpha = 0.5) +
  labs(x = "Base Pair Position",
       y = "Read Depth (DP)"), "depth_labels.svg")
save(ggplot(data = variants, aes(x = POS, y = DP, color = sample_id)) +
  geom_point(alpha = 0.5) +
  labs(x = "Base Pair Position",
       y = "Read Depth (DP)",
       title = "Read Depth vs. Position"), "depth_title.svg")
save(ggplot(data = variants, aes(x = POS, y = MQ, color = sample_id)) +
  geom_point() +
  labs(x = "Base Pair Position",
       y = "Mapping Quality (MQ)"), "quality.svg")
save(ggplot(data = variants, aes(x = POS, y = DP, color = sample_id)) +
  geom_point(alpha = 0.5) +
  labs(x = "Base Pair Position",
       y = "Read Depth (DP)",
       title = "Read Depth vs. Position") +
  theme(text = element_text(family = "Bookman")), "depth_font.svg")

# Split the plot into one panel for each sample.
save(ggplot(data = variants, aes(x = POS, y = MQ, color = sample_id)) +
  geom_point() +
  labs(x = "Base Pair Position",
       y = "Mapping Quality (MQ)") +
  facet_grid(~ sample_id), "quality_columns.svg")
save(ggplot(data = variants, aes(x = POS, y = MQ, color = sample_id)) +
  geom_point() +
  labs(x = "Base Pair Position",
       y = "Mapping Quality (MQ)") +
  facet_grid(sample_id ~ .), "quality_rows.svg")
save(ggplot(data = variants, aes(x = POS, y = MQ, color = sample_id)) +
  geom_point() +
  labs(x = "Base Pair Position",
       y = "Mapping Quality (MQ)") +
  facet_grid(sample_id ~ .) +
  theme_bw() +
  theme(panel.grid = element_blank()), "quality_white.svg")
save(ggplot(data = variants, aes(x = POS, y = QUAL, color = sample_id)) +
  geom_point() +
  labs(x = "Base Pair Position",
       y = "PHRED-sacled Quality (QUAL)") +
  facet_grid(sample_id ~ .), "qual_rows.svg")
cat(sprintf("calls with MQ below 40: %d\n", sum(variants$MQ < 40)))

# Count the indels of each sample.
save(ggplot(data = variants, aes(x = INDEL, fill = sample_id)) +
  geom_bar() +
  facet_grid(sample_id ~ .), "indels.svg")
save(ggplot(data = variants, aes(x = INDEL, color = sample_id)) +
  geom_bar(show.legend = F) +
  facet_grid(sample_id ~ .), "indels_outline.svg")
indels <- variants %>%
  group_by(sample_id) %>%
  summarize(snps = sum(!INDEL), indels = sum(INDEL))
for (i in seq_len(nrow(indels))) cat(sprintf("%s %d SNPs %d indels\n", indels$sample_id[i], indels$snps[i], indels$indels[i]))

# How is the read depth spread?
density_plot <- ggplot(data = variants, aes(x = DP)) +
  geom_density()
save(density_plot, "depth_density.svg")
save(ggplot(data = variants, aes(x = DP, fill = sample_id)) +
  geom_density(alpha = 0.5) +
  theme_bw(), "depth_density_samples.svg")
curve <- layer_data(density_plot)
cat(sprintf("most common depth about %.1f\n", curve$x[which.max(curve$density)]))

# Save the results.
samples <- variants %>%
  group_by(sample_id) %>%
  summarize(variants = n(), mean_DP = mean(DP), mean_MQ = mean(MQ), mean_QUAL = mean(QUAL))
write.csv(indels, "indels.csv", row.names = FALSE)
write.csv(samples, "samples.csv", row.names = FALSE)
cat("saved indels.csv samples.csv and 17 plots\n")
