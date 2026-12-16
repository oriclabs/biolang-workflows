# How do depth and quality vary along the genome? One table of variant calls,
# drawn layer by layer as ggplot2 draws it.
# Three E. coli samples of one population, after 5,000, 15,000 and 50,000
# generations. One row per variant of a sample.
library(biolang)

variants <- read.csv("data/combined_tidy_vcf.csv")
cat(sprintf("variants %d\n", nrow(variants)))
plot <- function(options, file) invisible(bl$save_svg(bl$layered_plot(variants, c(list(width = 700L, height = 500L), options)), file))
point <- function(...) list(list(geom = "point", ...))

# Plot the read depth along the genome.
# Each variant is a point: its position (POS) across, its read depth (DP) up.
depth <- list(x = "POS", y = "DP")
plot(c(depth, list(layers = point())), "depth.svg")
# Points half see-through show where they pile up, and a colour can be set for all.
plot(c(depth, list(layers = point(alpha = 0.5))), "depth_alpha.svg")
plot(c(depth, list(layers = point(alpha = 0.5, color = "blue"))), "depth_blue.svg")
cat(sprintf("deepest %d at %d\n", max(variants$DP), variants$POS[which.max(variants$DP)]))

# Colour the points by sample.
# A column mapped to colour gives each sample its own, and a legend.
by_sample <- c(depth, list(color_by = "sample_id"))
plot(c(by_sample, list(layers = point(alpha = 0.5))), "depth_samples.svg")
# Lines join each sample's variants in order of position.
plot(c(by_sample, list(layers = list(list(geom = "line", alpha = 0.5)))), "depth_lines.svg")

# Name the axes and give the plot a title.
labelled <- c(by_sample, list(xlabel = "Base Pair Position", ylabel = "Read Depth (DP)", layers = point(alpha = 0.5)))
plot(labelled, "depth_labels.svg")
plot(c(labelled, list(title = "Read Depth vs. Position")), "depth_title.svg")
# The same for mapping quality (MQ), and the first plot again in another typeface.
quality <- list(x = "POS", y = "MQ", color_by = "sample_id", xlabel = "Base Pair Position",
                ylabel = "Mapping Quality (MQ)", layers = point())
plot(quality, "quality.svg")
plot(c(labelled, list(title = "Read Depth vs. Position", font_family = "Bookman")), "depth_font.svg")

# Split the plot into one panel for each sample.
# Panels side by side, as facet_grid(~ sample_id), or one above another, as facet_grid(sample_id ~ .).
plot(c(quality, list(facet_by = "sample_id", facet_layout = "columns")), "quality_columns.svg")
plot(c(quality, list(facet_by = "sample_id", facet_layout = "rows")), "quality_rows.svg")
# A white background without grid lines, as theme_bw() and no panel grid.
plot(c(quality, list(facet_by = "sample_id", facet_layout = "rows", theme = "bw",
                     vertical_grid = FALSE, horizontal_grid = FALSE)), "quality_white.svg")
plot(list(x = "POS", y = "QUAL", color_by = "sample_id", xlabel = "Base Pair Position", ylabel = "PHRED-sacled Quality (QUAL)",
          facet_by = "sample_id", facet_layout = "rows", layers = point()), "qual_rows.svg")
cat(sprintf("calls with MQ below 40: %d\n", sum(variants$MQ < 40)))

# Count the indels of each sample.
# A bar layer counts the rows of each value of x: here false and true.
bar <- list(list(geom = "bar"))
plot(list(x = "INDEL", fill_by = "sample_id", facet_by = "sample_id", facet_layout = "rows", layers = bar), "indels.svg")
plot(list(x = "INDEL", color_by = "sample_id", legend = FALSE, facet_by = "sample_id", facet_layout = "rows", layers = bar),
     "indels_outline.svg")
indels <- do.call(rbind, lapply(split(variants, variants$sample_id), function(rows)
  data.frame(sample_id = rows$sample_id[1], snps = sum(!rows$INDEL), indels = sum(rows$INDEL))))
for (i in seq_len(nrow(indels))) cat(sprintf("%s %d SNPs %d indels\n", indels$sample_id[i], indels$snps[i], indels$indels[i]))

# How is the read depth spread?
# A density curve is a smoothed histogram whose area is 1.
plot(list(x = "DP", layers = list(list(geom = "density"))), "depth_density.svg")
plot(list(x = "DP", fill_by = "sample_id", theme = "bw", layers = list(list(geom = "density", alpha = 0.5))),
     "depth_density_samples.svg")
curve <- bl$layered_plot(variants, list(x = "DP", layers = list(list(geom = "density")), format = "data"))
points <- as.data.frame(curve$panels[[1]]$layers[[1]]$curves[[1]]$data)
cat(sprintf("most common depth about %.1f\n", points$x[which.max(points$density)]))

# Save the results.
samples <- do.call(rbind, lapply(split(variants, variants$sample_id), function(rows) data.frame(
  sample_id = rows$sample_id[1], variants = nrow(rows), mean_DP = mean(rows$DP), mean_MQ = mean(rows$MQ), mean_QUAL = mean(rows$QUAL))))
write.csv(indels, "indels.csv", row.names = FALSE)
write.csv(samples, "samples.csv", row.names = FALSE)
cat("saved indels.csv samples.csv and 17 plots\n")
