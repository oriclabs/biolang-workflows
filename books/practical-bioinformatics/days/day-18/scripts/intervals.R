#!/usr/bin/env Rscript
# Day 18: Genomic Coordinates and Intervals (R version)
# Uses GenomicRanges and IRanges from Bioconductor
#
# Coordinates: BioLang intervals (like BED) are 0-based and half-open;
# GRanges are 1-based and closed. A BioLang interval [start, end) is the
# GRanges start + 1 .. end, and is printed back as start(gr) - 1 .. end(gr).

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(IRanges)
  library(rtracklayer)
})

# A GRanges from 0-based, half-open coordinates
bl_ranges <- function(chrom, start, end, strand = "*") {
  GRanges(seqnames = chrom, ranges = IRanges(start = start + 1, end = end), strand = strand)
}

# An interval written the way BioLang prints one: chrom:start-end(strand)
show_interval <- function(gr) {
  strand <- sub("*", ".", as.character(strand(gr)), fixed = TRUE)
  sprintf("%s:%d-%d(%s)", as.character(seqnames(gr)), start(gr) - 1, end(gr), strand)
}

# Print a data frame the way BioLang prints a table (text and integer columns)
print_table <- function(df) {
  types <- ifelse(vapply(df, is.integer, TRUE), "<int>", "<str>")
  cells <- lapply(df, as.character)
  widths <- pmax(nchar(names(df)), nchar(types), vapply(cells, function(x) max(nchar(x)), 0L))
  line <- function(v) sub(" +$", "", paste(sprintf(" %-*s ", widths, v), collapse = "|"))
  cat(sprintf("Table: %d rows x %d cols\n", nrow(df), ncol(df)))
  cat(line(names(df)), "\n", line(types), "\n", sep = "")
  rule <- paste(strrep("-", widths + 2), collapse = "+")
  cat(" ", substr(rule, 2, nchar(rule) - 1), "\n", sep = "")
  for (i in seq_len(nrow(df))) cat(line(vapply(cells, `[`, "", i)), "\n", sep = "")
  cat("\n")
}

# ── 1. Creating intervals ─────────────────────────────────────────────

cat("=== Creating Intervals ===\n\n")

brca1 <- bl_ranges("chr17", 43044295, 43125483)
tp53 <- bl_ranges("chr17", 7668402, 7687550)

cat(sprintf("BRCA1: %s\n", show_interval(brca1)))
cat(sprintf("  Chromosome: %s\n", as.character(seqnames(brca1))))
cat(sprintf("  Start: %d\n", start(brca1) - 1))
cat(sprintf("  End: %d\n", end(brca1)))
cat(sprintf("  Length: %d bp\n", width(brca1)))
cat(sprintf("\nTP53: %s\n", show_interval(tp53)))
cat(sprintf("  Length: %d bp\n", width(tp53)))
gene <- bl_ranges("chr17", 43044295, 43125483, strand = "-")
cat(sprintf("Strand: %s\n", as.character(strand(gene))))

# ── 2. Reading BED files ──────────────────────────────────────────────

cat("\n=== Reading BED Files ===\n\n")

exons <- import("data/exons.bed", format = "BED")  # start converted to 1-based
cat(sprintf("Exon regions: %d\n", length(exons)))
cat(sprintf("Total exonic bases: %d\n", sum(width(exons))))

cat("\nFirst 5 exons:\n")
for (i in 1:5) {
  cat(sprintf("  %s: %s:%d-%d (%d bp)\n", exons$name[i], as.character(seqnames(exons)[i]),
              start(exons)[i] - 1, end(exons)[i], width(exons)[i]))
}

# ── 3. Interval trees and overlap queries ─────────────────────────────

cat("\n=== Interval Trees ===\n\n")

regions <- bl_ranges("chr17", c(43044295, 43060000, 43080000, 43100000),
                     c(43050000, 43070000, 43090000, 43125483))
query <- bl_ranges("chr17", 43065000, 43085000)
hits <- findOverlaps(query, regions)
cat(sprintf("Query: %s\n", show_interval(query)))
cat(sprintf("Overlapping regions: %d\n", length(hits)))
cat(sprintf("Number of overlaps: %d\n", countOverlaps(query, regions)))

cat("\nBulk overlap queries:\n")
bulk_queries <- bl_ranges("chr17", c(43045000, 43065000, 43095000),
                          c(43046000, 43066000, 43096000))
counts <- countOverlaps(bulk_queries, regions)
for (i in seq_along(counts)) cat(sprintf("  Query %d: %d overlaps\n", i - 1, counts[i]))
cat(sprintf("  Total (bulk_overlaps): %d\n", sum(counts)))

# The region nearest the query's midpoint (0-based 43055500)
lonely <- bl_ranges("chr17", 43055000, 43056000)
middle <- (43055000 + 43056000) %/% 2
nearest_idx <- nearest(bl_ranges("chr17", middle, middle + 1), regions)
cat(sprintf("\nNearest to %s: chr17:%d-%d\n", show_interval(lonely),
            start(regions)[nearest_idx] - 1, end(regions)[nearest_idx]))

# ── 4. Variant-in-region filtering ────────────────────────────────────

cat("\n=== Variant-in-Region Filtering ===\n\n")

vcf_lines <- readLines("data/variants.vcf", warn = FALSE)
vcf_df <- read.delim(text = vcf_lines[!grepl("^#", vcf_lines)], header = FALSE)
colnames(vcf_df) <- c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                      "FORMAT", "SAMPLE1")

# A VCF position is 1-based, so it is already a one-base GRanges
variants_gr <- GRanges(seqnames = vcf_df$CHROM, ranges = IRanges(vcf_df$POS, vcf_df$POS))
exonic <- overlapsAny(variants_gr, exons)

cat(sprintf("Total variants: %d\n", length(variants_gr)))
cat(sprintf("Exonic variants: %d\n", sum(exonic)))
cat(sprintf("Intronic/intergenic: %d\n", sum(!exonic)))

# ── 5. Coverage analysis ──────────────────────────────────────────────

cat("\n=== Coverage Analysis ===\n\n")

reads <- bl_ranges("chr1", c(100, 150, 200, 400, 420), c(250, 300, 350, 550, 600))
depth <- coverage(reads)[["chr1"]]  # run-length depth from base 1
runs <- data.frame(start = start(depth) - 1L, end = end(depth), depth = runValue(depth))
cov <- data.frame(chrom = "chr1", runs[runs$depth > 0, ])
rownames(cov) <- NULL
cat(sprintf("Coverage segments: %d\n", nrow(cov)))
print_table(cov)
cat(sprintf("Maximum depth: %d\n", max(cov$depth)))

# ── 6. Coordinate conversion ──────────────────────────────────────────

cat("\n=== Coordinate Conversion ===\n\n")

bed_start <- 43044294
bed_end <- 43044295
vcf_pos <- bed_start + 1
cat(sprintf("BED %d-%d -> VCF pos %d\n", bed_start, bed_end, vcf_pos))

vcf_p <- 43044295
bed_s <- vcf_p - 1
bed_e <- vcf_p
cat(sprintf("VCF pos %d -> BED %d-%d\n", vcf_p, bed_s, bed_e))

roundtrip <- bed_s + 1
cat(sprintf("Round-trip VCF pos: %d (should be %d)\n", roundtrip, vcf_p))

# ── 7. GFF annotations ────────────────────────────────────────────────

cat("\n=== GFF Annotations ===\n\n")

features <- import("data/annotations.gff", format = "GFF3")  # GFF is 1-based already
cat(sprintf("GFF features: %d\n", length(features)))
brca1_exons <- features[features$type == "exon" & grepl("BRCA1", features$Name)]
cat(sprintf("BRCA1 exons: %d\n", length(brca1_exons)))
cat(sprintf("Interval tree built from %d exons\n", length(brca1_exons)))
hit <- subsetByOverlaps(brca1_exons, GRanges("chr17", IRanges(43045684, 43045684)))[1]
cat(sprintf("chr17:43045684 falls in the exon at %d-%d (0-based)\n", start(hit) - 1, end(hit)))

# ── 8. Writing BED files ──────────────────────────────────────────────

cat("\n=== Writing BED Files ===\n\n")

high_cov <- bl_ranges("chr17", c(43044295, 43100000), c(43050000, 43125483))
export(high_cov, "results/high_coverage.bed", format = "BED")
cat("Wrote high-coverage regions to BED file\n")

# ── 9. Exome coverage report ──────────────────────────────────────────

cat("\n=== Exome Coverage Report ===\n\n")

targets <- import("data/exons.bed", format = "BED")
cat(sprintf("Target regions: %d\n", length(targets)))
cat(sprintf("Total target bases: %d\n", sum(width(targets))))

on <- overlapsAny(variants_gr, targets)
cat("\nVariant classification:\n")
cat(sprintf("  On-target:  %d\n", sum(on)))
cat(sprintf("  Off-target: %d\n", sum(!on)))
cat(sprintf("  On-target rate: %.1f%%\n", sum(on) * 100 / length(on)))

on_target <- data.frame(chrom = vcf_df$CHROM, pos = vcf_df$POS, id = vcf_df$ID,
                        ref = vcf_df$REF, alt = vcf_df$ALT,
                        clnsig = sub(".*CLNSIG=([^;]*).*", "\\1", vcf_df$INFO))[on, ]
counts <- table(on_target$chrom)
by_chrom <- data.frame(chrom = names(counts), n = as.integer(counts))
by_chrom <- by_chrom[order(by_chrom$chrom, method = "radix"), ]
cat("\nOn-target variants per chromosome:\n")
print_table(by_chrom)

write.csv(on_target, "results/on_target_variants.csv", row.names = FALSE)
cat("\nResults saved\n")
cat("\n=== Report complete ===\n")
