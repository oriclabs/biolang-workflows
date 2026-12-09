#!/usr/bin/env Rscript
# Day 21: Performance and Parallel Processing — R equivalent

library(parallel)

# Round half away from zero, as BioLang does (R's round() rounds half to even)
bl_round <- function(x, places) sign(x) * floor(abs(x) * 10^places + 0.5) / 10^places

# A float the way BioLang prints it: 150.0 rather than 150, else the shortest digits
num <- function(v) {
  if (v == round(v)) return(sprintf("%.1f", v))
  for (d in 15:17) if (as.numeric(sprintf("%.*g", d, v)) == v) break
  sprintf("%.*g", d, v)
}

speedup <- function(slow, fast) if (fast > 0) bl_round(slow / fast, 1) else 0

report <- function(gc_values, lengths, elapsed) {
  cat(sprintf("  Mean GC:    %s%%\n", num(bl_round(mean(gc_values) * 100, 1))))
  cat(sprintf("  High GC:    %d reads\n", sum(gc_values > 0.5)))
  cat(sprintf("  Mean len:   %s\n", num(bl_round(mean(lengths), 1))))
  cat(sprintf("  Length range: %d-%d\n", min(lengths), max(lengths)))
  cat(sprintf("  Time:       %ss\n", num(bl_round(elapsed, 3))))
}

# Print a data frame the way BioLang prints a table
print_table <- function(df) {
  types <- ifelse(vapply(df, is.numeric, TRUE), "<dbl>", "<str>")
  cells <- lapply(df, function(x) if (is.numeric(x)) vapply(x, num, "") else x)
  widths <- pmax(nchar(names(df)), nchar(types), vapply(cells, function(x) max(nchar(x)), 0L))
  line <- function(v) sub(" +$", "", paste(sprintf(" %-*s ", widths, v), collapse = "|"))
  cat(sprintf("Table: %d rows x %d cols\n", nrow(df), ncol(df)))
  cat(line(names(df)), "\n", line(types), "\n", sep = "")
  rule <- paste(strrep("-", widths + 2), collapse = "+")
  cat(" ", substr(rule, 2, nchar(rule) - 1), "\n", sep = "")
  for (i in seq_len(nrow(df))) cat(line(vapply(cells, `[`, "", i)), "\n", sep = "")
  cat("\n")
}

gc_content <- function(seq) {
  chars <- strsplit(toupper(seq), "")[[1]]
  if (length(chars) == 0) return(0.0)
  sum(chars %in% c("G", "C")) / length(chars)
}

count_kmers <- function(seq, k = 6) {
  n <- nchar(seq)
  if (n < k) return(0L)
  length(sapply(1:(n - k + 1), function(i) substr(seq, i, i + k - 1)))
}

read_fastq_simple <- function(path) {
  lines <- readLines(path, warn = FALSE)
  n <- length(lines) %/% 4
  seqs <- lines[seq(2, length(lines), by = 4)]
  seqs[1:n]
}

read_fasta_simple <- function(path) {
  lines <- readLines(path, warn = FALSE)
  seqs <- character(0)
  current_seq <- ""
  for (line in lines) {
    if (startsWith(line, ">")) {
      if (nchar(current_seq) > 0) {
        seqs <- c(seqs, current_seq)
      }
      current_seq <- ""
    } else {
      current_seq <- paste0(current_seq, line)
    }
  }
  if (nchar(current_seq) > 0) {
    seqs <- c(seqs, current_seq)
  }
  seqs
}

cat(strrep("=", 60), "\n", sep = "")
cat("Day 21: Performance and Parallel Processing\n")
cat(strrep("=", 60), "\n\n", sep = "")

seqs <- read_fastq_simple("data/sample.fastq")
cat(sprintf("Loaded %d reads\n", length(seqs)))

# --- Serial GC analysis ---
cat("\n-- Serial GC Analysis --\n\n")
t0 <- proc.time()
gc_values <- sapply(seqs, gc_content, USE.NAMES = FALSE)
lengths <- nchar(seqs)
serial_time <- unname((proc.time() - t0)["elapsed"])

report(gc_values, lengths, serial_time)

# --- Parallel GC analysis ---
cat("\n-- Parallel GC Analysis --\n\n")
n_cores <- detectCores()
t0 <- proc.time()
cl <- makeCluster(n_cores)
clusterExport(cl, "gc_content")
gc_values_par <- parSapply(cl, seqs, gc_content)
stopCluster(cl)
lengths_par <- nchar(seqs)
parallel_time <- unname((proc.time() - t0)["elapsed"])

report(gc_values_par, lengths_par, parallel_time)
cat(sprintf("  Speedup:    %sx\n", num(speedup(serial_time, parallel_time))))

# --- Streaming GC analysis ---
cat("\n-- Streaming GC Analysis --\n\n")
t0 <- proc.time()
con <- file("data/sample.fastq", "r")
stream_gc_sum <- 0.0
stream_len_sum <- 0
stream_high <- 0
stream_count <- 0
stream_min <- .Machine$integer.max
stream_max <- 0

while (TRUE) {
  header <- readLines(con, n = 1, warn = FALSE)
  if (length(header) == 0) break
  seq_line <- readLines(con, n = 1, warn = FALSE)
  plus_line <- readLines(con, n = 1, warn = FALSE)
  qual_line <- readLines(con, n = 1, warn = FALSE)

  gc <- gc_content(seq_line)
  l <- nchar(seq_line)
  stream_gc_sum <- stream_gc_sum + gc
  stream_len_sum <- stream_len_sum + l
  if (gc > 0.5) stream_high <- stream_high + 1
  if (l < stream_min) stream_min <- l
  if (l > stream_max) stream_max <- l
  stream_count <- stream_count + 1
}
close(con)
stream_time <- unname((proc.time() - t0)["elapsed"])

cat(sprintf("  Mean GC:    %s%%\n", num(bl_round(stream_gc_sum / stream_count * 100, 1))))
cat(sprintf("  High GC:    %d reads\n", stream_high))
cat(sprintf("  Mean len:   %s\n", num(bl_round(stream_len_sum / stream_count, 1))))
cat(sprintf("  Length range: %d-%d\n", stream_min, stream_max))
cat(sprintf("  Time:       %ss\n", num(bl_round(stream_time, 3))))
cat("  Memory:     constant (one read at a time)\n")

# --- K-mer counting on FASTA ---
cat("\n-- K-mer Counting (FASTA, k=6) --\n\n")
fasta_seqs <- read_fasta_simple("data/sequences.fasta")
cat(sprintf("Loaded %d sequences\n", length(fasta_seqs)))

cat("\nSerial k-mer counting:\n")
t0 <- proc.time()
kmer_counts_serial <- sapply(fasta_seqs, count_kmers, k = 6, USE.NAMES = FALSE)
kmer_serial_time <- unname((proc.time() - t0)["elapsed"])
cat(sprintf("  Time: %ss\n", num(bl_round(kmer_serial_time, 3))))
cat(sprintf("  Total k-mers: %d\n", sum(kmer_counts_serial)))

cat("\nParallel k-mer counting:\n")
t0 <- proc.time()
cl <- makeCluster(n_cores)
clusterExport(cl, "count_kmers")
kmer_counts_par <- parSapply(cl, fasta_seqs, count_kmers, k = 6)
stopCluster(cl)
kmer_par_time <- unname((proc.time() - t0)["elapsed"])
cat(sprintf("  Time: %ss\n", num(bl_round(kmer_par_time, 3))))
cat(sprintf("  Total k-mers: %d\n", sum(kmer_counts_par)))
cat(sprintf("  Speedup: %sx\n", num(speedup(kmer_serial_time, kmer_par_time))))

# --- Summary ---
cat("\n", strrep("=", 60), "\n", sep = "")
cat("Summary\n")
cat(strrep("=", 60), "\n\n", sep = "")
results <- data.frame(
  approach = c("Serial", "Parallel", "Streaming"),
  gc_time = bl_round(c(serial_time, parallel_time, stream_time), 3),
  kmer_time = c(bl_round(c(kmer_serial_time, kmer_par_time), 3), 0)
)
print_table(results)
dir.create("results", showWarnings = FALSE)
write.csv(results, "results/benchmark_results.csv", row.names = FALSE)
cat("Saved results/benchmark_results.csv\n\n")
cat(strrep("=", 60), "\n", sep = "")
cat("Day 21 complete!\n")
cat(strrep("=", 60), "\n", sep = "")
