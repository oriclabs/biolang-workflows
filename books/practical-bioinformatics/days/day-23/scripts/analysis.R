# Day 23: Batch Processing and Automation — R equivalent
#
# Parses a sample sheet, processes all samples with quality filtering,
# tracks errors per sample, aggregates results into per-sample and
# per-group summaries, flags outliers, and writes a batch report.

library(jsonlite)
library(parallel)

# Round half away from zero, as BioLang does (R's round() rounds half to even)
bl_round <- function(x, places) sign(x) * floor(abs(x) * 10^places + 0.5) / 10^places

# A float the way BioLang prints it: 50.0 rather than 50, else the shortest digits
num <- function(x) vapply(x, function(v) {
  if (v == round(v)) return(sprintf("%.1f", v))
  for (d in 15:17) if (as.numeric(sprintf("%.*g", d, v)) == v) break
  sprintf("%.*g", d, v)
}, "")

show_list <- function(x) paste0("[", paste(x, collapse = ", "), "]")

# Print a data frame the way BioLang prints a table
print_table <- function(df) {
  types <- ifelse(vapply(df, is.integer, TRUE), "<int>",
                  ifelse(vapply(df, is.numeric, TRUE), "<dbl>", "<str>"))
  cells <- lapply(df, function(x) if (is.double(x)) num(x) else as.character(x))
  widths <- pmax(nchar(names(df)), nchar(types), vapply(cells, function(x) max(nchar(x)), 0L))
  line <- function(v) sub(" +$", "", paste(sprintf(" %-*s ", widths, v), collapse = "|"))
  cat(sprintf("Table: %d rows x %d cols\n", nrow(df), ncol(df)))
  cat(line(names(df)), "\n", line(types), "\n", sep = "")
  rule <- paste(strrep("-", widths + 2), collapse = "+")
  cat(" ", substr(rule, 2, nchar(rule) - 1), "\n", sep = "")
  for (i in seq_len(nrow(df))) cat(line(vapply(cells, `[`, "", i)), "\n", sep = "")
  cat("\n")
}

load_config <- function(path) {
  fromJSON(path)
}

parse_sample_sheet <- function(path) {
  df <- read.csv(path, stringsAsFactors = FALSE)
  lapply(seq_len(nrow(df)), function(i) {
    list(
      id = df$sample_id[i],
      fastq = df$fastq_file[i],
      tissue = df$tissue[i],
      group = df$sample_type[i]
    )
  })
}

validate_sample_sheet <- function(samples) {
  files <- sapply(samples, `[[`, "fastq")
  files[!file.exists(files)]
}

parse_fastq <- function(path) {
  lines <- readLines(path, warn = FALSE)
  n_reads <- length(lines) %/% 4
  reads <- vector("list", n_reads)
  for (i in seq_len(n_reads)) {
    offset <- (i - 1) * 4
    header <- lines[offset + 1]
    seq <- lines[offset + 2]
    qual_str <- lines[offset + 4]
    quals <- as.integer(charToRaw(qual_str)) - 33L
    reads[[i]] <- list(
      id = substring(header, 2),
      seq = seq,
      qual = quals
    )
  }
  reads
}

gc_content <- function(seq) {
  chars <- strsplit(toupper(seq), "")[[1]]
  gc <- sum(chars %in% c("G", "C"))
  gc / length(chars)
}

process_sample <- function(sample, config) {
  t0 <- proc.time()["elapsed"]
  tryCatch({
    reads <- parse_fastq(sample$fastq)
    total <- length(reads)

    min_qual <- config$min_quality
    min_len <- config$min_length

    filtered <- Filter(function(r) mean(r$qual) >= min_qual, reads)
    passed <- Filter(function(r) nchar(r$seq) >= min_len, filtered)
    pass_count <- length(passed)

    gc_values <- sapply(passed, function(r) gc_content(r$seq))
    lengths <- sapply(passed, function(r) nchar(r$seq))

    elapsed <- as.numeric(proc.time()["elapsed"] - t0)

    list(
      sample_id = sample$id,
      tissue = sample$tissue,
      group = sample$group,
      total_reads = total,
      passed_reads = pass_count,
      pass_rate = if (total > 0) pass_count / total else 0,
      gc_mean = if (length(gc_values) > 0) mean(gc_values) else 0,
      gc_stdev = if (length(gc_values) > 1) sd(gc_values) else 0,
      length_mean = if (length(lengths) > 0) mean(lengths) else 0,
      length_min = if (length(lengths) > 0) min(lengths) else 0,
      length_max = if (length(lengths) > 0) max(lengths) else 0,
      elapsed = elapsed,
      status = "ok",
      error_msg = NA_character_
    )
  }, error = function(e) {
    list(
      sample_id = sample$id,
      tissue = sample$tissue,
      group = sample$group,
      total_reads = 0, passed_reads = 0, pass_rate = 0,
      gc_mean = 0, gc_stdev = 0,
      length_mean = 0, length_min = 0, length_max = 0,
      elapsed = as.numeric(proc.time()["elapsed"] - t0),
      status = "error",
      error_msg = conditionMessage(e)
    )
  })
}

flag_outliers <- function(results, field) {
  ok_results <- Filter(function(r) r$status == "ok", results)
  values <- sapply(ok_results, `[[`, field)
  if (length(values) < 3) return(character(0))
  m <- mean(values)
  s <- sd(values)
  lower <- m - 2 * s
  upper <- m + 2 * s
  flagged <- Filter(function(r) {
    v <- r[[field]]
    v < lower || v > upper
  }, ok_results)
  vapply(flagged, `[[`, "", "sample_id")
}

summarize_by_group <- function(results) {
  ok_results <- Filter(function(r) r$status == "ok", results)
  groups <- unique(sapply(ok_results, `[[`, "group"))
  lapply(sort(groups), function(g) {
    gr <- Filter(function(r) r$group == g, ok_results)
    list(
      group = g,
      n_samples = length(gr),
      mean_pass_rate = bl_round(mean(sapply(gr, `[[`, "pass_rate")), 4),
      mean_gc = bl_round(mean(sapply(gr, `[[`, "gc_mean")), 4),
      mean_reads = mean(sapply(gr, `[[`, "total_reads"))
    )
  })
}

main <- function() {
  config <- load_config("config.json")
  samples <- parse_sample_sheet(config$sample_sheet)

  missing <- validate_sample_sheet(samples)
  if (length(missing) > 0) {
    stop(paste("Missing input files:", paste(missing, collapse = ", ")))
  }

  dir.create(config$output_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(config$log_dir, showWarnings = FALSE, recursive = TRUE)

  cat(sprintf("Batch QC: %d samples (min_quality %d, min_length %d)\n",
              length(samples), config$min_quality, config$min_length))
  t0 <- proc.time()["elapsed"]

  # Samples run in parallel five at a time, so progress can be reported
  # after every fifth sample
  chunk_size <- 5
  n_cores <- min(detectCores(), chunk_size)
  run_chunk <- if (.Platform$OS.type == "windows") {
    cl <- makeCluster(n_cores)
    on.exit(stopCluster(cl))
    clusterExport(cl, c("parse_fastq", "gc_content", "process_sample", "config"),
                  envir = environment())
    function(chunk) parLapply(cl, chunk, function(s) process_sample(s, config))
  } else {
    function(chunk) mclapply(chunk, function(s) process_sample(s, config), mc.cores = n_cores)
  }
  all_results <- list()
  for (chunk in split(samples, ceiling(seq_along(samples) / chunk_size))) {
    for (r in run_chunk(chunk)) {
      all_results <- c(all_results, list(r))
      if (r$status == "error") cat(sprintf("WARN: %s failed: %s\n", r$sample_id, r$error_msg))
    }
    idx <- length(all_results)
    if (idx %% 5 == 0) {
      rate <- idx / max(as.numeric(proc.time()["elapsed"] - t0), 0.001)
      cat(sprintf("[%d/%d] %ds remaining\n", idx, length(samples),
                  as.integer((length(samples) - idx) / rate)))
    }
  }

  total_time <- as.numeric(proc.time()["elapsed"] - t0)

  results <- Filter(function(r) r$status == "ok", all_results)
  error_list <- Filter(function(r) r$status == "error", all_results)
  errors <- lapply(error_list, function(r) {
    list(sample_id = r$sample_id, error = r$error_msg)
  })

  # Per-sample summary
  summary_df <- data.frame(
    sample_id = sapply(results, `[[`, "sample_id"),
    tissue = sapply(results, `[[`, "tissue"),
    group = sapply(results, `[[`, "group"),
    total_reads = sapply(results, `[[`, "total_reads"),
    passed_reads = sapply(results, `[[`, "passed_reads"),
    pass_rate = sapply(results, `[[`, "pass_rate"),
    gc_mean = sapply(results, `[[`, "gc_mean"),
    length_mean = sapply(results, `[[`, "length_mean"),
    stringsAsFactors = FALSE
  )
  cat(sprintf("Batch complete: %d/%d succeeded in %ss\n",
              length(results), length(samples), num(bl_round(total_time, 2))))
  summary_path <- file.path(config$output_dir, "batch_summary.csv")
  write.csv(summary_df, summary_path, row.names = FALSE)
  cat(sprintf("Summary: %s\n", summary_path))

  # Group summary
  group_stats <- summarize_by_group(all_results)
  group_df <- do.call(rbind, lapply(group_stats, as.data.frame))
  group_path <- file.path(config$output_dir, "group_summary.csv")
  write.csv(group_df, group_path, row.names = FALSE)
  cat(sprintf("Groups:  %s\n", group_path))
  print_table(group_df)

  # Outlier detection
  gc_outliers <- flag_outliers(all_results, "gc_mean")
  rate_outliers <- flag_outliers(all_results, "pass_rate")
  cat(sprintf("GC outliers (beyond 2 SD): %s\n", show_list(gc_outliers)))
  cat(sprintf("Pass-rate outliers (beyond 2 SD): %s\n", show_list(rate_outliers)))

  log_path <- file.path(config$log_dir, "batch.log")
  log_lines <- c(sprintf("Batch completed at: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
                 sprintf("Total time: %s seconds", total_time),
                 sprintf("Succeeded: %d", length(results)),
                 sprintf("Failed: %d", length(errors)), "")
  if (length(errors) > 0) {
    log_lines <- c(log_lines, "Failed samples:",
                   vapply(errors, function(e) sprintf("  %s: %s", e$sample_id, e$error), ""))
  }
  writeLines(log_lines, log_path)
  cat(sprintf("Log:     %s\n", log_path))

  # Batch report
  report <- list(
    timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    total_samples = length(samples),
    succeeded = length(results),
    failed = length(errors),
    total_time = total_time,
    gc_outliers = gc_outliers,
    rate_outliers = rate_outliers,
    errors = errors
  )
  report_path <- file.path(config$log_dir, "batch_report.json")
  writeLines(toJSON(report, auto_unbox = TRUE, pretty = TRUE), report_path)

  cat(sprintf("Report:  %s\n", report_path))
}

main()
