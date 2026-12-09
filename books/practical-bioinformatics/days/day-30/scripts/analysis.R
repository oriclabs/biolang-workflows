suppressPackageStartupMessages({
  library(ggplot2)
  library(ape)
})

# Round half away from zero, as BioLang does (R's round() rounds half to even)
bl_round <- function(x, places) sign(x) * floor(abs(x) * 10^places + 0.5) / 10^places

# Means added left to right, as BioLang adds them (mean() carries extra
# precision, which can move a value that sits on a rounding edge)
plain_mean <- function(x) Reduce(`+`, x) / length(x)

# A float the way BioLang prints it: 1.0 rather than 1, else the shortest digits
num <- function(x) vapply(x, function(v) {
  if (v == round(v)) return(sprintf("%.1f", v))
  for (d in 15:17) if (as.numeric(sprintf("%.*g", d, v)) == v) break
  sprintf("%.*g", d, v)
}, "")

save_svg <- function(plot, path, width = 7, height = 5) {
  svg(path, width = width, height = height)
  if (is.function(plot)) plot() else print(plot)
  invisible(dev.off())
}

# A dot wherever a window of seq_a matches a window of seq_b exactly
dotplot_svg <- function(seq_a, seq_b, path, window = 3) {
  wa <- get_kmers(seq_a, window)
  wb <- get_kmers(seq_b, window)
  hits <- which(outer(wa, wb, `==`), arr.ind = TRUE)
  p <- ggplot(data.frame(x = hits[, 1], y = hits[, 2]), aes(x, y)) +
    geom_point(size = 0.3) +
    scale_y_reverse() +
    labs(x = "Human", y = "Ortholog") +
    theme_minimal()
  save_svg(p, path, width = 6, height = 6)
}

read_fasta <- function(path) {
  lines <- readLines(path, warn = FALSE)
  ids <- c()
  seqs <- c()
  current_id <- NULL
  current_seq <- c()
  for (line in lines) {
    if (startsWith(line, ">")) {
      if (!is.null(current_id)) {
        ids <- c(ids, current_id)
        seqs <- c(seqs, paste0(current_seq, collapse = ""))
      }
      current_id <- strsplit(sub("^>", "", line), " ")[[1]][1]
      current_seq <- c()
    } else {
      current_seq <- c(current_seq, line)
    }
  }
  if (!is.null(current_id)) {
    ids <- c(ids, current_id)
    seqs <- c(seqs, paste0(current_seq, collapse = ""))
  }
  data.frame(id = ids, sequence = seqs, stringsAsFactors = FALSE)
}

get_kmers <- function(seq, k) {
  n <- nchar(seq) - k + 1
  if (n <= 0) return(character(0))
  sapply(1:n, function(i) substr(seq, i, i + k - 1))
}

kmer_similarity <- function(seq_a, seq_b, k) {
  ka <- unique(get_kmers(seq_a, k))
  kb <- unique(get_kmers(seq_b, k))
  shared <- length(intersect(ka, kb))
  total <- length(union(ka, kb))
  if (total == 0) return(0)
  bl_round(shared / total, 4)
}

kmer_distance <- function(seq_a, seq_b, k) {
  bl_round(1.0 - kmer_similarity(seq_a, seq_b, k), 4)
}

window_identity <- function(sequences, window_size) {
  ref_seq <- sequences[1]
  ref_len <- nchar(ref_seq)
  n_seqs <- length(sequences)
  ref_chars <- strsplit(ref_seq, "")[[1]]

  results <- data.frame(position = integer(0), conservation = numeric(0))
  for (start in 0:(ref_len - window_size)) {
    end_pos <- start + window_size
    match_scores <- numeric(end_pos - start)
    for (p_idx in seq_len(end_pos - start)) {
      pos <- start + p_idx
      ref_char <- ref_chars[pos]
      match_count <- 0
      for (si in 2:n_seqs) {
        other_chars <- strsplit(sequences[si], "")[[1]]
        if (pos <= length(other_chars) && other_chars[pos] == ref_char) {
          match_count <- match_count + 1
        }
      }
      match_scores[p_idx] <- match_count / (n_seqs - 1)
    }
    results <- rbind(results, data.frame(
      position = start + window_size %/% 2,
      conservation = bl_round(plain_mean(match_scores), 4)
    ))
  }
  results
}

domain_divergence <- function(sequences, species_info, orthologs, d_start, d_end) {
  ref_chars <- strsplit(sequences[1], "")[[1]]
  results <- data.frame(
    species = character(0),
    divergence_mya = numeric(0),
    sub_rate = numeric(0),
    stringsAsFactors = FALSE
  )
  for (i in 2:length(sequences)) {
    other_chars <- strsplit(sequences[i], "")[[1]]
    end_val <- min(d_end, length(ref_chars), length(other_chars))
    positions <- (d_start + 1):end_val
    mismatches <- sum(ref_chars[positions] != other_chars[positions])
    total <- length(positions)
    info <- species_info[species_info$seq_id == orthologs$id[i], ]
    results <- rbind(results, data.frame(
      species = info$common_name[1],
      divergence_mya = as.numeric(info$divergence_mya[1]),
      sub_rate = bl_round(mismatches / total, 4),
      stringsAsFactors = FALSE
    ))
  }
  results
}

dir.create("data/output", recursive = TRUE, showWarnings = FALSE)

read_tsv <- function(path) read.delim(text = readLines(path, warn = FALSE), stringsAsFactors = FALSE)
orthologs <- read_fasta("data/orthologs.fasta")
species_info <- read_tsv("data/species_info.tsv")
domain_annotations <- read_tsv("data/domain_annotations.tsv")

species_names <- unname(sapply(orthologs$id, function(sid) {
  species_info$common_name[species_info$seq_id == sid][1]
}))
sequences <- orthologs$sequence
n <- length(sequences)

seq_summary <- data.frame(
  species = species_names,
  length_aa = nchar(sequences),
  divergence_mya = unname(sapply(orthologs$id, function(sid) {
    species_info$divergence_mya[species_info$seq_id == sid][1]
  }))
)
write.table(seq_summary, "data/output/sequence_summary.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

human_protein <- sequences[1]
sim_table <- data.frame(
  species = species_names,
  kmer3_sim = unname(sapply(sequences, function(s) kmer_similarity(human_protein, s, 3))),
  kmer5_sim = unname(sapply(sequences, function(s) kmer_similarity(human_protein, s, 5)))
)
sim_table <- sim_table[order(-sim_table$kmer5_sim, method = "radix"), ]  # stable
write.table(sim_table, "data/output/similarity_table.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

dotplot_svg(sequences[1], sequences[2], "data/output/dotplot_human_mouse.svg")
dotplot_svg(sequences[1], sequences[8], "data/output/dotplot_human_fly.svg")

dist_matrix <- matrix(0, n, n)
for (i in 1:n) {
  for (j in 1:n) {
    dist_matrix[i, j] <- kmer_distance(sequences[i], sequences[j], 4)
  }
}
dist_df <- as.data.frame(dist_matrix)
colnames(dist_df) <- gsub(" ", "_", species_names)
dist_df <- cbind(species = species_names, dist_df)
write.table(dist_df, "data/output/distance_matrix.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

tree <- read.tree(text = paste0("((Human:0.05,Mouse:0.06,Rat:0.06,Dog:0.08):0.04,",
                                "(Chicken:0.16,(Frog:0.20,Zebrafish:0.23):0.05):0.08,Fruit_fly:0.40);"))
save_svg(function() { plot(tree); title("TP53 family") }, "data/output/phylo_tree.svg")

domain_regions <- list(
  list(name = "N-terminal_TAD", start = 0, end = 60),
  list(name = "Proline-rich", start = 60, end = 95),
  list(name = "DNA-binding", start = 95, end = 250)
)

vert_mask <- !grepl("fly|worm|yeast", orthologs$id)
vertebrate_seqs <- sequences[vert_mask]

conservation <- window_identity(vertebrate_seqs, 10)
p <- ggplot(conservation, aes(x = position, y = conservation)) +
  geom_line() +
  labs(title = "TP53 conservation profile") +
  theme_minimal()
save_svg(p, "data/output/conservation_profile.svg", width = 10, height = 4)

domain_cons <- do.call(rbind, lapply(domain_regions, function(d) {
  region <- conservation[conservation$position >= d$start & conservation$position < d$end, ]
  data.frame(
    domain = d$name,
    start = d$start,
    end_pos = d$end,
    mean_conservation = bl_round(plain_mean(region$conservation), 4)
  )
}))
write.table(domain_cons, "data/output/domain_conservation.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

arch_table <- do.call(rbind, lapply(seq_len(nrow(species_info)), function(i) {
  sp <- species_info[i, ]
  domains <- domain_annotations[domain_annotations$seq_id == sp$seq_id, ]
  data.frame(
    species = sp$common_name,
    n_domains = nrow(domains),
    domains = paste(domains$domain_name, collapse = ", "),
    seq_length = nchar(sequences[orthologs$id == sp$seq_id])
  )
}))
write.table(arch_table, "data/output/domain_architecture.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

dbd <- domain_divergence(sequences, species_info, orthologs, 95, 250)
tad <- domain_divergence(sequences, species_info, orthologs, 0, 60)

evo_rates <- data.frame(
  species = dbd$species,
  divergence_mya = dbd$divergence_mya,
  dbd_rate = dbd$sub_rate,
  tad_rate = tad$sub_rate,
  ratio = bl_round(tad$sub_rate / (dbd$sub_rate + 0.001), 2)
)
write.table(evo_rates, "data/output/evolutionary_rates.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
for (rate in c("dbd_rate", "tad_rate")) {
  title <- if (rate == "dbd_rate") "DNA-binding domain evolutionary rate" else
    "Transactivation domain evolutionary rate"
  p <- ggplot(evo_rates, aes(x = divergence_mya, y = .data[[rate]])) +
    geom_point() +
    labs(title = title) +
    theme_minimal()
  save_svg(p, sprintf("data/output/rate_%s.svg", substr(rate, 1, 3)), width = 6, height = 4)
}

domain_score <- function(name) num(domain_cons$mean_conservation[domain_cons$domain == name])

summary_lines <- c(
  "=== Multi-Species TP53 Gene Family Analysis ===",
  "",
  paste0("Species analyzed: ", n),
  paste0("Vertebrate orthologs: ", length(vertebrate_seqs)),
  "",
  "Sequence lengths (aa):",
  paste0("  Min: ", min(seq_summary$length_aa)),
  paste0("  Max: ", max(seq_summary$length_aa)),
  paste0("  Mean: ", num(bl_round(plain_mean(seq_summary$length_aa), 1))),
  "",
  "K-mer similarity to human (5-mer Jaccard):",
  sprintf("  %s: %s", sim_table$species, num(sim_table$kmer5_sim)),
  "",
  "Domain conservation (vertebrates, window = 10):",
  paste0("  N-terminal TAD: ", domain_score("N-terminal_TAD")),
  paste0("  Proline-rich: ", domain_score("Proline-rich")),
  paste0("  DNA-binding domain (to residue 250): ", domain_score("DNA-binding")),
  "",
  "Substitution rate vs human (DBD / TAD, ratio TAD:DBD):",
  sprintf("  %s: %s / %s, ratio %s", evo_rates$species, num(evo_rates$dbd_rate),
          num(evo_rates$tad_rate), num(evo_rates$ratio)),
  paste0("Mean ratio: ", num(bl_round(plain_mean(evo_rates$ratio), 2))),
  "  (>1.0 means TAD evolves faster than DBD)",
  "",
  "Output files:",
  "  data/output/sequence_summary.tsv",
  "  data/output/similarity_table.tsv",
  "  data/output/distance_matrix.tsv",
  "  data/output/domain_conservation.tsv",
  "  data/output/domain_architecture.tsv",
  "  data/output/evolutionary_rates.tsv",
  "  data/output/dotplot_human_mouse.svg",
  "  data/output/dotplot_human_fly.svg",
  "  data/output/conservation_profile.svg",
  "  data/output/phylo_tree.svg",
  "  data/output/rate_dbd.svg",
  "  data/output/rate_tad.svg",
  "  data/output/summary.txt"
)

writeLines(summary_lines, "data/output/summary.txt")
cat(summary_lines, sep = "\n")
