# Day 11: Sequence Comparison — R equivalent
# Uses Biostrings for sequence operations
# Prints the same lines as analysis.bl, so sequences are shown as DNA(...)

suppressPackageStartupMessages(library(Biostrings))

# A float written the way BioLang prints it: the fewest digits that read
# back as the same number, never in e-notation, 1.0 rather than 1, NA as nil
num <- function(x) vapply(x, function(v) {
  if (is.na(v)) return("nil")
  if (is.finite(v) && v == round(v) && abs(v) < 1e15) return(sprintf("%.1f", v))
  for (d in 15:17) if (as.numeric(sprintf("%.*g", d, v)) == v) break
  trimws(formatC(v, digits = d, format = "fg"))
}, "")

# Print a data frame the way BioLang prints a table
print_table <- function(df) {
  df <- as.data.frame(df)
  tag <- function(x) {
    if (is.logical(x)) "<bool>" else if (is.integer(x)) "<int>"
    else if (is.numeric(x)) "<dbl>" else "<str>"
  }
  show <- function(x) {
    if (is.logical(x)) tolower(x) else if (is.double(x)) num(x) else as.character(x)
  }
  header <- names(df)
  types <- vapply(df, tag, "")
  cells <- lapply(df, show)
  widths <- pmax(nchar(header), nchar(types), vapply(cells, function(x) max(0L, nchar(x)), 0L))
  line <- function(v) sub(" +$", "", paste(sprintf(" %-*s ", widths, v), collapse = "|"))
  cat(sprintf("Table: %d rows x %d cols\n", nrow(df), ncol(df)))
  cat(line(header), "\n", line(types), "\n", sep = "")
  rule <- paste(strrep("-", widths + 2), collapse = "+")
  cat(" ", substr(rule, 2, nchar(rule) - 1), "\n", sep = "")
  for (i in seq_len(nrow(df))) cat(line(vapply(cells, `[`, "", i)), "\n", sep = "")
  cat("\n")
}

# A vector written as BioLang prints a list: [a, b]
show_list <- function(x) sprintf("[%s]", paste(x, collapse = ", "))

# ── Step 1: Base Composition Analysis ─────────────────────────────────

cat("=== Base Composition Analysis ===\n")

seqs <- list(
  list(name = "E. coli",  seq = "GCGCATCGATCGATCGCG"),
  list(name = "Human",    seq = "ATATCGATCGATATATAT"),
  list(name = "Thermus",  seq = "GCGCGCGCGCGCGCGCGC")
)

for (s in seqs) {
  dna <- DNAString(s$seq)
  freq <- alphabetFrequency(dna)
  gc <- num(round((freq[["G"]] + freq[["C"]]) / nchar(s$seq) * 100, 1))
  cat(sprintf("%s: GC=%s%%, A=%d, T=%d, G=%d, C=%d\n",
              s$name, gc, freq["A"], freq["T"], freq["G"], freq["C"]))
}
cat("\n")

# ── Step 2: K-mer Extraction ──────────────────────────────────────────

cat("=== K-mer Analysis ===\n")

seq_str <- "ATCGATCGATCG"
k <- 3
kmers_list <- sapply(1:(nchar(seq_str) - k + 1), function(i) substr(seq_str, i, i + k - 1))
cat(sprintf("Sequence: DNA(%s)\n", seq_str))
cat(sprintf("3-mers: %s\n", show_list(kmers_list)))
cat("\n")

# K-mer frequency
# Canonical k-mers, as BioLang's kmer_count() counts them: a k-mer and its
# reverse complement are one stretch of double-stranded DNA, counted together
# under whichever of the two sorts first
rc <- as.character(reverseComplement(DNAStringSet(kmers_list)))
canonical <- ifelse(kmers_list < rc, kmers_list, rc)
freq_table <- table(canonical)
freq_table <- freq_table[order(-freq_table, names(freq_table))]
cat("3-mer frequencies: ")
print_table(data.frame(kmer = names(freq_table), count = as.integer(freq_table)))
cat("\n")

# ── Step 3: Alignment-Free Similarity ─────────────────────────────────

cat("=== K-mer Similarity (Jaccard) ===\n")

seq1 <- "ATCGATCGATCGATCG"
seq2 <- "ATCGATCGTTTTGATCG"
k <- 5

get_kmers <- function(s, k) {
  sapply(1:(nchar(s) - k + 1), function(i) substr(s, i, i + k - 1))
}

k1 <- unique(get_kmers(seq1, k))
k2 <- unique(get_kmers(seq2, k))

shared <- intersect(k1, k2)
total <- union(k1, k2)
jaccard <- length(shared) / length(total)

cat(sprintf("Seq1: DNA(%s)\n", seq1))
cat(sprintf("Seq2: DNA(%s)\n", seq2))
cat(sprintf("Shared 5-mers: %d\n", length(shared)))
cat(sprintf("Total unique 5-mers: %d\n", length(total)))
cat(sprintf("K-mer similarity: %s%%\n", round(jaccard * 100, 1)))
cat("\n")

# ── Step 4: Motif Finding ─────────────────────────────────────────────

cat("=== Motif Finding ===\n")

motif_seq <- DNAString("ATGATCGATGATCGATGATCG")
atg_matches <- matchPattern("ATG", motif_seq)
# start() is 1-based; BioLang positions are 0-based
cat(sprintf("Sequence: DNA(%s)\n", as.character(motif_seq)))
cat(sprintf("ATG positions: %s\n", show_list(start(atg_matches) - 1)))

re_seq <- DNAString("ATCGGAATTCGATCGGGATCCATCG")
ecori <- matchPattern("GAATTC", re_seq)
bamhi <- matchPattern("GGATCC", re_seq)
cat(sprintf("Restriction site sequence: DNA(%s)\n", as.character(re_seq)))
cat(sprintf("EcoRI sites: %s\n", show_list(start(ecori) - 1)))
cat(sprintf("BamHI sites: %s\n", show_list(start(bamhi) - 1)))
cat("\n")

# ── Step 5: Reverse Complement ────────────────────────────────────────

cat("=== Reverse Complement ===\n")

forward <- DNAString("ATGCGATCGATCG")
revcomp <- reverseComplement(forward)
cat(sprintf("Forward:  5'-DNA(%s)-3'\n", as.character(forward)))
cat(sprintf("RevComp:  5'-DNA(%s)-3'\n", as.character(revcomp)))

strand_seq <- DNAString("ATCGGAATTCGATCG")
fwd_hits <- matchPattern("GAATTC", strand_seq)
rev_hits <- matchPattern("GAATTC", reverseComplement(strand_seq))
cat(sprintf("Forward strand GAATTC hits: %s\n", show_list(start(fwd_hits) - 1)))
cat(sprintf("Reverse strand GAATTC hits: %s\n", show_list(start(rev_hits) - 1)))
cat("\n")

# ── Step 6: Codon Analysis ────────────────────────────────────────────

cat("=== Codon Usage ===\n")

codon_usage <- function(seq_str) {
  codons <- sapply(seq(1, nchar(seq_str) - 2, by = 3), function(i) substr(seq_str, i, i + 2))
  usage <- table(codons)  # sorted alphabetically, as BioLang's codon_usage() lists them
  sprintf("{%s}", paste(names(usage), usage, sep = ": ", collapse = ", "))
}

human_gene <- "ATGGCTGCTTCTGATAAATGA"
ecoli_gene <- "ATGGCAGCGAGCGATAAATGA"
cat(sprintf("Human codons: %s\n", codon_usage(human_gene)))
cat(sprintf("E. coli codons: %s\n", codon_usage(ecoli_gene)))
cat("\n")

# ── Step 7: Similarity Matrix ─────────────────────────────────────────

cat("=== Pairwise Similarity Matrix ===\n")

sequences <- list(
  list(name = "seq1", seq = "ATCGATCGATCGATCG"),
  list(name = "seq2", seq = "ATCGATCGTTTTGATCG"),
  list(name = "seq3", seq = "GCGCGCGCGCGCGCGC")
)

k <- 5
results <- data.frame(seq1 = character(), seq2 = character(), similarity = numeric(),
                       stringsAsFactors = FALSE)

for (s1 in sequences) {
  for (s2 in sequences) {
    k1 <- unique(get_kmers(s1$seq, k))
    k2 <- unique(get_kmers(s2$seq, k))
    shared <- length(intersect(k1, k2))
    total <- length(union(k1, k2))
    sim <- ifelse(total > 0, round(shared / total, 3), 0.0)
    results <- rbind(results, data.frame(seq1 = s1$name, seq2 = s2$name,
                                          similarity = sim, stringsAsFactors = FALSE))
  }
}
print_table(results)
cat("\n")

# ── Step 8: Dotplot ───────────────────────────────────────────────────

cat("=== Dotplot ===\n")

# (i, j) for every window of s1 and s2 that agree in >= threshold bases
dotplot_matches <- function(s1, s2, window = 3, threshold = 3) {
  w1 <- get_kmers(s1, window)
  w2 <- get_kmers(s2, window)
  agree <- outer(w1, w2, Vectorize(function(a, b)
    sum(strsplit(a, "")[[1]] == strsplit(b, "")[[1]])))
  which(agree >= threshold, arr.ind = TRUE)  # rows: windows of s1, cols: of s2
}

dot_seq1 <- "ATCGATCGATCG"
dot_seq2 <- "ATCGTTGATCG"
window <- 3
matches <- dotplot_matches(dot_seq1, dot_seq2, window)

# Text dotplot: one row per window of seq2, one column per window of seq1
grid <- matrix("\u00b7", nrow = nchar(dot_seq2) - window + 1, ncol = nchar(dot_seq1) - window + 1)
grid[cbind(matches[, 2], matches[, 1])] <- "\u25cf"
cat("  Dotplot\n")
cat(sprintf("  seq1: %d bp  seq2: %d bp  window=%d\n", nchar(dot_seq1), nchar(dot_seq2), window))
for (r in seq_len(nrow(grid))) cat("  ", paste(grid[r, ], collapse = ""), "\n", sep = "")

# The same plot as SVG, one dot per match
cell <- 20
svg <- c(sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d">',
                 ncol(grid) * cell, nrow(grid) * cell),
         sprintf('<circle cx="%g" cy="%g" r="%g"/>', (matches[, 1] - 0.5) * cell,
                 (matches[, 2] - 0.5) * cell, cell / 3),
         "</svg>")
writeLines(svg, "dotplot.svg")
cat("Dotplot also written to dotplot.svg\n")
cat("\n")

cat("=== Analysis Complete ===\n")
