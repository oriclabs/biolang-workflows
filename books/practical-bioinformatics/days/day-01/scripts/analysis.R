# Day 1: What Is Bioinformatics? — R (Biostrings) equivalent
#
# Prints the same lines as analysis.bl, so sequences are shown the way
# BioLang shows them: DNA(...), RNA(...), Protein(...).

suppressPackageStartupMessages(library(Biostrings))

# A float written the way BioLang prints it: the fewest digits that read
# back as the same number, never in e-notation, 1.0 rather than 1, NA as nil
num <- function(x) vapply(x, function(v) {
  if (is.na(v)) return("nil")
  if (is.finite(v) && v == round(v) && abs(v) < 1e15) return(sprintf("%.1f", v))
  for (d in 15:17) if (as.numeric(sprintf("%.*g", d, v)) == v) break
  trimws(formatC(v, digits = d, format = "fg"))
}, "")

# Base counts, GC fraction and length, keyed like BioLang's base_counts()
base_counts <- function(seq) {
  f <- alphabetFrequency(seq)
  gc <- (f[["G"]] + f[["C"]]) / length(seq)
  sprintf("{A: %d, C: %d, G: %d, GC: %s, N: %d, T: %d, total: %d}",
          f[["A"]], f[["C"]], f[["G"]], num(gc),
          f[["N"]], f[["T"]], length(seq))
}

# 1. Sequence basics
seq <- DNAString("ATGCGATCGATCGATCG")
cat(sprintf("Sequence: DNA(%s)\n", as.character(seq)))
cat(sprintf("Length: %d bases\n", length(seq)))
cat("Type: DNA\n")  # class(seq) is "DNAString"

# 2. Central dogma
gene <- DNAString("ATGAAACCCGGGTTTTAA")
cat(sprintf("DNA:     DNA(%s)\n", as.character(gene)))
mrna <- RNAString(gene)
cat(sprintf("RNA:     RNA(%s)\n", as.character(mrna)))
protein <- translate(gene)
# Remove trailing stop
prot_str <- sub("\\*$", "", as.character(protein))
cat(sprintf("Protein: Protein(%s)\n", prot_str))

# 3. Base composition
fragment <- DNAString("ATGCGATCGATCGAATTCGATCG")
cat(sprintf("Base composition: %s\n", base_counts(fragment)))
gc <- letterFrequency(fragment, letters = "GC", as.prob = TRUE)
cat(sprintf("GC content: %s\n", num(gc[[1]])))

# 4. Motif search
target <- DNAString("ATCGATCGAATTCGATCGATCG")
motif <- DNAString("GAATTC")
matches <- matchPattern(motif, target)
positions <- start(matches) - 1  # 0-based to match BioLang
cat(sprintf("EcoRI sites: [%s]\n", paste(positions, collapse = ", ")))

# 5. Complement and reverse complement
seq2 <- DNAString("ATGCGATCGATCG")
comp <- complement(seq2)
revcomp <- reverseComplement(comp)
rna_result <- RNAString(revcomp)
cat(sprintf("Piped result: RNA(%s)\n", as.character(rna_result)))

# 6. Exercises
ex2 <- translate(DNAString("ATGGATCCCTAA"))
cat(sprintf("Ex2: Protein(%s)\n", sub("\\*$", "", as.character(ex2))))
cat(sprintf("Ex3: %s\n", base_counts(DNAString("AAAAATTTTTCCCCCGGGGG"))))
ex4_seq <- DNAString("ATGATGATGATG")
ex4_matches <- matchPattern(DNAString("ATG"), ex4_seq)
cat(sprintf("Ex4: [%s]\n", paste(start(ex4_matches) - 1, collapse = ", ")))
