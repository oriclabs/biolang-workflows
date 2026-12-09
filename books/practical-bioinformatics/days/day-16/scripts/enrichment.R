#!/usr/bin/env Rscript
# Day 16: Pathway and Enrichment Analysis — R equivalent
#
# Base R only. clusterProfiler's enricher() and GSEA() do the same two
# analyses, but enricher() takes its background from the universe given
# (BioLang uses a 20,000-gene genome) and GSEA() draws its own random
# permutations, so its NES and p-values move with the seed. ORA here is the
# same hypergeometric test with BH FDR; GSEA uses BioLang's generator and
# seed, so the NES matches BioLang's to the last digit.
#
# Data: run init.bl first to generate data/ files.

# A float written the way BioLang prints it: the fewest digits that read
# back as the same number, never in e-notation, 1.0 rather than 1
num <- function(x) vapply(x, function(v) {
  if (is.finite(v) && v == round(v) && abs(v) < 1e15) return(sprintf("%.1f", v))
  for (d in 15:17) if (as.numeric(sprintf("%.*g", d, v)) == v) break
  trimws(formatC(v, digits = d, format = "fg"))
}, "")

show_list <- function(x) paste0("[", paste(x, collapse = ", "), "]")

# Print a data frame the way BioLang prints a table
print_table <- function(df) {
  df <- as.data.frame(df)
  tag <- function(x) if (is.integer(x)) "<int>" else if (is.numeric(x)) "<dbl>" else "<str>"
  show <- function(x) if (is.double(x)) num(x) else as.character(x)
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

# Round half away from zero, as BioLang does (R's round() rounds half to even)
bl_round <- function(x, places) sign(x) * floor(abs(x) * 10^places + 0.5) / 10^places

# Sums added left to right, as BioLang adds them (sum() and cumsum() carry
# extra precision, which can move the last bit)
plain_sum <- function(x) Reduce(`+`, x)
plain_cumsum <- function(x) Reduce(`+`, x, accumulate = TRUE)

# xorshift64, BioLang's permutation generator, on four 16-bit limbs (lowest
# first): base R has no unsigned 64-bit integers
shl <- function(h, s) {
  if (s >= 16) { h <- c(0L, h[1:3]); s <- s - 16 }
  bitwOr(bitwAnd(bitwShiftL(h, s), 65535L), bitwShiftR(c(0L, h[1:3]), 16L - s))
}
shr <- function(h, s) bitwOr(bitwShiftR(h, s), bitwAnd(bitwShiftL(c(h[2:4], 0L), 16L - s), 65535L))
xorshift <- function(h) {
  h <- bitwXor(h, shl(h, 13))
  h <- bitwXor(h, shr(h, 7))
  bitwXor(h, shl(h, 17))
}
limbs_mod <- function(h, m) { r <- 0; for (k in 4:1) r <- (r * 65536 + h[k]) %% m; r }

# Running-sum ES (weight 1) and the rank where the sum is furthest from 0
enrichment_score <- function(genes, scores, members) {
  hit <- genes %in% members
  n_hit <- plain_sum(abs(scores[hit]))
  n_miss <- length(genes) - sum(hit)
  if (n_hit == 0 || n_miss == 0) return(c(0, 1))
  running <- plain_cumsum(ifelse(hit, abs(scores) / n_hit, -1 / n_miss))
  peak <- which.max(abs(running))
  c(running[peak], peak)
}

gsea <- function(ranked, gene_sets, n_perms = 1000) {
  o <- order(-ranked$score, method = "radix")  # stable, highest score first
  genes <- ranked$gene[o]
  scores <- ranked$score[o]
  h <- c(0x7C15L, 0x7F4AL, 0x79B9L, 0x9E37L)  # seed 0x9E3779B97F4A7C15
  rows <- lapply(sort(names(gene_sets), method = "radix"), function(name) {
    members <- gene_sets[[name]]
    obs <- enrichment_score(genes, scores, members)
    es <- obs[1]
    # Null: shuffle the scores over the genes (carried on from the last
    # shuffle), re-rank, and score the set again
    pg <- genes
    ps <- scores
    null <- numeric(n_perms)
    for (p in seq_len(n_perms)) {
      for (i in (length(ps) - 1):1) {
        h <<- xorshift(h)
        j <- limbs_mod(h, i + 1)
        tmp <- ps[i + 1]; ps[i + 1] <- ps[j + 1]; ps[j + 1] <- tmp
      }
      o <- order(-ps, method = "radix")
      pg <- pg[o]
      ps <- ps[o]
      null[p] <- enrichment_score(pg, ps, members)[1]
    }
    # NES: ES over the mean null score of the same sign (Subramanian 2005)
    same <- if (es >= 0) null[null >= 0] else null[null < 0]
    nes <- if (length(same)) es / abs(plain_sum(same) / length(same)) else 0
    extreme <- if (es >= 0) sum(null >= es) else sum(null <= es)
    k <- seq_along(genes)
    leading <- genes[genes %in% members & (if (es >= 0) k <= obs[2] else k > obs[2])]
    data.frame(term = name, es = es, nes = nes,
               p_value = (extreme + 1) / (n_perms + 1),  # Phipson & Smyth: never 0
               leading_edge = paste(leading, collapse = ","))
  })
  out <- do.call(rbind, rows)
  out$fdr <- p.adjust(out$p_value, method = "BH")
  out <- out[order(-abs(out$nes), method = "radix"),
             c("term", "es", "nes", "p_value", "fdr", "leading_edge")]
  rownames(out) <- NULL
  out
}

half_up <- function(x) floor(x + 0.5)

bar_chart <- function(labels, counts) {
  w <- max(nchar(labels))
  for (i in seq_along(labels)) {
    bar <- strrep("\u2588", half_up(counts[i] / max(counts) * 40))
    cat(sprintf("  %*s |%s %d\n", w, labels[i], bar, counts[i]))
  }
}

# ── Step 1: Load Gene Sets (GMT) ───────────────────────────────────────

cat("=== Step 1: Load Gene Sets ===\n\n")

gmt_lines <- strsplit(readLines("data/hallmark.gmt", warn = FALSE), "\t")
gmt_lines <- gmt_lines[lengths(gmt_lines) >= 3]
gene_sets <- lapply(gmt_lines, function(f) { g <- f[-(1:2)]; g[g != ""] })
names(gene_sets) <- vapply(gmt_lines, `[`, "", 1)
cat(sprintf("Gene sets loaded: %d\n", length(gene_sets)))
dna_repair <- gene_sets[["HALLMARK_DNA_REPAIR"]]
cat(sprintf("DNA repair genes: %d\n", length(dna_repair)))
cat(sprintf("First 5: %s\n", show_list(head(dna_repair, 5))))

# ── Step 2: Over-Representation Analysis (ORA) ────────────────────────

cat("\n=== Step 2: Over-Representation Analysis ===\n\n")

de <- read.csv("data/de_results.csv")
cat(sprintf("Total genes in DE results: %d\n", nrow(de)))

sig_genes <- de$gene[de$padj < 0.05 & abs(de$log2fc) > 1.0]
cat(sprintf("Significant DE genes (|log2FC| > 1, padj < 0.05): %d\n", length(sig_genes)))
cat(sprintf("Genes: %s\n", show_list(sig_genes)))

bg_size <- 20000
ora <- do.call(rbind, lapply(names(gene_sets), function(name) {
  set_genes <- gene_sets[[name]]
  overlap <- set_genes[set_genes %in% sig_genes]
  k <- length(overlap)
  # P(X >= k) for k of the query genes falling in the set
  p <- if (k > 0) phyper(k - 1, length(set_genes), bg_size - length(set_genes),
                         length(sig_genes), lower.tail = FALSE) else 1
  data.frame(term = name, overlap = k, p_value = p, genes = paste(overlap, collapse = ","))
}))
ora <- ora[order(ora$p_value, method = "radix"), ]
ora$fdr <- p.adjust(ora$p_value, method = "BH")
ora <- ora[, c("term", "overlap", "p_value", "fdr", "genes")]
cat(sprintf("\nORA results (%d terms tested):\n", nrow(ora)))

ora_sig <- ora[ora$fdr < 0.05, ]
ora_sig <- ora_sig[order(ora_sig$fdr, method = "radix"), ]
cat(sprintf("Significant terms (FDR < 0.05): %d\n", nrow(ora_sig)))
shown <- ora_sig
shown$p_value <- sprintf("%.2e", shown$p_value)
shown$fdr <- sprintf("%.2e", shown$fdr)
print_table(shown)

# ── Step 3: GSEA ──────────────────────────────────────────────────────

cat("\n=== Step 3: Gene Set Enrichment Analysis ===\n\n")

ranked <- read.csv("data/ranked_genes.csv")
cat(sprintf("Ranked genes loaded: %d\n", nrow(ranked)))
cat("Top 5 genes:\n")
print_table(head(ranked, 5))

gsea_results <- gsea(ranked, gene_sets)
cat(sprintf("\nGSEA results (%d terms tested):\n", nrow(gsea_results)))
gsea_sig <- gsea_results[gsea_results$fdr < 0.25, ]
cat(sprintf("Significant terms (FDR < 0.25): %d\n", nrow(gsea_sig)))
shown <- gsea_sig[, c("term", "es", "nes", "p_value", "fdr")]
for (column in c("es", "nes")) shown[[column]] <- bl_round(shown[[column]], 3)
for (column in c("p_value", "fdr")) shown[[column]] <- bl_round(shown[[column]], 4)
print_table(shown)
cat("Leading edge (the genes that drive each score):\n")
for (i in seq_len(nrow(gsea_sig))) {
  cat(sprintf("  %s: %s\n", gsea_sig$term[i], gsea_sig$leading_edge[i]))
}

# ── Step 4: Comparison ────────────────────────────────────────────────

cat("\n=== Step 4: Comparison ===\n\n")

ora_terms <- ora_sig$term
gsea_terms <- gsea_sig$term
cat(sprintf("ORA significant: %s\n", show_list(ora_terms)))
cat(sprintf("GSEA significant: %s\n", show_list(gsea_terms)))
cat(sprintf("Only ORA: %s\n", show_list(setdiff(ora_terms, gsea_terms))))
cat(sprintf("Only GSEA: %s\n", show_list(setdiff(gsea_terms, ora_terms))))

# ── Step 5: Visualization ─────────────────────────────────────────────

cat("\n=== Step 5: Visualization ===\n\n")

cat("Top enriched terms (ORA), by overlap:\n")
bar_chart(ora_sig$term, ora_sig$overlap)

# ── Step 6: Export ────────────────────────────────────────────────────

cat("\n=== Step 6: Export ===\n\n")

write.csv(ora_sig, "results/ora_results.csv", row.names = FALSE)
write.csv(gsea_sig, "results/gsea_results.csv", row.names = FALSE)
cat("Saved results/ora_results.csv\n")
cat("Saved results/gsea_results.csv\n")

cat("\n=== Analysis complete ===\n")
