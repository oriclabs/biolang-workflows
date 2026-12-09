#!/usr/bin/env python3
"""Day 16: Pathway and Enrichment Analysis — Python equivalent.

Requires: pip install pandas scipy statsmodels
Data: run init.bl first to generate data/ files.

ORA is a hypergeometric test with Benjamini-Hochberg FDR. GSEA is written out
here rather than called from gseapy: gseapy.prerank gives the same enrichment
scores and leading edges, but its NES and p-values come from its own random
permutations. The permutations below use BioLang's generator and seed, so the
NES matches BioLang's to the last digit; any other seed moves it by about 0.02.
"""

from decimal import Decimal

import pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests


def fmt(value):
    """A value written the way BioLang prints it: 1.0 not 1, lists without quotes."""
    if isinstance(value, float):
        if value == int(value) and abs(value) < 1e16:
            return f"{value:.1f}"
        text = repr(value)
        return format(Decimal(text), "f") if "e" in text else text
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(fmt(v) for v in value) + "]"
    return str(value)


def print_table(df):
    """Print a DataFrame the way BioLang prints a table."""
    def tag(values):
        if all(isinstance(v, int) for v in values):
            return "<int>"
        if all(isinstance(v, (int, float)) for v in values):
            return "<dbl>"
        return "<str>"
    columns = [str(c) for c in df.columns]
    values = [df[c].tolist() for c in df.columns]
    types = [tag(v) for v in values]
    rows = [[fmt(v) for v in row] for row in zip(*values)]
    widths = [max(len(h), len(t), *(len(r[i]) for r in rows))
              for i, (h, t) in enumerate(zip(columns, types))]

    def line(cells):
        return "|".join(f" {c:<{w}} " for c, w in zip(cells, widths)).rstrip()

    print(f"Table: {len(rows)} rows x {len(columns)} cols")
    print(line(columns))
    print(line(types))
    print(" " + "+".join("-" * (w + 2) for w in widths)[1:-1])
    for row in rows:
        print(line(row))
    print()


def bl_round(x, places):
    """Round half away from zero, as BioLang does (Python rounds half to even)."""
    scaled = x * 10 ** places
    whole = int(abs(scaled) + 0.5)
    return (whole if scaled >= 0 else -whole) / 10 ** places


def enrichment_score(ranked, gene_set):
    """Running-sum ES (weight 1) and the rank where the sum is furthest from 0."""
    n_hit = sum(abs(s) for g, s in ranked if g in gene_set)
    n_miss = len(ranked) - sum(1 for g, _ in ranked if g in gene_set)
    if n_hit == 0 or n_miss == 0:
        return 0.0, 0
    running, best, peak = 0.0, 0.0, 0
    for index, (gene, score) in enumerate(ranked):
        running = running + abs(score) / n_hit if gene in gene_set else running - 1.0 / n_miss
        if abs(running) > abs(best):
            best, peak = running, index
    return best, peak


def gsea(ranked_df, gene_sets, n_perms=1000):
    ranked = sorted(zip(ranked_df["gene"], ranked_df["score"].astype(float)), key=lambda t: -t[1])
    mask = (1 << 64) - 1
    rng = 0x9E3779B97F4A7C15  # BioLang's default seed (xorshift64)
    rows = []
    for name in sorted(gene_sets):
        members = set(gene_sets[name])
        es, peak = enrichment_score(ranked, members)
        # Null: shuffle the scores over the genes (carried on from the last
        # shuffle), re-rank, and score the set again
        perm = list(ranked)
        null = []
        for _ in range(n_perms):
            for i in range(len(perm) - 1, 0, -1):
                rng ^= (rng << 13) & mask
                rng ^= rng >> 7
                rng ^= (rng << 17) & mask
                j = rng % (i + 1)
                (gi, si), (gj, sj) = perm[i], perm[j]
                perm[i], perm[j] = (gi, sj), (gj, si)
            perm.sort(key=lambda t: -t[1])
            null.append(enrichment_score(perm, members)[0])
        # NES: ES over the mean null score of the same sign (Subramanian 2005)
        same = [e for e in null if (e >= 0 if es >= 0 else e < 0)]
        nes = es / abs(sum(same) / len(same)) if same else 0.0
        extreme = sum(1 for e in null if (e >= es if es >= 0 else e <= es))
        p_value = (extreme + 1) / (n_perms + 1)  # Phipson & Smyth: never 0
        leading = [g for k, (g, _) in enumerate(ranked)
                   if g in members and (k <= peak if es >= 0 else k > peak)]
        rows.append({"term": name, "es": es, "nes": nes, "p_value": p_value,
                     "leading_edge": ",".join(leading)})
    out = pd.DataFrame(rows)
    out.insert(4, "fdr", multipletests(out["p_value"], method="fdr_bh")[1])
    order = out["nes"].abs().sort_values(ascending=False, kind="stable").index
    return out.loc[order].reset_index(drop=True)


def bar_chart(labels, counts):
    width = max(len(label) for label in labels)
    for label, count in zip(labels, counts):
        bar = "█" * int(count / max(counts) * 40 + 0.5)  # half away from zero
        print(f"  {label:>{width}} |{bar} {count}")


# ── Step 1: Load Gene Sets (GMT) ───────────────────────────────────────

print("=== Step 1: Load Gene Sets ===\n")

gene_sets = {}
with open("data/hallmark.gmt") as f:
    for line in f:
        fields = line.rstrip("\n").split("\t")
        if len(fields) >= 3:
            gene_sets[fields[0]] = [g for g in fields[2:] if g]

print(f"Gene sets loaded: {len(gene_sets)}")
dna_repair = gene_sets["HALLMARK_DNA_REPAIR"]
print(f"DNA repair genes: {len(dna_repair)}")
print(f"First 5: {fmt(dna_repair[:5])}")

# ── Step 2: Over-Representation Analysis (ORA) ────────────────────────

print("\n=== Step 2: Over-Representation Analysis ===\n")

de = pd.read_csv("data/de_results.csv")
print(f"Total genes in DE results: {len(de)}")

sig_genes = de[(de["padj"] < 0.05) & (de["log2fc"].abs() > 1.0)]["gene"].tolist()
print(f"Significant DE genes (|log2FC| > 1, padj < 0.05): {len(sig_genes)}")
print(f"Genes: {fmt(sig_genes)}")

bg_size = 20000
results = []
for set_name, set_genes in gene_sets.items():
    overlap = [g for g in set_genes if g in sig_genes]
    k = len(overlap)
    # P(X >= k): the survival function at k - 1
    p_value = hypergeom.sf(k - 1, bg_size, len(set_genes), len(sig_genes)) if k > 0 else 1.0
    results.append({"term": set_name, "overlap": k, "p_value": float(p_value),
                    "genes": ",".join(overlap)})

ora = pd.DataFrame(results).sort_values("p_value", kind="stable").reset_index(drop=True)
ora.insert(3, "fdr", multipletests(ora["p_value"], method="fdr_bh")[1])
print(f"\nORA results ({len(ora)} terms tested):")

ora_sig = ora[ora["fdr"] < 0.05].sort_values("fdr", kind="stable").reset_index(drop=True)
print(f"Significant terms (FDR < 0.05): {len(ora_sig)}")
shown = ora_sig.copy()
shown["p_value"] = [f"{p:.2e}" for p in shown["p_value"]]
shown["fdr"] = [f"{p:.2e}" for p in shown["fdr"]]
print_table(shown)

# ── Step 3: GSEA ──────────────────────────────────────────────────────

print("\n=== Step 3: Gene Set Enrichment Analysis ===\n")

ranked = pd.read_csv("data/ranked_genes.csv")
print(f"Ranked genes loaded: {len(ranked)}")
print("Top 5 genes:")
print_table(ranked.head(5))

gsea_results = gsea(ranked, gene_sets)
print(f"\nGSEA results ({len(gsea_results)} terms tested):")
gsea_sig = gsea_results[gsea_results["fdr"] < 0.25].reset_index(drop=True)
print(f"Significant terms (FDR < 0.25): {len(gsea_sig)}")
shown = gsea_sig[["term", "es", "nes", "p_value", "fdr"]].copy()
for column, places in [("es", 3), ("nes", 3), ("p_value", 4), ("fdr", 4)]:
    shown[column] = [bl_round(v, places) for v in shown[column]]
print_table(shown)
print("Leading edge (the genes that drive each score):")
for _, r in gsea_sig.iterrows():
    print(f"  {r['term']}: {r['leading_edge']}")

# ── Step 4: Comparison ────────────────────────────────────────────────

print("\n=== Step 4: Comparison ===\n")

ora_terms = ora_sig["term"].tolist()
gsea_terms = gsea_sig["term"].tolist()
print(f"ORA significant: {fmt(ora_terms)}")
print(f"GSEA significant: {fmt(gsea_terms)}")
print(f"Only ORA: {fmt([t for t in ora_terms if t not in gsea_terms])}")
print(f"Only GSEA: {fmt([t for t in gsea_terms if t not in ora_terms])}")

# ── Step 5: Visualization ─────────────────────────────────────────────

print("\n=== Step 5: Visualization ===\n")

print("Top enriched terms (ORA), by overlap:")
bar_chart(ora_sig["term"].tolist(), ora_sig["overlap"].tolist())

# ── Step 6: Export ────────────────────────────────────────────────────

print("\n=== Step 6: Export ===\n")

ora_sig.to_csv("results/ora_results.csv", index=False)
gsea_sig.to_csv("results/gsea_results.csv", index=False)
print("Saved results/ora_results.csv")
print("Saved results/gsea_results.csv")

print("\n=== Analysis complete ===")
