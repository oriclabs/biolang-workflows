#!/usr/bin/env python3
"""Day 5: Data Structures for Biology — Python equivalent.

Demonstrates lists, dicts, DataFrames, sets, and interval overlaps
using standard Python libraries (pandas, statistics).
"""

import statistics
import pandas as pd
from decimal import Decimal


def fmt(value):
    """A value written the way BioLang prints it: true/false, 1.0 not 1,
    0.000001 not 1e-06, lists and strings without quotes."""
    if isinstance(value, bool) or type(value).__name__ in ("bool", "bool_"):
        return "true" if value else "false"
    if isinstance(value, float):
        if value == int(value) and abs(value) < 1e16:
            return f"{value:.1f}"
        text = repr(float(value))
        return format(Decimal(text), "f") if "e" in text else text
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(fmt(v) for v in value) + "]"
    return str(value)


def print_table(df):
    """Print a DataFrame the way BioLang prints a table."""
    tags = {"i": "<int>", "f": "<dbl>", "b": "<bool>"}
    columns = [str(c) for c in df.columns]
    types = [tags.get(df[c].dtype.kind, "<str>") for c in df.columns]
    rows = [[fmt(v) for v in row] for row in zip(*(df[c].tolist() for c in df.columns))]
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


def show_set(genes, order):
    """BioLang sets keep insertion order and print as #{...}; Python sets have
    no order, so the genes are listed in the order they were first given."""
    return "#{" + ", ".join(sorted(genes, key=order.index)) + "}"


print("=" * 60)
print("Day 5: Data Structures for Biology")
print("=" * 60)

# ============================================================
# 1. LISTS: Ordered Collections
# ============================================================
print("\n--- 1. Lists: Ordered Collections ---")

expression = [2.1, 5.4, 3.2, 8.7, 1.1, 6.3]
print(f"Expression values: {expression}")
print(f"Mean: {round(statistics.mean(expression), 2)}")
print(f"Median: {round(statistics.median(expression), 2)}")
print(f"Stdev: {round(statistics.stdev(expression), 2)}")
print(f"Min: {min(expression)}, Max: {max(expression)}")

sorted_expr = sorted(expression, reverse=True)
top3 = sorted_expr[:3]
print(f"Top 3 values: {top3}")

# Sample filtering
samples = ["control_1", "control_2", "treated_1", "treated_2", "treated_3"]
treated = [s for s in samples if "treated" in s]
print(f"Treated samples: {fmt(treated)}")
print(f"Total: {len(samples)}, Treated: {len(treated)}")

# Nested lists (matrix-like)
data = [
    [2.1, 3.4, 5.6],
    [1.8, 4.2, 6.1],
    [3.0, 2.9, 4.8],
]
print(f"Sample 2, Gene 3: {data[1][2]}")

# ============================================================
# 2. RECORDS (DICTS): Structured Metadata
# ============================================================
print("\n--- 2. Records: Structured Metadata ---")

gene = {
    "symbol": "BRCA1",
    "name": "BRCA1 DNA repair associated",
    "chromosome": "17",
    "start": 43044295,
    "end": 43125483,
    "strand": "+",
    "biotype": "protein_coding",
}

print(f"{gene['symbol']} on chr{gene['chromosome']}")
print(f"Length: {gene['end'] - gene['start']} bp")
print(f"Keys: {fmt(sorted(gene.keys()))}")  # BioLang lists record keys sorted
print(f"Has strand: {fmt('strand' in gene)}")
print(f"Has expression: {fmt('expression' in gene)}")

# List of dicts
variants = [
    {"chrom": "chr17", "pos": 43091434, "ref": "A", "alt": "G", "gene": "BRCA1"},
    {"chrom": "chr17", "pos": 7674220, "ref": "C", "alt": "T", "gene": "TP53"},
    {"chrom": "chr7", "pos": 55249071, "ref": "C", "alt": "T", "gene": "EGFR"},
]

chr17_vars = [v for v in variants if v["chrom"] == "chr17"]
print(f"Chr17 variants: {len(chr17_vars)}")

genes = [v["gene"] for v in variants]
print(f"Affected genes: {fmt(genes)}")

# ============================================================
# 3. TABLES (DataFrames): The Workhorse
# ============================================================
print("\n--- 3. Tables: Analysis Results ---")

results = pd.DataFrame(
    [
        {"gene": "BRCA1", "log2fc": 2.4, "pval": 0.001},
        {"gene": "TP53", "log2fc": -1.1, "pval": 0.23},
        {"gene": "EGFR", "log2fc": 3.8, "pval": 0.000001},
        {"gene": "MYC", "log2fc": 1.9, "pval": 0.04},
        {"gene": "KRAS", "log2fc": -0.3, "pval": 0.67},
    ]
)

print(f"Rows: {len(results)}, Columns: {len(results.columns)}")
print(f"Columns: {fmt(list(results.columns))}")

# Filter and sort
significant = results[results["pval"] < 0.05].sort_values("log2fc")
print("Significant genes (sorted by log2fc):")
print_table(significant.head())

# Select columns
gene_pvals = results[["gene", "pval"]]
print("Gene-pval pairs:")
print_table(gene_pvals.head(3))

# Mutate — add column
annotated = results.copy()
annotated["significant"] = annotated["pval"] < 0.05
print("With significance flag:")
print_table(annotated.head(3))

# Group by direction
results_copy = results.copy()
results_copy["direction"] = results_copy["log2fc"].apply(
    lambda x: "up" if x > 0 else "down"
)
direction_counts = results_copy.groupby("direction").size().reset_index(name="count")
print("Counts by direction:")
print_table(direction_counts)

# ============================================================
# 4. SETS: Unique Membership and Comparisons
# ============================================================
print("\n--- 4. Sets: Venn Diagram Logic ---")

genes_a = ["BRCA1", "TP53", "EGFR", "MYC", "KRAS"]
genes_b = ["TP53", "EGFR", "PTEN", "RB1", "MYC"]
experiment_a = set(genes_a)
experiment_b = set(genes_b)

shared = experiment_a & experiment_b
only_a = experiment_a - experiment_b
only_b = experiment_b - experiment_a
all_genes = experiment_a | experiment_b

print(f"Experiment A: {show_set(experiment_a, genes_a)}")
print(f"Experiment B: {show_set(experiment_b, genes_b)}")
print(f"Shared genes: {show_set(shared, genes_a)}")
print(f"Only in A: {show_set(only_a, genes_a)}")
print(f"Only in B: {show_set(only_b, genes_b)}")
print(f"Total unique: {len(all_genes)}")

# ============================================================
# 5. GENOMIC INTERVALS: Coordinates and Overlaps
# ============================================================
print("\n--- 5. Genomic Intervals ---")

# Manual interval overlap (no pybedtools dependency)
regions = [
    {"chrom": "chr17", "start": 43125283, "end": 43125483, "name": "promoter"},
    {"chrom": "chr17", "start": 43124017, "end": 43124115, "name": "exon1"},
    {"chrom": "chr17", "start": 43125000, "end": 43125600, "name": "enhancer"},
]

# BioLang shows an interval's strand after it; (.) means none
print(f"Promoter: chr17:{regions[0]['start']}-{regions[0]['end']}(.)")
print(f"Exon 1: chr17:{regions[1]['start']}-{regions[1]['end']}(.)")
print(f"Enhancer: chr17:{regions[2]['start']}-{regions[2]['end']}(.)")

# Query overlaps manually
q_chrom, q_start, q_end = "chr17", 43125300, 43125400
hits = [
    r
    for r in regions
    if r["chrom"] == q_chrom and r["start"] < q_end and r["end"] > q_start
]
print(f"Regions overlapping {q_chrom}:{q_start}-{q_end}: {len(hits)}")
# BioLang's interval tree returns the hits sorted by start
print_table(pd.DataFrame(sorted(hits, key=lambda h: h["start"])))

# ============================================================
# 6. COMBINING STRUCTURES: Real Analysis Pattern
# ============================================================
print("\n--- 6. Combining Structures ---")

samples = [
    {"id": "S1", "condition": "control", "genes": ["BRCA1", "TP53", "EGFR"]},
    {"id": "S2", "condition": "treated", "genes": ["TP53", "MYC", "KRAS", "EGFR"]},
    {"id": "S3", "condition": "treated", "genes": ["BRCA1", "TP53", "PTEN"]},
]
order = [g for s in samples for g in s["genes"]]
for s in samples:
    s["genes"] = set(s["genes"])

# Core genes across all samples
from functools import reduce

all_gene_sets = [s["genes"] for s in samples]
common = reduce(lambda a, b: a & b, all_gene_sets)
print(f"Core genes (in all samples): {show_set(common, order)}")

# Treatment-specific genes
treated_genes = reduce(
    lambda a, b: a | b, [s["genes"] for s in samples if s["condition"] == "treated"]
)
control_genes = reduce(
    lambda a, b: a | b, [s["genes"] for s in samples if s["condition"] == "control"]
)
treatment_specific = treated_genes - control_genes
print(f"Treatment-specific genes: {show_set(treatment_specific, order)}")

# Summary
summary = pd.DataFrame(
    [
        {"category": "Core (all samples)", "count": len(common)},
        {"category": "Treatment-specific", "count": len(treatment_specific)},
        {"category": "Control genes", "count": len(control_genes)},
        {"category": "Treated genes", "count": len(treated_genes)},
    ]
)
print("Summary:")
print_table(summary)

print("\n" + "=" * 60)
print("Day 5 complete! Week 1 foundations finished.")
print("=" * 60)
