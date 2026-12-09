#!/usr/bin/env python3
"""Day 10: Table Analysis Pipeline (Python/pandas equivalent)

Run init.bl first to generate data files, then:
    pip install -r python/requirements.txt
    python scripts/analysis.py
"""

import pandas as pd
import numpy as np
import math
import os
from decimal import Decimal


def fmt(value):
    """A value written the way BioLang prints it: true/false, nil, 1.0 not 1,
    0.000001 not 1e-06, lists and strings without quotes."""
    if value is None or value != value:  # None, or NaN for a missing number
        return "nil"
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
    def tag(values):
        present = [v for v in values if v is not None and v == v]
        if present and all(isinstance(v, bool) for v in present):
            return "<bool>"
        if present and all(isinstance(v, int) and not isinstance(v, bool) for v in present):
            return "<int>"
        if present and all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in present):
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


def count_by(df, column):
    """Rows per value, most first; ties keep the order values first appear,
    as BioLang's count_by() gives them."""
    counts = df[column].astype(str).value_counts(sort=False)
    counts = counts.sort_values(ascending=False, kind="stable")
    return pd.DataFrame({"count": counts.values, "key": counts.index})


def plain_sum(values):
    """Add floats one after another, as BioLang does. (Python 3.12's sum()
    compensates for rounding, so the last digit can differ.)"""
    total = 0.0
    for v in values:
        total += v
    return total


def describe(df):
    """Per-column count, missing values, mean, sample std, min and max,
    as BioLang's describe() gives them (nil for text columns)."""
    rows = []
    for column in df.columns:
        values = df[column].dropna().tolist()
        numeric = pd.api.types.is_numeric_dtype(df[column])
        row = {"column": column, "dtype": "float" if numeric else "str",
               "count": len(df), "null_count": int(df[column].isna().sum()),
               "mean": None, "std": None, "min": None, "max": None}
        if numeric:
            mean = plain_sum(values) / len(values)
            row.update(mean=mean,
                       std=math.sqrt(plain_sum((x - mean) ** 2 for x in values) / (len(values) - 1)),
                       min=min(values), max=max(values))
        rows.append(row)
    return pd.DataFrame(rows)


# ── Step 1: Load data ───────────────────────────────────────────────

expr = pd.read_csv("data/expression.csv", dtype={"chr": str})
gene_info = pd.read_csv("data/gene_info.csv")

print(f"Expression data: {len(expr)} genes x {len(expr.columns)} columns")
print(f"Columns: {fmt(list(expr.columns))}")
print(f"Gene info: {len(gene_info)} annotations")
print()

# ── Step 2: Explore ─────────────────────────────────────────────────

print("=== First 5 rows ===")
print_table(expr.head(5))
print()

print("=== Summary statistics ===")
print_table(describe(expr))
print()

# ── Step 3: Add derived columns ─────────────────────────────────────

analyzed = expr.copy()
analyzed["significant"] = analyzed["padj"] < 0.05
analyzed["direction"] = np.where(analyzed["log2fc"] > 0, "up", "down")
analyzed["neg_log_p"] = -np.log10(analyzed["pval"])

print("=== With derived columns (first 5) ===")
print_table(analyzed.head(5))
print()

# ── Step 4: Filter significant genes ────────────────────────────────

sig_genes = analyzed[analyzed["significant"]]
print(f"Significant genes: {len(sig_genes)} of {len(analyzed)}")

sig_up = analyzed[(analyzed["significant"]) & (analyzed["direction"] == "up")]
sig_down = analyzed[(analyzed["significant"]) & (analyzed["direction"] == "down")]
print(f"  Upregulated: {len(sig_up)}")
print(f"  Downregulated: {len(sig_down)}")
print()

# ── Step 5: Count by category ──────────────────────────────────────

print("=== Genes per chromosome ===")
chr_counts = count_by(analyzed, "chr")
print_table(chr_counts)
print()

print("=== Genes by biotype ===")
biotype_counts = count_by(analyzed, "biotype")
print_table(biotype_counts)
print()

# ── Step 6: Group and summarize ─────────────────────────────────────

print("=== Significant genes by direction ===")
direction_summary = (
    sig_genes.groupby("direction")
    .agg(
        count=("gene", "count"),
        mean_fc=("log2fc", "mean"),
        min_padj=("padj", "min"),
    )
    .reset_index()
)
print_table(direction_summary)
print()

# ── Step 7: Join with annotations ───────────────────────────────────

annotated = analyzed.merge(gene_info, on="gene", how="left")
print(f"Annotated table: {len(annotated)} rows x {len(annotated.columns)} columns")

# Check for missing annotations
missing = analyzed[~analyzed["gene"].isin(gene_info["gene"])]
print(f"Genes without annotations: {len(missing)}")
print()

# ── Step 8: Top 10 most significant ─────────────────────────────────

print("=== Top 10 most significant genes ===")
top10 = (
    annotated[annotated["significant"]]
    .sort_values("padj", kind="stable")
    .head(10)[["gene", "log2fc", "padj", "direction", "pathway"]]
)
print_table(top10)
print()

# ── Step 9: Pathway summary ─────────────────────────────────────────

print("=== Pathway summary (significant genes only) ===")
pathway_summary = (
    annotated[annotated["significant"]]
    .groupby("pathway")
    .agg(n_genes=("gene", "count"), mean_fc=("log2fc", "mean"))
    .reset_index()
)
print_table(pathway_summary)
print()

# ── Step 10: Pivot demonstration ────────────────────────────────────

print("=== Pivot: long to wide ===")
long_data = pd.DataFrame(
    {
        "gene": ["BRCA1", "BRCA1", "TP53", "TP53", "EGFR", "EGFR"],
        "sample": ["Control", "Treated", "Control", "Treated", "Control", "Treated"],
        "expression": [5.2, 8.1, 3.4, 7.6, 2.1, 9.3],
    }
)

print("Long format:")
print_table(long_data)

# pivot() sorts the genes; reindex keeps them in the order they appear, as BioLang does
wide_data = (long_data.pivot(index="gene", columns="sample", values="expression")
             .reindex(long_data["gene"].unique()).reset_index())
wide_data.columns.name = None
print("Wide format:")
print_table(wide_data)

# stack() goes gene by gene, as BioLang's pivot_longer() does (melt() goes column by column)
back_to_long = (wide_data.set_index("gene")[["Control", "Treated"]]
                .stack().rename("expression").rename_axis(["gene", "sample"]).reset_index())
print("Back to long:")
print_table(back_to_long)
print()

# ── Step 11: Window functions ───────────────────────────────────────

print("=== Ranked by significance ===")
ranked = sig_genes.sort_values("padj", kind="stable").reset_index(drop=True)
ranked["row_number"] = range(1, len(ranked) + 1)
print_table(ranked[["gene", "log2fc", "padj", "row_number"]].head(5))
print()

# ── Step 12: Export results ─────────────────────────────────────────

os.makedirs("results", exist_ok=True)
annotated.to_csv("results/annotated_results.csv", index=False)
print("Saved: results/annotated_results.csv")
print("Done!")
