#!/usr/bin/env python3
"""Day 13: Gene Expression and RNA-seq — Python equivalent.

Uses pandas for data manipulation, scipy for statistics,
and statsmodels for multiple testing correction.

Usage:
    cd days/day-13
    python scripts/analysis.py
"""

import os

import matplotlib
matplotlib.use("Agg")  # write files; no window
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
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

# ── Step 1: Load Count Matrix ─────────────────────────────────────────────

print("=== Step 1: Loading Count Matrix ===")

counts = pd.read_csv("data/counts.csv")
print(f"Genes: {len(counts)}")
print(f"Columns: {fmt(list(counts.columns))}")
print_table(counts.head(5))
print()

# ── Step 2: Library Sizes ─────────────────────────────────────────────────

print("=== Step 2: Library Sizes ===")

samples = ["normal_1", "normal_2", "normal_3", "tumor_1", "tumor_2", "tumor_3"]
lib_sizes = pd.DataFrame({
    "sample": samples,
    "total": [counts[s].sum() for s in samples],
})
print_table(lib_sizes)
print()

# ── Step 3: CPM Normalization ─────────────────────────────────────────────

print("=== Step 3: CPM Normalization ===")

cpm = counts.copy()
for s in samples:
    total = counts[s].sum()
    cpm[s] = counts[s] / total * 1_000_000

print("CPM normalized (first 5 genes):")
cpm_display = cpm.head(5).copy()
for s in samples:
    cpm_display[s] = cpm_display[s].round(1)
print_table(cpm_display)
print(f"cpm() for BRCA1 in normal_1: {round(cpm.loc[cpm['gene'] == 'BRCA1', 'normal_1'].iloc[0], 1)}")
print()

# ── Step 4: TPM Normalization ─────────────────────────────────────────────

print("=== Step 4: TPM Normalization ===")

gene_lengths = pd.read_csv("data/gene_lengths.csv")
merged = counts.merge(gene_lengths, on="gene")

tpm = merged[["gene"]].copy()
for s in samples:
    rpk = merged[s] / (merged["length"] / 1000)
    rpk_sum = rpk.sum()
    tpm[s] = rpk / rpk_sum * 1_000_000

print("TPM normalized (first 5 genes):")
tpm_display = tpm.head(5).copy()
for s in samples:
    tpm_display[s] = tpm_display[s].round(1)
print_table(tpm_display)
print()

# ── Step 5: Mean Expression per Condition ─────────────────────────────────

print("=== Step 5: Mean Expression per Condition ===")

normals = ["normal_1", "normal_2", "normal_3"]
tumors = ["tumor_1", "tumor_2", "tumor_3"]

gene_means = pd.DataFrame({
    "gene": counts["gene"],
    "normal_mean": counts[normals].mean(axis=1).round(1),
    "tumor_mean": counts[tumors].mean(axis=1).round(1),
})
print_table(gene_means)
print()

# ── Step 6: Fold Change ──────────────────────────────────────────────────

print("=== Step 6: Fold Change ===")

fc = pd.DataFrame({
    "gene": counts["gene"],
    "normal_mean": counts[normals].mean(axis=1),
    "tumor_mean": counts[tumors].mean(axis=1),
})
fc["log2fc"] = np.log2(fc["tumor_mean"] / fc["normal_mean"])

print("Fold changes (first 10):")
fc_display = fc.head(10).copy()
fc_display["normal_mean"] = fc_display["normal_mean"].round(1)
fc_display["tumor_mean"] = fc_display["tumor_mean"].round(1)
fc_display["log2fc"] = fc_display["log2fc"].round(2)
print_table(fc_display)
print()

# ── Step 7: Differential Expression (t-test per gene) ────────────────────

print("=== Step 7: Differential Expression ===")

# Welch's t-test per gene (unequal variances), as BioLang's diff_expr() runs it;
# log2 fold change with a pseudocount of 1 so a zero mean does not divide by zero
de_results = []
for _, row in counts.iterrows():
    normal_vals = [row[s] for s in normals]
    tumor_vals = [row[s] for s in tumors]
    t_stat, pvalue = stats.ttest_ind(normal_vals, tumor_vals, equal_var=False)
    mean_a, mean_b = np.mean(normal_vals), np.mean(tumor_vals)
    de_results.append({
        "gene": row["gene"],
        "log2fc": np.log2((mean_b + 1) / (mean_a + 1)),
        "pvalue": pvalue,
        "mean_a": mean_a,
        "mean_b": mean_b,
    })

de = pd.DataFrame(de_results)

# Multiple testing correction (Benjamini-Hochberg)
reject, padj, _, _ = multipletests(de["pvalue"], method="fdr_bh")
de.insert(3, "padj", padj)


def show_de(table):
    """Round the columns of the DE table, for display."""
    return table.round({"log2fc": 2, "pvalue": 6, "padj": 6, "mean_a": 1, "mean_b": 1})


print(f"DE results: {len(de)} genes")
print_table(show_de(de).head(5))
print()

# ── Step 8: Filter Significant Results ───────────────────────────────────

print("=== Step 8: Significant DE Genes ===")

significant = de[(de["padj"] < 0.05) & (de["log2fc"].abs() > 1.0)]
significant = significant.sort_values("padj", kind="stable")

print(f"Significant DE genes (|log2FC| > 1, padj < 0.05): {len(significant)}")
print_table(show_de(significant))

up = len(significant[significant["log2fc"] > 0])
down = len(significant[significant["log2fc"] < 0])
print(f"Upregulated in tumor: {up}")
print(f"Downregulated in tumor: {down}")
print()

# ── Step 9: Multiple Testing Correction Demo ─────────────────────────────

print("=== Step 9: Multiple Testing Correction ===")

raw_pvals = [0.001, 0.01, 0.03, 0.04, 0.049, 0.06, 0.1]
_, adj, _, _ = multipletests(raw_pvals, method="fdr_bh")
print("Raw vs Adjusted p-values:")
for raw, adjusted in zip(raw_pvals, adj):
    print(f"  {raw} -> {round(adjusted, 4)}")
print()

# ── Step 10: Visualization ───────────────────────────────────────────────

print("=== Step 10: Visualization ===")
os.makedirs("results", exist_ok=True)

print("Generating volcano plot...")
fig, ax = plt.subplots()
hit = (de["padj"] < 0.05) & (de["log2fc"].abs() > 1.0)
ax.scatter(de["log2fc"], -np.log10(de["padj"]), c=np.where(hit, "firebrick", "grey"))
ax.axhline(-np.log10(0.05), linestyle="--", color="black")
ax.axvline(-1.0, linestyle="--", color="black")
ax.axvline(1.0, linestyle="--", color="black")
ax.set(title="Tumor vs Normal DE", xlabel="log2 fold change", ylabel="-log10 adjusted p")
fig.savefig("results/volcano.svg")
plt.close(fig)

# The MA plot's x-axis is mean expression across both groups
print("Generating MA plot...")
fig, ax = plt.subplots()
ax.scatter((de["mean_a"] + de["mean_b"]) / 2.0, de["log2fc"], c="grey")
ax.axhline(0, color="black")
ax.set(title="Tumor vs Normal MA plot", xlabel="base_mean", ylabel="log2 fold change")
fig.savefig("results/ma_plot.svg")
plt.close(fig)
print("Saved results/volcano.svg and results/ma_plot.svg")
print()

# ── Step 11: Export Results ──────────────────────────────────────────────

print("=== Step 11: Export Results ===")

significant.to_csv("results/significant_genes.csv", index=False)
print(f"Saved {len(significant)} significant genes to results/significant_genes.csv")

fc.to_csv("results/fold_changes.csv", index=False)
print(f"Saved fold changes for {len(fc)} genes to results/fold_changes.csv")

print("\n=== Pipeline complete ===")
