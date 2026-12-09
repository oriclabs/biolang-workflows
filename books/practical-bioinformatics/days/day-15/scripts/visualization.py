#!/usr/bin/env python3
"""Day 15: Publication-Quality Visualization — Python equivalent.

Figures are written with matplotlib. The quick terminal plots BioLang draws
(histogram, bar chart, boxplot, heatmap, sparklines, dotplot, quality and
coverage tracks) have no matplotlib equivalent, so small functions below
draw them the same way, character for character.
"""

import math
import os

import matplotlib
matplotlib.use("Agg")  # Non-interactive backend for SVG output
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import SeqIO

os.makedirs("figures", exist_ok=True)

SPARK = "▁▂▃▄▅▆▇█"


def half_up(x):
    """Round half away from zero, as BioLang does (Python's round() rounds half to even)."""
    return int(math.copysign(math.floor(abs(x) + 0.5), x))


def sparkline(values):
    lo, hi = min(values), max(values)
    if hi - lo < 1e-15:
        return SPARK[3] * len(values)
    return "".join(SPARK[min(half_up((v - lo) / (hi - lo) * 7), 7)] for v in values)


def text_histogram(values, bins):
    lo_all, hi_all = min(values), max(values)
    width = (hi_all - lo_all) / bins
    counts = [0] * bins
    for v in values:
        counts[min(int((v - lo_all) / width), bins - 1)] += 1
    lines = [f"Histogram (n={len(values)}, bins={bins}):"]
    for i, count in enumerate(counts):
        lo = lo_all + i * width
        bar = "█" * int(count / max(counts) * 40)
        bracket = "]" if i == bins - 1 else ")"
        lines.append(f"  [{lo:>8.1f}, {lo + width:>8.1f}{bracket} |{bar} {count}")
    return "\n".join(lines)


def text_bar_chart(counts):
    """One bar per entry, in the order given, the largest 40 characters long."""
    largest = max(counts.values())
    label_width = max(len(k) for k in counts)
    for label, value in counts.items():
        bar = "█" * half_up(value / largest * 40)
        print(f"  {label:>{label_width}} |{bar} {value}")


def text_boxplot(name, values, width=60):
    """Box from Q1 to Q3 with the median; Tukey whiskers (1.5 IQR)."""
    s = sorted(values)
    n = len(s)

    def quantile(p):
        h = (n - 1) * p
        lower = math.floor(h)
        upper = min(lower + 1, n - 1)
        return s[lower] + (h - lower) * (s[upper] - s[lower])

    q1, med, q3 = quantile(0.25), quantile(0.5), quantile(0.75)
    iqr = q3 - q1
    low_fence, high_fence = q1 - 1.5 * iqr, q3 + 1.5 * iqr
    whisker_lo = min(next(v for v in s if v >= low_fence), q1)
    whisker_hi = max(next(v for v in reversed(s) if v <= high_fence), q3)
    outliers = [v for v in s if v < low_fence or v > high_fence]
    lo, hi = s[0], s[-1]

    def at(v):
        return half_up((v - lo) / (hi - lo) * (width - 1))

    chars = [" "] * width
    for v in outliers:
        chars[at(v)] = "o"
    for i in range(at(whisker_lo), at(whisker_hi) + 1):
        chars[i] = "─"
    chars[at(whisker_lo)], chars[at(whisker_hi)] = "├", "┤"
    chars[at(q1)], chars[at(q3)], chars[at(med)] = "[", "]", "|"
    print(f"  {name}")
    print("  " + "".join(chars).rstrip())
    print(f"  {lo:.2f}{hi:>{width - len(f'{lo:.2f}')}.2f}")
    extra = f"  outliers={len(outliers)}" if outliers else ""
    print(f"  n={n}  mean={sum(values) / n:.2f}  median={med:.2f}  Q1={q1:.2f}  Q3={q3:.2f}{extra}")


def text_heatmap(df):
    """One shade per cell, scaled over the whole table; rows are numbered."""
    shades = " ░▒▓█"
    data = df.to_numpy(dtype=float)
    lo, hi = np.nanmin(data), np.nanmax(data)
    names = [f"row{i}" for i in range(len(df))]
    label_width = max(len(n) for n in names)
    print("  " + " " * label_width + "  " + "".join(f"{c[:2]} " for c in df.columns))
    for name, row in zip(names, data):
        cells = "".join(f"{shades[min(half_up((v - lo) / (hi - lo) * 4), 4)]}  " for v in row)
        print(f"  {name:>{label_width}}  {cells}")


def text_dotplot(seq1, seq2, window=3, threshold=3):
    """A dot where a window of seq1 and one of seq2 agree in >= threshold bases."""
    rows = len(seq2) - window + 1
    cols = len(seq1) - window + 1
    print("  Dotplot")
    print(f"  seq1: {len(seq1)} bp  seq2: {len(seq2)} bp  window={window}")
    for j in range(rows):
        line = ""
        for i in range(cols):
            same = sum(a == b for a, b in zip(seq1[i:i + window], seq2[j:j + window]))
            line += "●" if same >= threshold else "·"
        print("  " + line)


def text_quality(quals):
    """Per-base quality as a sparkline (scores capped at 42), with a summary."""
    capped = [min(max(q / 42, 0.0), 1.0) * 42 for q in quals]
    print("  Quality per base position")
    print(f"  {sparkline(capped)}")
    print(f"  n={len(quals)} min={min(quals):.0f} max={max(quals):.0f} mean={sum(quals) / len(quals):.1f}")


def text_coverage(intervals, width=80):
    """Read depth over the region the intervals span, binned to `width` characters."""
    start = min(s for s, _ in intervals)
    end = max(e for _, e in intervals)
    span = max(end - start, 1)
    depth = [0] * span
    for s, e in intervals:
        for pos in range(max(s - start, 0), min(e - start, span)):
            depth[pos] += 1
    bin_size = max(span / width, 1.0)
    binned = []
    i = 0.0
    while int(i) < span:
        lo, hi = int(i), min(int(i + bin_size), span)
        if lo < hi:
            binned.append(sum(depth[lo:hi]) / (hi - lo))
        i += bin_size
    print(f"  region:{start}-{end}")
    print(f"  {sparkline(binned)}")
    print(f"  max_depth={max(depth)}  mean_depth={sum(depth) / span:.1f}  intervals={len(intervals)}")


def save(fig, path):
    fig.tight_layout()
    fig.savefig(path, format="svg")
    plt.close(fig)


def volcano(de, path, title):
    fig, ax = plt.subplots(figsize=(8, 6))
    up = (de["padj"] < 0.05) & (de["log2fc"] > 1.0)
    down = (de["padj"] < 0.05) & (de["log2fc"] < -1.0)
    ax.scatter(de["log2fc"], -np.log10(de["padj"]),
               c=np.select([up, down], ["red", "blue"], "grey"), alpha=0.7)
    ax.axhline(-np.log10(0.05), ls="--", color="grey", alpha=0.5)
    ax.axvline(1.0, ls="--", color="grey", alpha=0.5)
    ax.axvline(-1.0, ls="--", color="grey", alpha=0.5)
    ax.set(xlabel="log2 Fold Change", ylabel="-log10(adjusted p-value)", title=title)
    save(fig, path)


def ma_plot(de, path, title):
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(np.log10(de["baseMean"]), de["log2fc"],
               c=np.where(de["padj"] < 0.05, "red", "grey"), alpha=0.7)
    ax.axhline(0, ls="--", color="grey", alpha=0.5)
    ax.set(xlabel="log10(baseMean)", ylabel="log2 Fold Change", title=title)
    save(fig, path)


def heatmap(df, path, title):
    fig, ax = plt.subplots(figsize=(6, max(3, len(df) * 0.3)))
    image = ax.imshow(df.to_numpy(dtype=float), cmap="RdBu_r", aspect="auto")
    ax.set_xticks(range(df.shape[1]), df.columns)
    ax.set_yticks(range(df.shape[0]), df.index)
    ax.set_title(title)
    fig.colorbar(image)
    save(fig, path)


# ── Step 1: Basic plots ────────────────────────────────────────────

print("=== Step 1: Basic Plots ===\n")

print("--- Scatter Plot ---")
fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter([1.0, 2.0, 3.0, 4.0, 5.0], [2.1, 3.9, 6.2, 7.8, 10.1], color="steelblue")
ax.set(title="Gene Expression Correlation", xlabel="x", ylabel="y")
save(fig, "figures/scatter.svg")
print("Saved figures/scatter.svg")
print()

values = [2.1, 3.5, 4.2, 5.8, 6.1, 7.3, 3.8, 5.5, 4.9, 6.7, 3.2, 5.1]
print("--- Histogram ---")
print(text_histogram(values, 6))
print()

print("--- Bar Chart ---")
text_bar_chart({"SNP": 3500, "Insertion": 450, "Deletion": 520, "MNV": 30})
print()

groups = {
    "control": [5.2, 4.8, 5.1, 4.9, 5.3, 5.0],
    "treated": [8.1, 7.9, 8.5, 7.6, 8.3, 8.0],
    "resistant": [5.5, 5.3, 5.8, 5.1, 5.6, 5.4],
}
print("--- Boxplot ---")
for name, group in groups.items():
    text_boxplot(name, group)
print()

# ── Step 2: Bioinformatics-specific plots ──────────────────────────

print("=== Step 2: Bioinformatics-Specific Plots ===\n")

de = pd.read_csv("data/de_results.csv")
print(f"Loaded DE results: {len(de)} genes")
print()

print("--- Volcano Plot ---")
volcano(de, "figures/volcano.svg", "Basal vs Luminal A")
print("Saved figures/volcano.svg")
print()

print("--- MA Plot ---")
ma_plot(de, "figures/ma_plot.svg", "MA Plot - Basal vs Luminal A")
print("Saved figures/ma_plot.svg")
print()

gwas = pd.read_csv("data/gwas_results.csv")
print(f"Loaded GWAS results: {len(gwas)} variants")
print("--- Manhattan Plot ---")
gwas = gwas.sort_values(["chr", "pos"], kind="stable").reset_index(drop=True)
fig, ax = plt.subplots(figsize=(10, 4))
ax.scatter(gwas.index, -np.log10(gwas["pvalue"]),
           c=np.where(gwas["chr"] % 2 == 0, "steelblue", "navy"), s=12)
ax.axhline(-np.log10(5e-8), ls="--", color="red")
ax.set(title="GWAS Results", xlabel="Chromosome", ylabel="-log10(p)")
save(fig, "figures/manhattan.svg")
print("Saved figures/manhattan.svg")
print()

matrix = pd.DataFrame({
    "S1": [2.4, -1.2, 4.1, 1.9],
    "S2": [3.1, -0.8, 3.8, 2.2],
    "S3": [1.8, -1.5, 4.5, 1.7],
}, index=["BRCA1", "TP53", "EGFR", "MYC"])
print("--- Heatmap ---")
heatmap(matrix, "figures/heatmap.svg", "Expression Heatmap")
print("Saved figures/heatmap.svg")
print("Quick look in the terminal (rows in table order: BRCA1, TP53, EGFR, MYC):")
text_heatmap(matrix)
print()

features = [
    ("BRCA1", 43044295, 43125483, "+"),
    ("NBR2", 43170245, 43176514, "-"),
    ("variant1", 43104956, 43104960, "+"),
]
print("--- Genome Track ---")
fig, ax = plt.subplots(figsize=(10, 2.5))
for lane, (name, start, end, strand) in enumerate(features):
    ax.broken_barh([(start, max(end - start, 300))], (lane, 0.6),
                   color="steelblue" if strand == "+" else "darkorange")
    ax.text(start, lane + 0.75, name, fontsize=8)
ax.set(title="BRCA1 Locus", xlabel="chr17 position", yticks=[])
save(fig, "figures/genome_track.svg")
print("Saved figures/genome_track.svg")
print()

# ── Step 3: Quick visualization tools ──────────────────────────────

print("=== Step 3: Quick Visualization Tools ===\n")

print(f"Sparkline: {sparkline([3, 5, 2, 8, 4, 7, 1, 6])}")
print(f"Quality:   {sparkline([30, 32, 35, 34, 33, 31, 28, 25, 22, 18])}")
print()

print("--- Dotplot ---")
text_dotplot("ATCGATCGATCG", "ATCGTTGATCG", window=3)
print()

first_read = next(SeqIO.parse("data/sample.fastq", "fastq"))
print("--- Quality Plot (first read) ---")
text_quality(first_read.letter_annotations["phred_quality"])
print()

print("--- Coverage ---")
text_coverage([(100, 300), (200, 500), (250, 400), (600, 800)])
print()

# ── Step 4: SVG export ─────────────────────────────────────────────

print("=== Step 4: SVG Export ===\n")

volcano(de, "figures/fig1_volcano.svg", "A) Differential Expression")
print("Saved figures/fig1_volcano.svg")
ma_plot(de, "figures/fig2_ma.svg", "B) MA Plot")
print("Saved figures/fig2_ma.svg")
top = de[de["padj"] < 0.01].sort_values("padj", kind="stable").head(20)
heatmap(top.set_index("gene")[["log2fc"]], "figures/fig3_heatmap.svg", "C) Top 20 DE Genes (log2FC)")
print("Saved figures/fig3_heatmap.svg")
fig, ax = plt.subplots(figsize=(6, 4))
ax.hist(values, bins=6, color="steelblue", edgecolor="white")
ax.set(title="D) Expression Distribution", xlabel="Expression", ylabel="Count")
save(fig, "figures/fig4_histogram.svg")
print("Saved figures/fig4_histogram.svg")
print()

# ── Step 5: DE summary ─────────────────────────────────────────────

print("=== Step 5: DE Summary ===\n")

up = len(de[(de["padj"] < 0.05) & (de["log2fc"] > 1.0)])
down = len(de[(de["padj"] < 0.05) & (de["log2fc"] < -1.0)])
ns = len(de) - up - down
print(f"Upregulated (padj<0.05, log2FC>1):   {up}")
print(f"Downregulated (padj<0.05, log2FC<-1): {down}")
print(f"Not significant:                      {ns}")
print()
text_bar_chart({"Up": up, "Down": down, "NS": ns})
print("\nDone. All figures saved to figures/")
