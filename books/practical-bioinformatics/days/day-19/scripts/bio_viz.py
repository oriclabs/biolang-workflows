#!/usr/bin/env python3
"""Day 19: Biological Data Visualization — Python equivalent.

Requires: matplotlib, seaborn, pandas, numpy, scipy, scikit-learn, lifelines,
biopython, logomaker
Every figure is written as SVG to figures/, one per BioLang plot function.
"""

import io
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from Bio import Phylo
from lifelines import KaplanMeierFitter
from matplotlib.patches import Arc, Circle, Ellipse, Rectangle
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score, roc_curve

os.makedirs("figures", exist_ok=True)


def save_figure(fig, name):
    path = f"figures/{name}.svg"
    fig.tight_layout()
    fig.savefig(path, format="svg")
    plt.close(fig)
    print(f"Saved {path}")


def bl_round(x, places):
    """Round half away from zero, as BioLang does (Python rounds half to even)."""
    scaled = abs(x) * 10 ** places
    return float(np.sign(x) * np.floor(scaled + 0.5) / 10 ** places)


def fmt(value):
    """A float the way BioLang prints it: 1.0 rather than 1."""
    return f"{value:.1f}" if value == int(value) else repr(value)


print("=" * 60)
print("Day 19: Biological Data Visualization")
print("=" * 60)

# ── GWAS ──────────────────────────────────────────────────────────────

print("\n── GWAS Visualization ──\n")

gwas = pd.read_csv("data/gwas.csv")
print(f"Loaded GWAS data: {len(gwas)} variants")
# 3.0e-398 is below the smallest double and reads as 0; -log10(0) is infinite
underflow = int((gwas["pvalue"] == 0.0).sum())
print(f"P-values that underflowed to 0: {underflow} (capped at 1e-300)")
gwas["pvalue"] = gwas["pvalue"].where(gwas["pvalue"] != 0.0, 1e-300)
print(f"Genome-wide significant (p < 5e-8): {int((gwas['pvalue'] < 5e-8).sum())}")

chrom_order = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
gwas["chrom"] = pd.Categorical(gwas["chrom"], categories=chrom_order, ordered=True)
gwas = gwas.sort_values(["chrom", "pos"], kind="stable").reset_index(drop=True)
offsets, ticks, start = {}, [], 0
for chrom in chrom_order:
    offsets[chrom] = start
    rows = gwas[gwas["chrom"] == chrom]
    if len(rows):
        ticks.append(start + rows["pos"].max() / 2)
        start += rows["pos"].max() + 1e6
x = gwas["pos"] + gwas["chrom"].map(offsets).astype(float)
fig, ax = plt.subplots(figsize=(14, 5))
ax.scatter(x, -np.log10(gwas["pvalue"]), s=10,
           c=np.where(gwas["chrom"].cat.codes % 2 == 0, "#1f77b4", "#aec7e8"))
ax.axhline(-np.log10(5e-8), color="red", ls="--", lw=0.8)
ax.set(xlabel="Chromosome", ylabel="-log10(p-value)", title="Genome-Wide Association Study")
save_figure(fig, "manhattan")

# Genomic inflation: median of the 1-df chi-square statistics over its
# expected value under the null (0.4549...)
chi2 = stats.norm.ppf(gwas["pvalue"] / 2) ** 2
lambda_gc = np.quantile(chi2, 0.5) / stats.chi2.ppf(0.5, 1)
print(f"Genomic inflation factor (lambda GC): {bl_round(lambda_gc, 2)}")
observed = -np.log10(np.sort(gwas["pvalue"]))
expected = -np.log10(np.arange(1, len(observed) + 1) / (len(observed) + 1))
fig, ax = plt.subplots(figsize=(6, 6))
ax.scatter(expected, observed, s=10)
ax.plot([0, expected.max()], [0, expected.max()], "r--", lw=0.8)
ax.set(xlabel="Expected -log10(p)", ylabel="Observed -log10(p)",
       title="QQ Plot - Observed vs Expected")
save_figure(fig, "qq_plot")

# ── Expression ────────────────────────────────────────────────────────

print("\n── Expression Visualization ──\n")

groups = pd.DataFrame({
    "control": [5.2, 4.8, 5.1, 4.9, 5.3, 5.0, 4.7, 5.4],
    "low_dose": [6.5, 7.1, 6.8, 6.3, 7.0, 6.6, 6.9, 7.2],
    "high_dose": [9.2, 8.8, 9.5, 9.0, 8.6, 9.3, 8.9, 9.1],
})
fig, ax = plt.subplots(figsize=(8, 5))
sns.violinplot(data=groups.melt(var_name="group"), x="group", y="value", ax=ax)
ax.set_title("Expression by Treatment Group")
save_figure(fig, "violin")

values = [2.1, 3.5, 4.2, 5.8, 6.1, 7.3, 3.8, 5.5, 4.9, 6.7, 3.2, 5.1, 4.5, 6.0, 7.8]
fig, ax = plt.subplots(figsize=(8, 5))
sns.kdeplot(values, ax=ax, fill=True)
ax.set_title("Expression Density")
save_figure(fig, "density")

expr = pd.read_csv("data/expression_matrix.csv", index_col="gene")
print(f"Expression matrix: {len(expr)} genes x {expr.shape[1]} tissues")
# Genes are the observations and tissues the features, as in BioLang's
# pca_plot (centred, not scaled)
pca = PCA(n_components=2)
pcs = pca.fit_transform(expr)
pc1, pc2 = pca.explained_variance_ratio_ * 100
print(f"PC1 explains {bl_round(pc1, 1)}% of the variance, PC2 {bl_round(pc2, 1)}%")
fig, ax = plt.subplots(figsize=(8, 6))
ax.scatter(pcs[:, 0], pcs[:, 1], s=30)
for gene, (a, b) in zip(expr.index, pcs):
    ax.annotate(gene, (a, b), fontsize=7)
ax.set(xlabel=f"PC1 ({pc1:.1f}%)", ylabel=f"PC2 ({pc2:.1f}%)",
       title="PCA — Genes by Tissue Profile")
save_figure(fig, "pca")

grid = sns.clustermap(expr, figsize=(8, 10), cmap="viridis")
grid.figure.suptitle("Hierarchical Clustering", y=1.0)
grid.savefig("figures/clustered_heatmap.svg", format="svg")
plt.close(grid.figure)
print("Saved figures/clustered_heatmap.svg")

# ── Clinical ──────────────────────────────────────────────────────────

print("\n── Clinical Visualization ──\n")

survival = pd.DataFrame({"time": [12, 24, 36, 8, 48, 15, 30, 20, 42, 6],
                         "event": [1, 1, 0, 1, 0, 1, 0, 1, 0, 1]})
fig, ax = plt.subplots(figsize=(8, 5))
KaplanMeierFitter().fit(survival["time"], survival["event"]).plot_survival_function(ax=ax)
ax.set(title="Overall Survival", xlabel="Time", ylabel="Survival probability")
save_figure(fig, "kaplan_meier")

predictions = pd.DataFrame({"score": [0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1],
                            "label": [1, 1, 0, 1, 0, 0, 0, 1, 0]})
roc_auc = roc_auc_score(predictions["label"], predictions["score"])
print(f"ROC AUC: {fmt(roc_auc)}")
fpr, tpr, _ = roc_curve(predictions["label"], predictions["score"])
fig, ax = plt.subplots(figsize=(6, 6))
ax.plot(fpr, tpr, lw=2, label=f"AUC = {roc_auc:.2f}")
ax.plot([0, 1], [0, 1], "k--", lw=0.8)
ax.set(xlabel="False Positive Rate", ylabel="True Positive Rate", title="Classifier Performance")
ax.legend()
save_figure(fig, "roc_curve")

studies = pd.DataFrame({
    "study": ["Smith 2020", "Jones 2021", "Chen 2022", "Patel 2023"],
    "effect": [1.5, 1.8, 1.2, 1.6],
    "ci_lower": [1.1, 1.3, 0.8, 1.2],
    "ci_upper": [2.0, 2.5, 1.8, 2.1],
})
fig, ax = plt.subplots(figsize=(8, 4))
y = np.arange(len(studies))[::-1]
ax.errorbar(studies["effect"], y, fmt="s", color="black", capsize=3,
            xerr=[studies["effect"] - studies["ci_lower"], studies["ci_upper"] - studies["effect"]])
ax.axvline(1.0, color="gray", ls="--", lw=0.8)
ax.set_xscale("log")
ax.set_yticks(y, studies["study"])
ax.set(xlabel="Effect size (log scale)", title="Meta-Analysis: Gene X Association")
save_figure(fig, "forest_plot")

# ── Genomic structure ─────────────────────────────────────────────────

print("\n── Genomic Structure Visualization ──\n")

bands = [(0, 25000000, "p13.3", "white"), (25000000, 43000000, "p11.2", "grey"),
         (43000000, 83257441, "q25.3", "white")]
fig, ax = plt.subplots(figsize=(10, 2))
for start, end, band, colour in bands:
    ax.add_patch(Rectangle((start, 0), end - start, 1, facecolor=colour, edgecolor="black"))
    ax.text((start + end) / 2, 1.2, band, ha="center", fontsize=8)
ax.set(xlim=(0, 83257441), ylim=(-0.2, 1.6), yticks=[], title="Chromosome 17")
save_figure(fig, "ideogram")

chromosomes = {"chr1": 248956422, "chr2": 242193529, "chr3": 198295559}
signal = [("chr1", 1000000, 2000000, 3.5), ("chr2", 500000, 1500000, 2.8),
          ("chr3", 2000000, 3000000, 4.1)]
total = sum(chromosomes.values())
angle_at, start = {}, 0.0
for chrom, length in chromosomes.items():
    angle_at[chrom] = start
    start += length / total * 2 * np.pi
fig, ax = plt.subplots(figsize=(6, 6), subplot_kw={"projection": "polar"})
for chrom, length in chromosomes.items():
    ax.bar(angle_at[chrom], 0.3, width=length / total * 2 * np.pi * 0.98, bottom=4,
           align="edge", label=chrom)
for chrom, s, e, value in signal:
    theta = angle_at[chrom] + s / total * 2 * np.pi
    ax.bar(theta, value / 4.1, width=max((e - s) / total * 2 * np.pi, 0.02), bottom=2.5,
           align="edge", color="black")
ax.set_axis_off()
ax.set_title("Genome-Wide View")
ax.legend(loc="center", fontsize=8)
save_figure(fig, "circos")

mutations = pd.DataFrame({"position": [248, 273, 175, 245, 282], "count": [45, 38, 30, 25, 18],
                          "label": ["R248W", "R273H", "R175H", "G245S", "R282W"]})
fig, ax = plt.subplots(figsize=(10, 4))
ax.vlines(mutations["position"], 0, mutations["count"], color="grey")
ax.scatter(mutations["position"], mutations["count"], s=60, zorder=3)
for _, m in mutations.iterrows():
    ax.annotate(m["label"], (m["position"], m["count"] + 1.5), ha="center", fontsize=8)
ax.set(xlabel="Protein position", ylabel="Mutation count", title="TP53 Hotspot Mutations")
save_figure(fig, "lollipop")

# ── Sequences ─────────────────────────────────────────────────────────

print("\n── Sequence Visualization ──\n")

import logomaker  # noqa: E402

sequences = ["TATAAAGC", "TATAATGC"] * 4
fig, ax = plt.subplots(figsize=(8, 3))
logomaker.Logo(logomaker.alignment_to_matrix(sequences, to_type="information"), ax=ax)
ax.set(title="TATA Box Motif", ylabel="Information (bits)")
save_figure(fig, "sequence_logo")

newick = "((Human:0.1,Chimp:0.12):0.08,(Mouse:0.25,Rat:0.23):0.15,Zebrafish:0.45);"
fig, ax = plt.subplots(figsize=(7, 4))
Phylo.draw(Phylo.read(io.StringIO(newick), "newick"), axes=ax, do_show=False)
ax.set_title("Species Phylogeny")
save_figure(fig, "phylo_tree")

# ── Specialized genomic plots ─────────────────────────────────────────

print("\n── Specialized Genomic Plots ──\n")

sets = {
    "Experiment A": {"BRCA1", "TP53", "EGFR", "MYC", "KRAS"},
    "Experiment B": {"TP53", "EGFR", "PTEN", "RB1", "MYC"},
    "Experiment C": {"BRCA1", "MYC", "APC", "PTEN", "TP53"},
}
names = list(sets)
fig, ax = plt.subplots(figsize=(6, 6))
centres = [(-0.6, 0.35), (0.6, 0.35), (0.0, -0.6)]
for (cx, cy), name in zip(centres, names):
    ax.add_patch(Circle((cx, cy), 1.0, alpha=0.3))
    ax.text(cx * 1.9, cy * 1.9 + (0.25 if cy > 0 else -0.25), name, ha="center")
a, b, c = (sets[n] for n in names)
regions = {(-1.0, 0.6): a - b - c, (1.0, 0.6): b - a - c, (0.0, -1.1): c - a - b,
           (0.0, 0.75): (a & b) - c, (-0.6, -0.35): (a & c) - b, (0.6, -0.35): (b & c) - a,
           (0.0, 0.0): a & b & c}
for (px, py), members in regions.items():
    ax.text(px, py, str(len(members)), ha="center", va="center")
ax.set(xlim=(-2.2, 2.2), ylim=(-2.2, 2.2), aspect="equal", title="Gene Overlap Across Experiments")
ax.set_axis_off()
save_figure(fig, "venn")

# Upset: one bar per exact combination of sets a gene belongs to
membership = {}
for gene in sorted(a | b | c):
    key = tuple(name for name in names if gene in sets[name])
    membership[key] = membership.get(key, 0) + 1
combos = sorted(membership.items(), key=lambda kv: -kv[1])
fig, (top, bottom) = plt.subplots(2, 1, figsize=(8, 5), sharex=True,
                                  gridspec_kw={"height_ratios": [3, 1]})
top.bar(range(len(combos)), [n for _, n in combos], color="black")
top.set(ylabel="Intersection size", title="Set Intersections")
for i, (key, _) in enumerate(combos):
    for j, name in enumerate(names):
        bottom.scatter(i, j, color="black" if name in key else "lightgrey", s=40)
bottom.set_yticks(range(len(names)), names)
save_figure(fig, "upset")

alterations = pd.DataFrame({
    "sample": ["sample1", "sample2", "sample4", "sample2", "sample3", "sample1", "sample4"],
    "gene": ["TP53", "TP53", "TP53", "KRAS", "KRAS", "EGFR", "EGFR"],
    "type": ["Missense", "Nonsense", "Missense", "Missense", "Missense", "Amplification",
             "Deletion"],
})
samples = sorted(alterations["sample"].unique())
genes = list(dict.fromkeys(alterations["gene"]))
colours = {"Missense": "green", "Nonsense": "black", "Amplification": "red", "Deletion": "blue"}
fig, ax = plt.subplots(figsize=(6, 3))
for i, gene in enumerate(genes):
    for j, sample in enumerate(samples):
        ax.add_patch(Rectangle((j, i), 0.9, 0.9, color="#eeeeee"))
for _, alt in alterations.iterrows():
    ax.add_patch(Rectangle((samples.index(alt["sample"]), genes.index(alt["gene"])), 0.9, 0.9,
                           color=colours[alt["type"]]))
ax.set(xlim=(0, len(samples)), ylim=(0, len(genes)), title="Mutation Landscape")
ax.set_xticks(np.arange(len(samples)) + 0.45, samples)
ax.set_yticks(np.arange(len(genes)) + 0.45, genes)
save_figure(fig, "oncoprint")

# ── RNA-seq ───────────────────────────────────────────────────────────

print("\n── RNA-seq Specific Plots ──\n")

junctions = [(43100000, 43105000, 25), (43105000, 43110000, 18), (43100000, 43110000, 5)]
fig, ax = plt.subplots(figsize=(10, 4))
for k, (start, end, count) in enumerate(junctions):
    ax.add_patch(Arc(((start + end) / 2, 0), end - start, 2 * (1 + k), theta1=0 if k < 2 else 180,
                     theta2=180 if k < 2 else 360, lw=1 + count / 10))
    ax.text((start + end) / 2, (1 + k) if k < 2 else -(1 + k), str(count), ha="center")
ax.set(xlim=(43099000, 43111000), ylim=(-4, 4), yticks=[], title="Splice Junctions — BRCA1")
save_figure(fig, "sashimi")

contacts = np.array([[100, 50, 20, 5], [50, 100, 40, 10], [20, 40, 100, 30], [5, 10, 30, 100]])
fig, ax = plt.subplots(figsize=(5, 4))
fig.colorbar(ax.imshow(contacts, cmap="Reds"))
ax.set_title("Chromatin Contacts")
save_figure(fig, "hic_map")

# ── Additional genomic plots ──────────────────────────────────────────

print("\n── Additional Genomic Plots ──\n")

cnv = [("chr1", 1000000, 5000000, 0.5), ("chr1", 5000000, 10000000, -0.8),
       ("chr2", 2000000, 8000000, 1.2), ("chr3", 1000000, 6000000, -0.3)]
fig, axes = plt.subplots(1, 3, figsize=(10, 3), sharey=True)
for ax, chrom in zip(axes, ["chr1", "chr2", "chr3"]):
    for c, start, end, ratio in cnv:
        if c == chrom:
            ax.hlines(ratio, start, end, color="red" if ratio > 0 else "blue", lw=3)
    ax.axhline(0, color="grey", lw=0.5)
    ax.set_xlabel(chrom)
axes[0].set_ylabel("log2 ratio")
fig.suptitle("Copy Number Alterations")
save_figure(fig, "cnv_plot")

positions = pd.DataFrame({"chrom": ["chr1", "chr1", "chr1", "chr1", "chr2", "chr2"],
                          "pos": [100000, 100050, 100120, 500000, 200000, 800000]})
# Distance from each mutation to the one before it on the same chromosome
positions["distance"] = positions.groupby("chrom")["pos"].diff()
shown = positions.dropna()
fig, ax = plt.subplots(figsize=(8, 4))
ax.scatter(range(len(shown)), np.log10(shown["distance"]),
           c=np.where(shown["chrom"] == "chr1", "tab:blue", "tab:orange"))
ax.set(xlabel="Mutation (genome order)", ylabel="log10(distance to previous)",
       title="Mutation Clustering")
save_figure(fig, "rainfall")

print("\n" + "=" * 60)
print("Day 19 complete!")
print("Saved SVG figures for 21 bio visualization functions to figures/.")
print("=" * 60)
