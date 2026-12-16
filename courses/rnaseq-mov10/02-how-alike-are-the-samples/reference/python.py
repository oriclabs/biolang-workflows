"""The same question with PyDESeq2, the Python version of DESeq2, and scikit-learn.

Biopython has no RNA-seq tools, so there is no Biopython version of this lesson.
"""
import matplotlib
matplotlib.use("svg")
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from matplotlib.colors import ListedColormap
from scipy.cluster.hierarchy import dendrogram, linkage
from sklearn.decomposition import PCA

# Drawn as DESeq2's plotPCA and pheatmap draw, so the plots can be laid side by side:
# ggplot's colours for the groups in sorted order, and pheatmap's 100 red-yellow-blue colours.
GGPLOT = ["#F8766D", "#00BA38", "#619CFF"]
# pheatmap's colours for the groups above the columns, and the course's six blues.
PHEATMAP_GROUPS = {"control": "#00D65C", "knockdown": "#FF9289", "overexpression": "#82B7FF"}
BLUES = ["#EFF3FF", "#C6DBEF", "#9ECAE1", "#6BAED6", "#3182BD", "#08519C"]
STOPS = ["#4575B4", "#91BFDB", "#E0F3F8", "#FFFFBF", "#FEE090", "#FC8D59", "#D73027"]


def pheatmap_colours():
    """colorRampPalette(rev(brewer.pal(7, "RdYlBu")))(100), as R works it out."""
    rgb = [[int(c[i:i + 2], 16) for i in (1, 3, 5)] for c in STOPS]
    at = [k * (1 / 6) for k in range(6)] + [1.0]
    out = []
    for i in range(100):
        x = 1.0 if i == 99 else i * (1 / 99)
        k = min(max(j for j in range(7) if at[j] <= x), 5)
        f = (x - at[k]) / (at[k + 1] - at[k])
        out.append([int(a + (b - a) * f) / 255 for a, b in zip(rgb[k], rgb[k + 1])])
    return ListedColormap(out)


def ggplot_points(places, x, y, xlabel, ylabel, file):
    """Points coloured by group on ggplot's grey panel, as ggplot draws them."""
    figure, axes = plt.subplots(figsize=(6, 4))
    axes.set_facecolor("#EBEBEB")
    axes.grid(color="white")
    axes.set_axisbelow(True)
    for (group, points), colour in zip(places.groupby("group"), GGPLOT):
        axes.scatter(points[x], points[y], label=group, color=colour)
    axes.set_xlabel(xlabel)
    axes.set_ylabel(ylabel)
    axes.legend(title="group", loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
    figure.tight_layout()
    figure.savefig(file)


def heatmap(alike, groups, file, colours=None, borders=True):
    """pheatmap(alike, annotation = meta): rows and columns clustered, complete
    linkage of Euclidean distances, each column's group in a bar above it."""
    tree = linkage(alike.values, "complete")
    figure = plt.figure(figsize=(7, 7))
    top = figure.add_axes([0.25, 0.81, 0.5, 0.12])
    bar = figure.add_axes([0.25, 0.77, 0.5, 0.03])
    side = figure.add_axes([0.08, 0.2, 0.15, 0.56])
    cells = figure.add_axes([0.25, 0.2, 0.5, 0.56])
    key = figure.add_axes([0.9, 0.55, 0.025, 0.2])
    order = dendrogram(tree, ax=top, color_threshold=0, above_threshold_color="black", no_labels=True)["leaves"]
    dendrogram(tree, ax=side, orientation="left", color_threshold=0, above_threshold_color="black", no_labels=True)
    side.invert_yaxis()
    for axes in (top, side):
        axes.set_axis_off()
    names = alike.index[order]
    bar.imshow([[matplotlib.colors.to_rgb(PHEATMAP_GROUPS[groups[n]]) for n in names]], aspect="auto")
    bar.set_axis_off()
    cmap = ListedColormap(colours) if colours else pheatmap_colours()
    image = cells.imshow(alike.loc[names, names], cmap=cmap, aspect="auto")
    cells.set_xticks(range(len(names)), names, rotation=90)
    cells.set_yticks(range(len(names)), names)
    cells.yaxis.tick_right()
    cells.tick_params(length=0)
    cells.set_xticks([x - 0.5 for x in range(1, len(names))], minor=True)
    cells.set_yticks([x - 0.5 for x in range(1, len(names))], minor=True)
    if borders:
        cells.grid(which="minor", color="#999999", linewidth=0.5)
    figure.colorbar(image, cax=key)
    handles = [matplotlib.patches.Patch(color=c, label=g) for g, c in PHEATMAP_GROUPS.items()]
    figure.legend(handles=handles, title="group", loc="upper left", bbox_to_anchor=(0.88, 0.95), frameon=False)
    figure.savefig(file)

if __name__ == "__main__":
    counts = pd.read_csv("data/GSE50499_GEO_Ceman_counts.txt.gz", sep="\t", index_col=0)
    samples = pd.DataFrame({"group": ["knockdown"] * 2 + ["overexpression"] * 3 + ["control"] * 3},
                           index=counts.columns)
    print(f"genes {len(counts)} samples {len(samples)}")

    # Put the counts on a scale where a gene's spread does not grow with its level.
    dds = DeseqDataSet(counts=counts.T, metadata=samples, design="~group",
                       inference=DefaultInference(n_cpus=1), quiet=True)
    dds.vst(use_design=False)
    level = pd.DataFrame(dds.layers["vst_counts"].T, index=counts.index, columns=counts.columns)

    # The principal components of the 500 genes that vary the most.
    top = level.loc[level.var(axis=1).sort_values(ascending=False).index[:500]]
    pca = PCA()
    scores = pca.fit_transform(top.T.values)
    share = pca.explained_variance_ratio_
    print(f"PC1 {share[0] * 100:.1f}% PC2 {share[1] * 100:.1f}%")
    places = pd.DataFrame({"sample": counts.columns, "group": samples["group"].values,
                           "PC1": scores[:, 0], "PC2": scores[:, 1]})
    # The sign of a component means nothing: turn each so that OE.1 is positive.
    for pc in ("PC1", "PC2"):
        if places.loc[places["sample"] == "OE.1", pc].iloc[0] < 0:
            places[pc] = -places[pc]
    for s in places.itertuples():
        print(f"{s.sample} {s.group} {s.PC1:.2f} {s.PC2:.2f}")
    ggplot_points(places, "PC1", "PC2", f"PC1: {share[0] * 100:.0f}% variance",
                  f"PC2: {share[1] * 100:.0f}% variance", "pca.svg")

    # The third and fourth components, over all genes.
    every = PCA()
    all_scores = every.fit_transform(level.T.values)
    more = every.explained_variance_ratio_
    print(f"PC3 {more[2] * 100:.1f}% PC4 {more[3] * 100:.1f}%")
    further = pd.DataFrame({"sample": counts.columns, "group": samples["group"].values,
                            "PC3": all_scores[:, 2], "PC4": all_scores[:, 3]})
    for pc in ("PC3", "PC4"):
        if further.loc[further["sample"] == "OE.1", pc].iloc[0] < 0:
            further[pc] = -further[pc]
    ggplot_points(further, "PC3", "PC4", "PC3", "PC4", "pca34.svg")

    # How alike is every pair of samples, over all genes?
    alike = level.corr()
    least = min(alike.loc[a, b] for a in alike.index for b in alike.columns
                if a != b and samples.loc[a, "group"] == samples.loc[b, "group"])
    print(f"least alike in a group: {least:.4f}")
    groups = samples["group"].to_dict()
    heatmap(alike, groups, "heatmap.svg")
    heatmap(alike, groups, "heatmap_blues.svg", colours=BLUES, borders=False)

    # Save the results.
    places.to_csv("pca.csv", index=False)
    further.to_csv("pca34.csv", index=False)
    alike.rename_axis("sample").to_csv("correlation.csv")
    level.rename_axis("gene").to_csv("vst.csv")
    print("saved pca.csv pca34.csv correlation.csv vst.csv pca.svg pca34.svg heatmap.svg heatmap_blues.svg")
