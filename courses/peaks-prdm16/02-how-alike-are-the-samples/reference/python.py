"""The same question with PyDESeq2, the Python version of DESeq2, scikit-learn and matplotlib.

Each plot is drawn as the course's ggplot and pheatmap draw it, so they can be laid side by side.
"""
import matplotlib
matplotlib.use("svg")
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from scipy.cluster.hierarchy import dendrogram, linkage
from sklearn.decomposition import PCA

plt.rcParams.update({"svg.hashsalt": "lesson", "svg.fonttype": "none", "font.family": "Arial", "font.size": 11})
# ggplot's colours for two groups and for three, pheatmap's colours for the genotypes, and the course's six YlOrRd.
TWO = ["#F8766D", "#00BFC4"]
THREE = ["#F8766D", "#00BA38", "#619CFF"]
GENOTYPES = {"cKO": "#00DAE0", "WT": "#FF9289"}
YL_OR_RD = ["#FFFFB2", "#FED976", "#FEB24C", "#FD8D3C", "#F03B20", "#BD0026"]


def bw(axes, grid=True):
    """ggplot's theme_bw: a white panel in a dark border, with or without its grey grid."""
    for side in axes.spines.values():
        side.set_color("#333333")
    if grid:
        axes.grid(color="#EBEBEB")
        axes.set_axisbelow(True)


def heatmap(alike, genotypes, file):
    """pheatmap(alike, color = YlOrRd, annotation = meta): rows and columns clustered,
    complete linkage of Euclidean distances, each column's genotype in a bar above it."""
    tree = linkage(alike.values, "complete")
    figure = plt.figure(figsize=(7, 6))
    top = figure.add_axes([0.2, 0.81, 0.5, 0.12])
    bar = figure.add_axes([0.2, 0.77, 0.5, 0.03])
    side = figure.add_axes([0.05, 0.2, 0.14, 0.56])
    cells = figure.add_axes([0.2, 0.2, 0.5, 0.56])
    key = figure.add_axes([0.85, 0.5, 0.025, 0.26])
    order = dendrogram(tree, ax=top, color_threshold=0, above_threshold_color="black", no_labels=True)["leaves"]
    dendrogram(tree, ax=side, orientation="left", color_threshold=0, above_threshold_color="black", no_labels=True)
    side.invert_yaxis()
    for axes in (top, side):
        axes.set_axis_off()
    names = alike.index[order]
    bar.imshow([[matplotlib.colors.to_rgb(GENOTYPES[genotypes[n]]) for n in names]], aspect="auto")
    bar.set_axis_off()
    image = cells.imshow(alike.loc[names, names], cmap=ListedColormap(YL_OR_RD), aspect="auto")
    cells.set_xticks(range(len(names)), names, rotation=90)
    cells.set_yticks(range(len(names)), names)
    cells.yaxis.tick_right()
    cells.tick_params(length=0)
    cells.set_xticks([x - 0.5 for x in range(1, len(names))], minor=True)
    cells.set_yticks([x - 0.5 for x in range(1, len(names))], minor=True)
    cells.grid(which="minor", color="#999999", linewidth=0.5)
    figure.colorbar(image, cax=key)
    handles = [matplotlib.patches.Patch(color=c, label=g) for g, c in GENOTYPES.items()]
    figure.legend(handles=handles, title="genotype", loc="upper left", bbox_to_anchor=(0.83, 0.95), frameon=False)
    figure.savefig(file)
    plt.close(figure)


def rank_plot(peaks, title, file):
    """Each replicate's enrichment against its rank, with the course's dashed red line at 4."""
    figure, axes = plt.subplots(figsize=(7, 5))
    for (reps, one), colour in zip(peaks.groupby("reps", sort=True), THREE):
        axes.plot(one["peak_rank"], one["peak_enrichment"], color=colour, label=reps, linewidth=1.07)
    axes.axhline(4, color="red", linestyle="--")
    axes.set_title(title)
    axes.set_xlabel("Peak rank")
    axes.set_ylabel("Peak enrichment")
    bw(axes, grid=False)
    axes.legend(loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
    figure.tight_layout()
    figure.savefig(file)
    plt.close(figure)


if __name__ == "__main__":
    # Read the reads in bins of the genome.
    raw = pd.read_csv("data/multiBAMsummary_noinput.tab.gz", sep="\t")
    names = ["cKO_1", "cKO_2", "cKO_3", "WT_1", "WT_2", "WT_3"]
    counts = raw[[f"'{n}'" for n in names]].set_axis(names, axis=1)
    counts.index = raw.iloc[:, 0].astype(str) + ":" + raw["'start'"].astype(str)
    counts = counts.astype(int)
    genotype = pd.DataFrame({"genotype": [n.split("_")[0] for n in names]}, index=names)
    print(f"bins {len(counts)} samples {len(names)}")

    # Where does each sample sit on the principal components?
    dds = DeseqDataSet(counts=counts.T, metadata=genotype, design="~genotype",
                       inference=DefaultInference(n_cpus=1), quiet=True)
    dds.vst(use_design=False)
    level = pd.DataFrame(dds.layers["vst_counts"].T, index=counts.index, columns=names)
    pca = PCA()
    scores = pca.fit_transform(level.T.values)
    share = pca.explained_variance_ratio_
    print(f"PC1 {share[0] * 100:.1f}% PC2 {share[1] * 100:.1f}%")
    places = pd.DataFrame({"sample": names, "genotype": genotype["genotype"].values,
                           "PC1": scores[:, 0], "PC2": scores[:, 1]})
    # The sign of a component means nothing: turn PC1 so that WT_3 is positive, and PC2 so that WT_1 is.
    if places.loc[5, "PC1"] < 0:
        places["PC1"] = -places["PC1"]
    if places.loc[3, "PC2"] < 0:
        places["PC2"] = -places["PC2"]
    for s in places.itertuples():
        print(f"{s.sample} {s.PC1:.2f} {s.PC2:.2f}")
    figure, axes = plt.subplots(figsize=(7, 5))
    # ggplot orders the groups as R sorts text, cKO before WT; Python would put WT first.
    for g, colour in zip(("cKO", "WT"), TWO):
        one = places[places["genotype"] == g]
        axes.scatter(one["PC1"], one["PC2"], color=colour, label=g)
        for s in one.itertuples():
            axes.annotate(s.sample, (s.PC1, s.PC2), xytext=(6, 6), textcoords="offset points", color=colour)
    span = places["PC1"].max() - places["PC1"].min()
    axes.set_xlim(places["PC1"].min() - 0.3 * span, places["PC1"].max() + 0.3 * span)
    axes.set_xlabel(f"PC1 ({share[0] * 100:.0f}% of variance)", fontsize=16.5)
    axes.set_ylabel(f"PC2 ({share[1] * 100:.0f}% of variance)", fontsize=16.5)
    axes.tick_params(labelsize=13.75)
    bw(axes)
    axes.legend(title="genotype", loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
    figure.tight_layout()
    figure.savefig("pca.svg")
    plt.close(figure)

    # How alike is every pair of samples?
    alike = level.corr()
    least = min(alike.loc[a, b] for a in names for b in names if a != b and a.split("_")[0] == b.split("_")[0])
    print(f"least alike in a group: {least:.4f}")
    heatmap(alike, genotype["genotype"].to_dict(), "heatmap.svg")

    # How strong are each sample's peaks?
    samples = [f"{g}_H3K27ac_ChIPseq_REP{r}" for g in ("cKO", "WT") for r in (1, 2, 3)]
    ranked = []
    for s in samples:
        peaks = pd.read_csv(f"data/{s}_peaks.narrowPeak.gz", sep="\t", header=None)
        one = pd.DataFrame({"reps": s, "peak_enrichment": peaks[6], "peak_rank": peaks[6].rank(ascending=False)})
        ranked.append(one.sort_values("peak_rank", kind="stable"))
    every = pd.concat(ranked, ignore_index=True)
    rank_plot(every[every["reps"].str.startswith("WT")], "WT samples", "wt_rank.svg")
    rank_plot(every[every["reps"].str.startswith("cKO")], "cKO samples", "cko_rank.svg")
    strength = pd.DataFrame([{
        "sample": s, "genotype": s.split("_")[0], "peaks": len(one),
        "median_enrichment": one["peak_enrichment"].median(), "above_4": int((one["peak_enrichment"] >= 4).sum()),
    } for s, one in zip(samples, ranked)])
    for s in strength.itertuples():
        print(f"{s.sample} peaks {s.peaks} median {s.median_enrichment:.2f} at least 4: {s.above_4}")

    # How are the enrichments spread in each genotype?
    middle = ranked[-1]["peak_enrichment"].median()
    print(f"median line at {middle:.4f}")
    every["genotype"] = every["reps"].str.split("_").str[0]
    # ggplot's stat_bin with 30 bins: centred so the first bin holds the smallest value at its middle.
    low, high = every["peak_enrichment"].min(), every["peak_enrichment"].max()
    width = (high - low) / 29
    edges = low - width / 2 + width * np.arange(31)
    figure, axes = plt.subplots(figsize=(7, 5))
    axes.hist([every.loc[every["genotype"] == g, "peak_enrichment"] for g in ("WT", "cKO")], bins=edges,
              stacked=True, color=[TWO[1], TWO[0]], label=["WT", "cKO"])
    axes.axvline(middle, color="black", linestyle="--")
    axes.axvline(4, color="red", linestyle="--")
    axes.set_title("Histogram of peak enrichment values")
    axes.set_xlabel("Peak enrichment")
    axes.set_ylabel("count")
    bw(axes, grid=False)
    handles, labels = axes.get_legend_handles_labels()
    axes.legend(handles[::-1], labels[::-1], loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
    figure.tight_layout()
    figure.savefig("histogram.svg")
    plt.close(figure)

    # Save the results.
    places.to_csv("pca.csv", index=False)
    alike.rename_axis("sample").to_csv("correlation.csv")
    strength.to_csv("enrichment.csv", index=False)
    level.rename_axis("bin").to_csv("vst.csv")
    print("saved pca.csv correlation.csv enrichment.csv vst.csv")
