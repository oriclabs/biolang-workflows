"""The same quality checks with PyDESeq2 for the size factors and the variance
stabilising transformation, and pandas, numpy, scipy, scikit-learn and
matplotlib for the rest.

Biopython has no RNA-seq tools, so there is no Biopython version of this lesson.
"""
import matplotlib
matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import pdist, squareform
from sklearn.decomposition import PCA

GROUPS = ["Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8"]
HUES = ["#F8766D", "#B79F00", "#00BA38", "#00BFC4", "#619CFF", "#F564E3"]


def save(fig, file):
    fig.savefig(file, format="svg")
    plt.close(fig)


if __name__ == "__main__":
    counts_all = pd.read_csv("data/GSE96870_counts_cerebellum.csv.gz", index_col=0)
    samples = pd.read_csv("data/GSE96870_coldata_cerebellum.csv", index_col=0)
    genes_info = pd.read_csv("data/GSE96870_rowranges.tsv.gz", sep="\t", index_col="gene")
    print(f"genes {len(counts_all)} samples {len(samples)}")

    # Put the samples in order and name them.
    print(f"every sample has counts: {str(samples.index.isin(counts_all.columns).all()).lower()}")
    samples["Label"] = samples["sex"] + "_" + samples["time"] + "_" + samples["mouse"].astype(str)
    samples["Group"] = samples["sex"] + "_" + samples["time"]
    samples = samples.iloc[np.argsort([GROUPS.index(g) for g in samples["Group"]], kind="stable")]
    names = list(samples.index)
    labels = list(samples["Label"])

    # Leave out genes with too few reads.
    total = counts_all[names].sum(axis=1)
    counts = counts_all.loc[total > 5, names]
    print(f"genes with more than 5 reads: {len(counts)}")
    print(f"more than 10: {(total > 10).sum()}, more than 20: {(total > 20).sum()}")
    kinds = genes_info.loc[counts.index, "gbkey"].value_counts().sort_index()
    for kind, n in kinds.items():
        print(f"  {kind}: {n}")

    # Compare the library sizes.
    lib = counts.sum(axis=0)
    fig, ax = plt.subplots(figsize=(7, 7))
    colour = {g: h for g, h in zip(GROUPS, HUES)}
    ax.bar(labels, lib / 1e6, color=[colour[g] for g in samples["Group"]])
    ax.set_xlabel("Sample")
    ax.set_ylabel("Total count in millions")
    ax.tick_params(axis="x", labelrotation=45)
    plt.setp(ax.get_xticklabels(), ha="right")
    for g in GROUPS:
        ax.bar([labels[0]], [0], color=colour[g], label=g)
    ax.legend(title="Group", loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
    fig.tight_layout()
    save(fig, "lib_size.svg")
    print(f"library sizes from {lib.min() / 1e6:.1f} to {lib.max() / 1e6:.1f} million")

    # Work out the size factors.
    dds = DeseqDataSet(counts=counts.T, metadata=samples[["sex", "time"]], design="~sex + time",
                       inference=DefaultInference(n_cpus=1), quiet=True)
    dds.fit_size_factors()
    factors = pd.Series(dds.obs["size_factors"].to_numpy(), index=names)
    print("size factors " + " ".join(f"{f:.4f}" for f in factors))
    fig, ax = plt.subplots(figsize=(7, 7))
    for g in GROUPS:
        part = samples["Group"] == g
        ax.scatter(lib[part.to_numpy()], factors[part.to_numpy()], s=150, color=colour[g], label=g)
    ax.set_xlabel("Library size")
    ax.set_ylabel("Size factor")
    ax.legend(title="Group", loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
    fig.tight_layout()
    save(fig, "size_factors.svg")

    # See how the spread grows with the mean.
    # As vsn's meanSdPlot: hexagons of genes and the running median in red.
    def mean_sd(values, file):
        mean = values.mean(axis=1).to_numpy()
        sd = values.std(axis=1, ddof=1).to_numpy()
        ranked = sd[np.argsort(mean, kind="stable")]
        n = len(mean)
        rank = np.arange(1, n + 1) / n
        mids = np.arange(1, 40) * 0.025
        line = [np.median(ranked[np.abs(rank - m) <= 0.05]) for m in mids]
        fig, ax = plt.subplots(figsize=(7, 7))
        cells = ax.hexbin(mean, sd, gridsize=50, bins="log", cmap="Blues", mincnt=1)
        ax.plot(np.quantile(mean, mids), line, color="red")
        fig.colorbar(cells, ax=ax, label="count")
        ax.set_xlabel("mean")
        ax.set_ylabel("sd")
        save(fig, file)

    mean_sd(counts, "mean_sd_raw.svg")
    dds.vst(use_design=False)
    level = pd.DataFrame(dds.layers["vst_counts"].T, index=counts.index, columns=names)
    mean_sd(level, "mean_sd_vst.svg")

    # Measure how far apart the samples are.
    flat = pdist(level.T.to_numpy())
    apart = squareform(flat)
    tree = linkage(flat, "complete")
    fig = plt.figure(figsize=(7, 7))
    top = fig.add_axes([0.1, 0.8, 0.6, 0.12])
    order = dendrogram(tree, ax=top, no_labels=True, color_threshold=0, above_threshold_color="black")["leaves"]
    top.axis("off")
    left = fig.add_axes([0.0, 0.2, 0.1, 0.6])
    dendrogram(tree, ax=left, orientation="left", no_labels=True, color_threshold=0, above_threshold_color="black")
    left.invert_yaxis()
    left.axis("off")
    body = fig.add_axes([0.1, 0.2, 0.6, 0.6])
    blues = LinearSegmentedColormap.from_list("blues", ["#F7FBFF", "#DEEBF7", "#C6DBEF", "#9ECAE1", "#6BAED6",
                                                        "#4292C6", "#2171B5", "#08519C", "#08306B"])
    shown = body.imshow(apart[np.ix_(order, order)], cmap=blues, aspect="auto")
    body.set_xticks(range(len(order)), [labels[i] for i in order], rotation=90, fontsize=8)
    body.set_yticks(range(len(order)), [labels[i] for i in order], fontsize=8)
    body.yaxis.tick_right()
    marks = fig.add_axes([0.1, 0.15, 0.6, 0.04])
    sex = {"Female": "red", "Male": "blue"}
    day = {"Day0": "yellow", "Day4": "forestgreen", "Day8": "#A020F0"}
    for x, i in enumerate(order):
        marks.add_patch(plt.Rectangle((x, 1), 1, 1, color=sex[samples["sex"].iloc[i]]))
        marks.add_patch(plt.Rectangle((x, 0), 1, 1, color=day[samples["time"].iloc[i]]))
    marks.set_xlim(0, len(order))
    marks.set_ylim(0, 2)
    marks.axis("off")
    fig.colorbar(shown, cax=fig.add_axes([0.86, 0.5, 0.03, 0.2]), label="Euclidean distance")
    save(fig, "distances.svg")
    masked = apart + np.diag(np.full(len(names), np.inf))
    nearest = masked.argmin(axis=1)
    group = samples["Group"].to_numpy()
    print(f"samples whose nearest is of their own group: {(group == group[nearest]).sum()} of {len(names)}")

    # Find the main directions of variation.
    # As DESeq2's plotPCA: the 500 genes that vary most, centred.
    def top_pca(values):
        top = values.loc[values.var(axis=1).sort_values(ascending=False).index[:500]]
        model = PCA(n_components=2).fit(top.T.to_numpy())
        scores = model.transform(top.T.to_numpy())
        # Turn each component so Female_Day0_9 lies below and left, as in the course.
        first = labels.index("Female_Day0_9")
        scores = scores * np.where(scores[first] > 0, -1.0, 1.0)
        return scores, model.explained_variance_ratio_

    scores, share = top_pca(level)
    print(f"PC1 {share[0] * 100:.1f}% PC2 {share[1] * 100:.1f}% of the variance")

    def pca_plot(scores, share, colours, legend, file, shapes=None, title=None):
        fig, ax = plt.subplots(figsize=(7, 7))
        marker = {"Day0": "o", "Day4": "^", "Day8": "s"}
        for i in range(len(names)):
            ax.scatter(scores[i, 0], scores[i, 1], s=150, color=colours[i],
                       marker=marker[shapes[i]] if shapes is not None else "o")
        ax.set_aspect("equal")
        ax.set_xlabel(f"PC1: {round(share[0] * 100)}% variance")
        ax.set_ylabel(f"PC2: {round(share[1] * 100)}% variance")
        ax.grid(color="#EBEBEB")
        for side in ax.spines.values():
            side.set_visible(False)
        if legend is not None:
            legend(ax)
        save(fig, file)

    def keys(entries, title):
        def draw(ax):
            handles = [plt.Line2D([], [], color=c, marker=m, linestyle="", markersize=10) for _, c, m in entries]
            ax.legend(handles, [n for n, _, _ in entries], title=title, loc="center left",
                      bbox_to_anchor=(1, 0.5), frameon=False)
        return draw

    days = list(samples["time"])
    sex_colour = [{"Male": "blue", "Female": "red"}[s] for s in samples["sex"]]
    pca_plot(scores, share, sex_colour, keys([("Female", "red", "o"), ("Male", "blue", "o"),
                                              ("Day0", "black", "o"), ("Day4", "black", "^"), ("Day8", "black", "s")],
                                             "sex, time"), "pca.svg", shapes=days)
    shuffle = [9, 4, 7, 1, 2, 22, 12, 3, 18, 10, 6, 21, 17, 20, 19, 13, 14, 5, 11, 16, 8, 15]
    shuffled = [days[i - 1] for i in shuffle]
    letter = {g: f"sample{c}" for g, c in zip(GROUPS, "ABCDEF")}
    donor_colour = [HUES[GROUPS.index(g)] for g in samples["Group"]]
    pca_plot(scores, share, donor_colour, keys([(letter[g], h, "o") for g, h in zip(GROUPS, HUES)], "sample"),
             "pca_exercise.svg", shapes=shuffled)

    # Colour the samples by library size.
    def by_size(scores, share, file):
        size = (lib / 1e6).to_numpy()
        fig, ax = plt.subplots(figsize=(7, 7))
        shown = ax.scatter(scores[:, 0], scores[:, 1], c=size, cmap="viridis", s=150)
        ax.set_aspect("equal")
        ax.set_xlabel(f"PC1: {round(share[0] * 100)}% variance")
        ax.set_ylabel(f"PC2: {round(share[1] * 100)}% variance")
        ax.grid(color="#EBEBEB")
        for side in ax.spines.values():
            side.set_visible(False)
        fig.colorbar(shown, ax=ax, shrink=0.4, label="Total count in millions")
        save(fig, file)

    by_size(scores, share, "pca_lib.svg")
    raw_scores, raw_share = top_pca(counts)
    print(f"raw counts: PC1 {raw_share[0] * 100:.1f}% PC2 {raw_share[1] * 100:.1f}%")
    by_size(raw_scores, raw_share, "pca_lib_counts.svg")

    # Save the results.
    pd.DataFrame({"sample": names, "label": labels, "group": samples["Group"].to_numpy(),
                  "lib_size_millions": (lib / 1e6).to_numpy(), "size_factor": factors.to_numpy(),
                  "PC1": scores[:, 0], "PC2": scores[:, 1]}).to_csv("samples.csv", index=False)
    pd.DataFrame({"gbkey": kinds.index, "genes": kinds.to_numpy()}).to_csv("gene_types.csv", index=False)
    print("saved samples.csv, gene_types.csv and the plots")
