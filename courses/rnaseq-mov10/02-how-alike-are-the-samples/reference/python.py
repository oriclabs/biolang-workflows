"""The same question with PyDESeq2, the Python version of DESeq2, and scikit-learn.

Biopython has no RNA-seq tools, so there is no Biopython version of this lesson.
"""
import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from scipy.cluster.hierarchy import leaves_list, linkage
from sklearn.decomposition import PCA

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
    figure, axes = plt.subplots()
    for group, points in places.groupby("group"):
        axes.scatter(points["PC1"], points["PC2"], label=group)
    axes.set_xlabel(f"PC1: {share[0] * 100:.0f}% variance")
    axes.set_ylabel(f"PC2: {share[1] * 100:.0f}% variance")
    axes.legend()
    figure.savefig("pca.svg")

    # How alike is every pair of samples, over all genes?
    alike = level.corr()
    least = min(alike.loc[a, b] for a in alike.index for b in alike.columns
                if a != b and samples.loc[a, "group"] == samples.loc[b, "group"])
    print(f"least alike in a group: {least:.4f}")
    order = alike.index[leaves_list(linkage(alike.values, "complete"))]
    figure, axes = plt.subplots()
    axes.imshow(alike.loc[order, order])
    axes.set_xticks(range(len(order)), order, rotation=90)
    axes.set_yticks(range(len(order)), order)
    figure.savefig("heatmap.svg")

    # Save the results.
    places.to_csv("pca.csv", index=False)
    alike.rename_axis("sample").to_csv("correlation.csv")
    level.rename_axis("gene").to_csv("vst.csv")
    print("saved pca.csv correlation.csv vst.csv pca.svg heatmap.svg")
