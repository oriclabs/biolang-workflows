"""The same question with PyDESeq2, the Python version of DESeq2, and matplotlib.

Run from the lesson's folder, with data/ beside it. Prints the numbers and writes the tables the
other programs print and write, and draws the four plots.
"""
import matplotlib

matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats
from scipy.cluster.hierarchy import dendrogram, linkage

GROUPS = ["Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8"]


def show(name, res):
    found = res["padj"] < 0.1
    up = int((found & (res["log2FoldChange"] > 0)).sum())
    down = int((found & (res["log2FoldChange"] < 0)).sum())
    outliers = int(((res["baseMean"] > 0) & res["pvalue"].isna()).sum())
    low = int((res["pvalue"].notna() & res["padj"].isna()).sum())
    print(f"{name}: up {up} down {down} outliers {outliers} low mean {low}")


def ma(res, column, file):
    """plotMA: each gene's change against its mean, the genes found in blue."""
    shown = res[res["baseMean"] > 0]
    edge = 1.1 * np.quantile(shown[column].dropna().abs(), 0.99)
    found = shown["padj"] < 0.1
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.scatter(shown.loc[~found, "baseMean"], shown.loc[~found, column].clip(-edge, edge), s=2, c="grey")
    ax.scatter(shown.loc[found, "baseMean"], shown.loc[found, column].clip(-edge, edge), s=2, c="blue")
    ax.axhline(0, color="grey", linewidth=2)
    ax.set_xscale("log")
    ax.set_ylim(-edge, edge)
    ax.set_xlabel("mean of normalized counts")
    ax.set_ylabel("log fold change")
    fig.savefig(file, dpi=100)
    plt.close(fig)


if __name__ == "__main__":
    counts_all = pd.read_csv("data/GSE96870_counts_cerebellum.csv.gz", index_col=0)
    samples = pd.read_csv("data/GSE96870_coldata_cerebellum.csv", index_col=0)
    genes_info = pd.read_csv("data/GSE96870_rowranges.tsv.gz", sep="\t", dtype={"ENTREZID": str})

    # Put the samples in order and leave out genes with too few reads.
    samples["Group"] = samples["sex"] + "_" + samples["time"]
    samples["Label"] = samples["Group"] + "_" + samples["mouse"].astype(str)
    samples["rank"] = samples["Group"].map(GROUPS.index)
    samples = samples.sort_values("rank", kind="stable")
    counts = counts_all[samples.index]
    counts = counts[counts.sum(axis=1) > 5]
    print(f"genes {len(counts)} samples {len(samples)}")

    # Fit the model.
    work = DefaultInference(n_cpus=1)
    dds = DeseqDataSet(counts=counts.T, metadata=samples[["sex", "time"]], design="~ sex + time",
                       inference=work, quiet=True)
    dds.deseq2()
    print(f"coefficients [{', '.join(dds.obsm['design_matrix'].columns)}]")
    means = dds.var["_normed_means"].to_numpy()
    fig, ax = plt.subplots(figsize=(7, 7))
    shown = means > 0
    ax.scatter(means[shown], dds.var["genewise_dispersions"].to_numpy()[shown], s=1, c="black", label="gene-est")
    ax.scatter(means[shown], dds.var["dispersions"].to_numpy()[shown], s=1, c="dodgerblue", label="final")
    order = np.argsort(means[shown])
    ax.plot(means[shown][order], dds.var["fitted_dispersions"].to_numpy()[shown][order], c="red", label="fitted")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("mean of normalized counts")
    ax.set_ylabel("dispersion")
    ax.legend(loc="lower right")
    fig.savefig("dispersions.png", dpi=100)
    plt.close(fig)

    # Test day 8 against day 0.
    day8 = DeseqStats(dds, contrast=["time", "Day8", "Day0"], alpha=0.1, inference=work, quiet=True)
    day8.summary()
    res = day8.results_df.copy()
    show("day 8 against day 0", res)
    for gene, g in res.dropna(subset=["pvalue"]).sort_values("pvalue").head(6).iterrows():
        print(f"  {gene} mean {round(g['baseMean'], 1)} log2fc {round(g['log2FoldChange'], 3)} p {g['pvalue']:.3e}")

    # Test male against female.
    sex = DeseqStats(dds, contrast=["sex", "Male", "Female"], alpha=0.1, inference=work, quiet=True)
    sex.summary()
    show("male against female", sex.results_df)

    # Leave out no genes before the adjustment.
    unfiltered = DeseqStats(dds, contrast=["time", "Day8", "Day0"], alpha=0.1, independent_filter=False,
                            inference=work, quiet=True)
    unfiltered.summary()
    show("day 8, nothing left out", unfiltered.results_df)

    # Draw the changes against the mean.
    day8.lfc_shrink(coeff="time[T.Day8]")
    res["shrunk"] = day8.results_df["log2FoldChange"]
    ma(res, "log2FoldChange", "ma.png")
    ma(res, "shrunk", "ma_shrunk.png")

    # Draw the ten genes that change most surely.
    dds.vst(use_design=False)
    level = pd.DataFrame(dds.layers["vst_counts"], index=dds.obs_names, columns=dds.var_names).T
    ten = res.dropna(subset=["pvalue"]).sort_values("pvalue").head(10).index
    data = level.loc[ten]
    data = data.sub(data.mean(axis=1), axis=0).div(data.std(axis=1), axis=0)
    tree = linkage(data.values, method="complete", metric="euclidean")
    fig = plt.figure(figsize=(7, 7))
    left = fig.add_axes([0.02, 0.1, 0.12, 0.7])
    rows = dendrogram(tree, orientation="left", ax=left, no_labels=True, color_threshold=0,
                      above_threshold_color="black")["leaves"][::-1]
    left.axis("off")
    body = fig.add_axes([0.15, 0.1, 0.6, 0.7])
    edge = np.abs(data.values).max()
    colours = LinearSegmentedColormap.from_list("bwr", ["blue", "#EEEEEE", "red"])
    shown = body.imshow(data.values[rows], aspect="auto", cmap=colours, vmin=-edge, vmax=edge)
    body.set_yticks(range(len(rows)), [ten[i] for i in rows])
    body.yaxis.tick_right()
    body.set_xticks(range(len(samples)), samples["Label"], rotation=90, fontsize=7)
    marks = {"time": {"Day0": "#E69F00", "Day4": "#56B4E9", "Day8": "#009E73"},
             "sex": {"Female": "#CC79A7", "Male": "#0072B2"}}
    for k, (name, palette) in enumerate(marks.items()):
        bar = fig.add_axes([0.15, 0.835 + 0.035 * (1 - k), 0.6, 0.03])
        bar.imshow([[matplotlib.colors.to_rgb(palette[v]) for v in samples[name]]], aspect="auto")
        bar.set_xticks([])
        bar.set_yticks([0], [name])
        bar.yaxis.tick_right()
    fig.colorbar(shown, cax=fig.add_axes([0.9, 0.5, 0.025, 0.3]), label="scaled vst")
    fig.savefig("top_genes.svg")
    plt.close(fig)

    # Save the results.
    place = genes_info.set_index("gene")[["seqnames", "start", "end", "strand", "ENTREZID", "product", "gbkey"]]
    out = pd.DataFrame({"gene": res.index, "base_mean": res["baseMean"], "log2fc": res["log2FoldChange"],
                        "se": res["lfcSE"], "stat": res["stat"], "pvalue": res["pvalue"], "padj": res["padj"],
                        "shrunk": res["shrunk"]}).reset_index(drop=True).join(place, on="gene")
    out.to_csv("Day8vsDay0.csv", index=False)
    top = res.loc[ten]
    pd.DataFrame({"gene": ten, "base_mean": top["baseMean"].values, "log2fc": top["log2FoldChange"].values,
                  "pvalue": top["pvalue"].values, "padj": top["padj"].values}).to_csv("top_genes.csv", index=False)
    print("saved Day8vsDay0.csv, top_genes.csv and the plots")
