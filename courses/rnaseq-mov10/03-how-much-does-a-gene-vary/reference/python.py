"""The same question with PyDESeq2, the Python version of DESeq2.

Biopython has no RNA-seq tools, so there is no Biopython version of this lesson.
"""
import matplotlib
matplotlib.use("agg")
import matplotlib.pyplot as plt
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference

if __name__ == "__main__":
    counts = pd.read_csv("data/GSE50499_GEO_Ceman_counts.txt.gz", sep="\t", index_col=0)
    samples = pd.DataFrame({"group": ["knockdown"] * 2 + ["overexpression"] * 3 + ["control"] * 3},
                           index=counts.columns)
    print(f"genes {len(counts)} samples {len(samples)}")

    # Look at how the counts are spread.
    # Drawn as ggplot draws the course's two plots: grey panel, white grid.
    def ggplot_axes(width=6, height=4):
        figure, axes = plt.subplots(figsize=(width, height))
        axes.set_facecolor("#EBEBEB")
        axes.grid(color="white")
        axes.set_axisbelow(True)
        for side in axes.spines.values():
            side.set_visible(False)
        return figure, axes

    figure, axes = ggplot_axes()
    # ggplot's 200 bins: as wide as the range over 199, the first centred on the least count.
    low, high = counts["OE.1"].min(), counts["OE.1"].max()
    width = (high - low) / 199
    axes.hist(counts["OE.1"], bins=[low - width / 2 + k * width for k in range(201)], color="#595959")
    axes.set_xlabel("Raw expression counts")
    axes.set_ylabel("Number of genes")
    figure.tight_layout()
    figure.savefig("counts.svg")
    controls = counts[["IR.1", "IR.2", "IR.3"]]
    spread = pd.DataFrame({"mean_counts": controls.mean(axis=1), "variance_counts": controls.var(axis=1)})
    read = spread[spread["mean_counts"] > 0]
    print(f"variance over mean, median of {len(read)} genes: {(read['variance_counts'] / read['mean_counts']).median():.2f}")
    figure, axes = ggplot_axes()
    axes.scatter(spread["mean_counts"], spread["variance_counts"], s=6, color="black")
    axes.set_xscale("log")
    axes.set_yscale("log")
    axes.set_xlim(10 ** -0.45, 10 ** 9.45)
    axes.set_ylim(10 ** -0.45, 10 ** 9.45)
    axes.set_xticks([1e2, 1e5, 1e8])
    axes.set_yticks([1e2, 1e5, 1e8])
    axes.minorticks_off()
    axes.plot([1e-1, 1e10], [1e-1, 1e10], color="red")
    axes.set_xlabel("mean_counts")
    axes.set_ylabel("variance_counts")
    figure.tight_layout()
    figure.savefig("mean_variance.png", dpi=200)

    # Correct for how deeply each sample was sequenced.
    dds = DeseqDataSet(counts=counts.T, metadata=samples, design="~group",
                       inference=DefaultInference(n_cpus=1), quiet=True)
    dds.fit_size_factors()
    print("size factors", " ".join(f"{f:.4f}" for f in dds.obs["size_factors"]))
    normalized = pd.DataFrame(dds.layers["normed_counts"].T, index=counts.index, columns=counts.columns)
    print("reads in millions", " ".join(f"{t / 1e6:.2f}" for t in counts.sum()))
    print("normalized in millions", " ".join(f"{t / 1e6:.2f}" for t in normalized.sum()))

    # Estimate how much each gene varies.
    dds.deseq2()
    genes = dds.var
    tested = genes[genes["non_zero"]]
    print(f"genes with reads: {len(tested)}")
    print(f"kept their own value: {int(tested['_outlier_genes'].sum())} genes")
    print(f"typical dispersion: {tested['dispersions'].median():.4f}")

    # Plot the dispersions.
    # As DESeq2's plotDispEsts draws them: each gene's own estimate in black, the
    # curve in red, the final values in blue, those that kept their own circled.
    mean = tested["_normed_means"]
    figure, axes = plt.subplots(figsize=(8, 6))
    axes.scatter(mean, tested["genewise_dispersions"], s=1.5, c="black", linewidths=0, label="gene-est")
    axes.scatter(mean, tested["dispersions"], s=1.5, c="#1E90FF", linewidths=0, label="final")
    axes.scatter(mean, tested["fitted_dispersions"], s=1.5, c="red", linewidths=0, label="fitted")
    kept = tested["_outlier_genes"].astype(bool)
    axes.scatter(mean[kept], tested["dispersions"][kept], s=30, facecolors="none", edgecolors="#1E90FF", linewidths=1.5)
    axes.set_xscale("log")
    axes.set_yscale("log")
    axes.set_xlabel("mean of normalized counts")
    axes.set_ylabel("dispersion")
    handles, labels = axes.get_legend_handles_labels()
    order = [labels.index(n) for n in ("gene-est", "fitted", "final")]
    axes.legend([handles[k] for k in order], ["gene-est", "fitted", "final"], loc="lower right", markerscale=4)
    figure.savefig("dispersions.png", dpi=150)

    # Save the results.
    spread.rename_axis("gene").to_csv("spread.csv")
    normalized.rename_axis("gene").to_csv("normalized.csv")
    table = pd.DataFrame({"base_mean": genes["_normed_means"], "gene_dispersion": genes["genewise_dispersions"],
                          "trend_dispersion": genes["fitted_dispersions"], "dispersion": genes["dispersions"]})
    # A gene without reads has no dispersion.
    table.loc[~genes["non_zero"], ["gene_dispersion", "trend_dispersion", "dispersion"]] = None
    table.rename_axis("gene").to_csv("dispersions.csv")
    print("saved spread.csv normalized.csv dispersions.csv and the plots")
