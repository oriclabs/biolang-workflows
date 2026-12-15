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
    figure, axes = plt.subplots(figsize=(8, 6))
    for column, label in (("genewise_dispersions", "gene's own"), ("dispersions", "final"), ("fitted_dispersions", "curve")):
        axes.scatter(tested["_normed_means"], tested[column], s=2, label=label)
    axes.set_xscale("log")
    axes.set_yscale("log")
    axes.set_xlabel("mean of normalized counts")
    axes.set_ylabel("dispersion")
    axes.legend()
    figure.savefig("dispersions.png", dpi=150)

    # Save the results.
    normalized.rename_axis("gene").to_csv("normalized.csv")
    table = pd.DataFrame({"base_mean": genes["_normed_means"], "gene_dispersion": genes["genewise_dispersions"],
                          "trend_dispersion": genes["fitted_dispersions"], "dispersion": genes["dispersions"]})
    # A gene without reads has no dispersion.
    table.loc[~genes["non_zero"], ["gene_dispersion", "trend_dispersion", "dispersion"]] = None
    table.rename_axis("gene").to_csv("dispersions.csv")
    print("saved normalized.csv dispersions.csv and the plot")
