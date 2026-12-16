"""The same question with PyDESeq2, the Python version of DESeq2.

Biopython has no RNA-seq tools, so there is no Biopython version of this lesson.
"""
import matplotlib
matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats


def ma(table, column, title, file):
    """As DESeq2's plotMA draws: genes with padj < 0.05 in blue, the rest in gray60,
    changes beyond 2 as open triangles at the edge, and a line at 0."""
    drawn = table[table["baseMean"] > 0]
    marked = (drawn["padj"] < 0.05).to_numpy()
    change = drawn[column].to_numpy()
    figure, axes = plt.subplots(figsize=(8, 6))
    for chosen, colour in ((~marked, "#999999"), (marked, "#0000FF")):
        inside = chosen & (abs(change) <= 2)
        axes.scatter(drawn["baseMean"][inside], change[inside], s=4, c=colour, linewidths=0)
        for side, mark in ((2, "^"), (-2, "v")):
            out = chosen & (change * side > 4)
            axes.scatter(drawn["baseMean"][out], [side] * out.sum(), s=16, marker=mark,
                         facecolors="none", edgecolors=colour, linewidths=0.6)
    axes.axhline(0, color="#666666", linewidth=2)
    axes.set_xscale("log")
    axes.set_ylim(-2.16, 2.16)
    axes.set_xlabel("mean of normalized counts")
    axes.set_ylabel("log2 fold change")
    axes.set_title(title)
    figure.savefig(file, dpi=150)


if __name__ == "__main__":
    counts = pd.read_csv("data/GSE50499_GEO_Ceman_counts.txt.gz", sep="\t", index_col=0)
    samples = pd.DataFrame({"group": ["knockdown"] * 2 + ["overexpression"] * 3 + ["control"] * 3},
                           index=counts.columns)
    print(f"genes {len(counts)} samples {len(samples)}")

    # Test the overexpression against the control.
    work = DefaultInference(n_cpus=1)
    dds = DeseqDataSet(counts=counts.T, metadata=samples, design="~group", inference=work, quiet=True)
    dds.deseq2()
    test = DeseqStats(dds, contrast=["group", "overexpression", "control"], alpha=0.05, inference=work, quiet=True)
    test.summary()
    res = test.results_df.copy()
    print(f"no reads: {int((res['baseMean'] == 0).sum())} genes")
    print(f"an outlying count: {int((res['pvalue'].isna() & (res['baseMean'] > 0)).sum())} genes")
    print(f"too few reads to count: {int((res['pvalue'].notna() & res['padj'].isna()).sum())} genes")
    changed = res[res["padj"] < 0.05]
    print(f"change: {len(changed)} genes, {int((changed['log2FoldChange'] > 0).sum())} up "
          f"and {int((changed['log2FoldChange'] < 0).sum())} down")

    # Shrink the changes where the evidence is weak.
    test.lfc_shrink(coeff="group[T.overexpression]")
    shrunk = test.results_df
    tested = res["padj"].notna()
    print(f"more than doubled or halved: {int((res['log2FoldChange'][tested].abs() > 1).sum())} genes, "
          f"{int((shrunk['log2FoldChange'][tested].abs() > 1).sum())} after shrinking")

    # Draw the changes against the mean level.
    ma(res, "log2FoldChange", "Overexpression against control", "ma.png")
    ma(shrunk.assign(padj=res["padj"]), "log2FoldChange", "The same changes, shrunk", "ma_shrunk.png")

    # Save the results.
    pd.DataFrame({"base_mean": res["baseMean"], "log2fc": res["log2FoldChange"], "se": res["lfcSE"],
                  "pvalue": res["pvalue"], "padj": res["padj"], "shrunk": shrunk["log2FoldChange"],
                  "shrunk_sd": shrunk["lfcSE"]}).rename_axis("gene").to_csv("overexpression.csv")
    print("saved overexpression.csv and the plots")
