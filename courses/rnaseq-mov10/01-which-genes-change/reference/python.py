"""The same question with PyDESeq2, the Python version of DESeq2.

Biopython has no differential expression, so there is no Biopython version of this lesson.
"""
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

if __name__ == "__main__":
    counts = pd.read_csv("data/GSE50499_GEO_Ceman_counts.txt.gz", sep="\t", index_col=0)
    samples = pd.DataFrame({"group": ["knockdown"] * 2 + ["overexpression"] * 3 + ["control"] * 3},
                           index=counts.columns)
    print(f"genes {len(counts)} samples {len(samples)}")

    # Compare every group with the control.
    work = DefaultInference(n_cpus=1)
    dds = DeseqDataSet(counts=counts.T, metadata=samples, design="~group", inference=work, quiet=True)
    dds.deseq2()
    print("size factors", " ".join(f"{f:.4f}" for f in dds.obs["size_factors"]))

    # How many genes change in each group?
    results = {}
    for group in ("overexpression", "knockdown"):
        test = DeseqStats(dds, contrast=["group", group, "control"], alpha=0.05, inference=work, quiet=True)
        test.summary()
        results[group] = test.results_df
        found = test.results_df[test.results_df["padj"] < 0.05]
        up = (found["log2FoldChange"] > 0).sum()
        print(f"{group}: {len(found)} genes change, {up} up and {len(found) - up} down")

    # Genes that differ between any of the three groups.
    # PyDESeq2 has no likelihood ratio test.

    # The surest changes of the overexpression.
    print("gene log2fc stat")
    surest = results["overexpression"].dropna(subset=["padj"]).sort_values("stat", key=abs, ascending=False)
    for gene, g in surest.head(5).iterrows():
        print(f"{gene} {g['log2FoldChange']:.3f} {g['stat']:.1f}")

    # Save every gene.
    for name, table in results.items():
        table.to_csv(f"{name}.csv")
    print("saved overexpression.csv knockdown.csv")
