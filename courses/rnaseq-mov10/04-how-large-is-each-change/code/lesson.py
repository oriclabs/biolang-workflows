"""How large is each change, and how sure is it? A gene with few reads can
show a large change by chance; shrinking says how large it surely is.

Counts of study GSE50499: three control samples, two with MOV10 knocked down
and three that make too much of it.
"""
import biolang as bl
import pandas as pd

counts = pd.read_csv("data/GSE50499_GEO_Ceman_counts.txt.gz", sep="\t")
samples = pd.DataFrame({
    "sample": ["KD.2", "KD.3", "OE.1", "OE.2", "OE.3", "IR.1", "IR.2", "IR.3"],
    "group": ["knockdown"] * 2 + ["overexpression"] * 3 + ["control"] * 3,
})
print(f"genes {len(counts)} samples {len(samples)}")

# Test the overexpression against the control.
design = bl.model_matrix(samples, "~ group", {"rows": "sample", "reference": {"group": "control"}})
fit = bl.nb_fit(counts, design)
test = bl.nb_test(fit, "groupoverexpression", {"alpha": 0.05})
s = test["summary"]
print(f"no reads: {s['no_counts']} genes")
print(f"an outlying count: {s['outliers']} genes")
print(f"too few reads to count: {s['low_mean']} genes")
print(f"change: {s['significant']} genes, {s['up']} up and {s['down']} down")

# Shrink the changes where the evidence is weak.
shrunk = bl.nb_shrink(fit, "groupoverexpression")
# Both tables have a row for each gene, in the same order.
genes = test["results"].to_pandas()
genes["shrunk"] = shrunk["results"].to_pandas()["log2fc"]
genes["shrunk_sd"] = shrunk["results"].to_pandas()["posterior_sd"]
tested = genes[genes["padj"].notna()]
print(f"more than doubled or halved: {(tested['log2fc'].abs() > 1).sum()} genes, "
      f"{(tested['shrunk'].abs() > 1).sum()} after shrinking")

# Draw the changes against the mean level.
# As DESeq2's plotMA draws them: genes with padj below 0.05 in blue,
# and changes beyond 2 as triangles at the edge.
def ma(column, title):
    return bl.ma_plot(genes, {
        "a": "base_mean", "m": column, "alpha": 0.05, "y_limits": [-2, 2], "x_scale": "log10",
        "xlabel": "mean of normalized counts", "ylabel": "log2 fold change", "title": title})


bl.save_png(ma("log2fc", "Overexpression against control"), "ma.png")
bl.save_png(ma("shrunk", "The same changes, shrunk"), "ma_shrunk.png")

# Save the results.
genes[["gene", "base_mean", "log2fc", "se", "pvalue", "padj", "shrunk", "shrunk_sd"]].to_csv("overexpression.csv", index=False)
print("saved overexpression.csv and the plots")
