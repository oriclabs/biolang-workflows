"""How deeply was each sample sequenced, and how much does each gene vary
between samples of one group? The model of the first lesson needs both.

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
names = list(samples["sample"])
print(f"genes {len(counts)} samples {len(samples)}")

# Look at how the counts are spread.
# Most genes have few reads and a few very many. Between samples of one group,
# a count would vary as much as its mean if it were Poisson: the red line.
bl.save_svg(bl.histogram(counts["OE.1"].tolist(), {"bins": 200, "theme": "ggplot", "title": "",
    "xlabel": "Raw expression counts", "ylabel": "Number of genes", "width": 600, "height": 400}), "counts.svg")
controls = counts[["IR.1", "IR.2", "IR.3"]]
spread = pd.DataFrame({"ID": counts["ID"], "mean_counts": controls.mean(axis=1), "variance_counts": controls.var(axis=1)})
read = spread[spread["mean_counts"] > 0]
print(f"variance over mean, median of {len(read)} genes: {(read['variance_counts'] / read['mean_counts']).median():.2f}")
bl.save_png(bl.layered_plot(spread, {
    "x": "mean_counts", "y": "variance_counts", "x_scale": "log10", "y_scale": "log10",
    "x_limits": [1, 1e9], "y_limits": [1, 1e9], "expand": 0.05, "x_breaks": [100, 100000, 100000000],
    "y_breaks": [100, 100000, 100000000], "theme": "grey", "width": 600, "height": 400, "names": False,
    "layers": [{"geom": "point"}, {"geom": "abline", "intercept": 0, "slope": 1, "color": "red", "linewidth": 1.5}]}), "mean_variance.png")

# Correct for how deeply each sample was sequenced.
factors = bl.size_factors(counts)
print("size factors " + " ".join(f"{f:.4f}" for f in factors))
normalized = counts.copy()
normalized[names] = counts[names] / factors
print("reads in millions " + " ".join(f"{counts[n].sum() / 1000000:.2f}" for n in names))
print("normalized in millions " + " ".join(f"{normalized[n].sum() / 1000000:.2f}" for n in names))

# Estimate how much each gene varies.
design = bl.model_matrix(samples, "~ group", {"rows": "sample", "reference": {"group": "control"}})
fit = bl.nb_fit(counts, design)
genes = fit["genes"].to_pandas()
tested = genes[genes["gene_dispersion"].notna()]
print(f"genes with reads: {len(tested)}")
print(f"kept their own value: {int(tested['dispersion_outlier'].sum())} genes")
print(f"typical dispersion: {tested['dispersion'].median():.4f}")

# Plot the dispersions.
# As DESeq2's plotDispEsts draws them: each gene's own estimate in black, the
# curve in red, the final values in blue, those that kept their own circled.
bl.save_png(bl.dispersion_plot(fit), "dispersions.png")

# Save the results.
spread.rename(columns={"ID": "gene"}).to_csv("spread.csv", index=False)
normalized.rename(columns={"ID": "gene"}).to_csv("normalized.csv", index=False)
genes[["gene", "base_mean", "gene_dispersion", "trend_dispersion", "dispersion"]].to_csv("dispersions.csv", index=False)
print("saved spread.csv normalized.csv dispersions.csv and the plots")
