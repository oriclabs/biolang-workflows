"""Which genes change when cells make more, or less, of the protein MOV10?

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

# Compare every group with the control.
design = bl.model_matrix(samples, "~ group", {"rows": "sample", "reference": {"group": "control"}})
fit = bl.nb_fit(counts, design)
print("size factors", " ".join(f"{f:.4f}" for f in fit["size_factors"]))

# How many genes change in each group?
results = {}
for group in ("overexpression", "knockdown"):
    results[group] = bl.nb_test(fit, "group" + group, {"alpha": 0.05})["results"].to_pandas()
    found = results[group][results[group]["padj"] < 0.05]
    up = (found["log2fc"] > 0).sum()
    print(f"{group}: {len(found)} genes change, {up} up and {len(found) - up} down")

# Genes that differ between any of the three groups.
same = bl.model_matrix(samples, "~ 1", {"rows": "sample"})
any_group = bl.nb_test(fit, {"reduced": same}, {"alpha": 0.05})
print(f"any difference: {any_group['summary']['significant']} genes")

# The surest changes of the overexpression.
print("gene log2fc stat")
surest = results["overexpression"].dropna(subset=["padj"]).sort_values("stat", key=abs, ascending=False)
for g in surest.head(5).itertuples():
    print(f"{g.gene} {g.log2fc:.3f} {g.stat:.1f}")

# Save every gene.
results["any"] = any_group["results"].to_pandas()
for name, table in results.items():
    table.to_csv(f"{name}.csv", index=False)
print("saved overexpression.csv knockdown.csv any.csv")
