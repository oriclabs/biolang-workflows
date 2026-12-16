"""Which variants did each sample get? A table of variant calls, the bases
the SNPs change to, and the counts that sum up each sample.

Three E. coli samples from a long-term evolution experiment, each called
against the ancestor's genome. One row per variant of a sample.
"""
import biolang as bl
import pandas as pd

variants = pd.read_csv("data/combined_tidy_vcf.csv")
print(f"variants {len(variants)} columns {len(variants.columns)}")

# Which bases do the SNPs change to?
# A SNP's ALT is one base; an indel's is longer. Bars as R's plot() of a factor draws them.
snps = variants.loc[variants["ALT"].isin(["A", "C", "G", "T"]), ["ALT"]].reset_index(drop=True)
bases = snps["ALT"].value_counts().sort_index().rename_axis("base").reset_index(name="count")
for b in bases.itertuples():
    print(f"{b.base} {b.count}")

def bars(levels):
    return bl.layered_plot(snps, {
        "x": "ALT", "x_levels": list(levels), "theme": "base", "width": 504, "height": 504,
        "xlabel": "", "ylabel": "", "legend": False, "layers": [{"geom": "bar"}],
    })

bl.save_svg(bars(bases["base"]), "snps.svg")
# The same bars from the rarest base to the commonest.
rising = bases.sort_values("count", kind="stable")
bl.save_svg(bars(rising["base"]), "snps_ordered.svg")
print(f"rarest {rising['base'].iloc[0]} commonest {rising['base'].iloc[3]}")

# Which calls pass a filter?
# Each filter keeps the rows for which its test is true.
first = variants[variants["sample_id"] == "SRR2584863"]
print(f"SRR2584863 {len(first)}")
print(f"SRR2584863 with QUAL >= 100: {(first['QUAL'] >= 100).sum()}")
print(f"SRR2584863 with MQ >= 50 or QUAL >= 100: {((first['MQ'] >= 50) | (first['QUAL'] >= 100)).sum()}")
window = variants[variants["POS"].between(1e6, 2e6) & (variants["QUAL"] > 200) & ~variants["INDEL"]]
print(f"SNPs between 1 and 2 Mb with QUAL > 200: {len(window)}")

# How sure is each call?
# QUAL is PHRED-scaled: the chance that the site does not vary is 10^(-QUAL/10).
sure = variants.assign(POLPROB=1 - 10 ** -(variants["QUAL"] / 10))
least = sure.loc[sure["POLPROB"].idxmin()]
print(f"least sure: QUAL {least['QUAL']:g} POLPROB {least['POLPROB']:.4f}")

# How many variants does each sample have, and how deep are they?
# DP is the number of reads that cover the site.
samples = variants.groupby("sample_id").agg(
    variants=("DP", "size"), indels=("INDEL", "sum"),
    mean_DP=("DP", "mean"), median_DP=("DP", "median"), min_DP=("DP", "min"), max_DP=("DP", "max"),
).reset_index()
for s in samples.itertuples():
    print(f"{s.sample_id} {s.variants} variants, {s.indels} indels, mean DP {s.mean_DP:.2f}")
print(f"indels {variants['INDEL'].sum()}")

# Save the results.
bases.to_csv("alt_bases.csv", index=False)
samples.to_csv("samples.csv", index=False)
print("saved alt_bases.csv samples.csv snps.svg snps_ordered.svg")
