"""The lesson in pandas and matplotlib, written by us. The bar plots are drawn
as R's plot() of a factor draws them: grey bars with black borders, no grid,
the axis apart from the bars. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.ticker import MaxNLocator

plt.rcParams["svg.hashsalt"] = "learn"
plt.rcParams["svg.fonttype"] = "none"

variants = pd.read_csv("data/combined_tidy_vcf.csv")
print(f"variants {len(variants)} columns {len(variants.columns)}")

# Which bases do the SNPs change to?
snps = variants.loc[variants["ALT"].isin(["A", "C", "G", "T"]), "ALT"]
bases = snps.value_counts().sort_index().rename_axis("base").reset_index(name="count")
for b in bases.itertuples():
    print(f"{b.base} {b.count}")


def bars(table, file):
    fig, ax = plt.subplots(figsize=(7, 7))
    fig.subplots_adjust(left=0.164, right=0.94, bottom=0.146, top=0.883)
    ax.bar(range(len(table)), table["count"], width=1 / 1.2, color="#BEBEBE", edgecolor="black", linewidth=0.75)
    ax.set_xticks(range(len(table)), table["base"])
    ax.tick_params(axis="x", length=0, pad=12)
    ax.tick_params(axis="y", labelrotation=90)
    top = table["count"].max()
    ax.set_ylim(-0.01 * top, top)
    ax.set_xlim(-0.5 - 0.04 * len(table), len(table) - 0.5 + 0.04 * len(table))
    for side in ["top", "right", "bottom"]:
        ax.spines[side].set_visible(False)
    # About five ticks, 1, 2 or 5 times a power of ten apart, as R's pretty() chooses them.
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 5, 10]))
    ticks = [t for t in ax.get_yticks() if 0 <= t <= top]
    ax.set_yticks(ticks, [f"{t:g}" for t in ticks], va="center")
    ax.spines["left"].set_bounds(ticks[0], ticks[-1])
    ax.spines["left"].set_position(("outward", 10))
    fig.savefig(file)
    plt.close(fig)


bars(bases, "snps.svg")
rising = bases.sort_values("count", kind="stable")
bars(rising, "snps_ordered.svg")
print(f"rarest {rising['base'].iloc[0]} commonest {rising['base'].iloc[3]}")

# Which calls pass a filter?
first = variants[variants["sample_id"] == "SRR2584863"]
print(f"SRR2584863 {len(first)}")
print(f"SRR2584863 with QUAL >= 100: {(first['QUAL'] >= 100).sum()}")
print(f"SRR2584863 with MQ >= 50 or QUAL >= 100: {((first['MQ'] >= 50) | (first['QUAL'] >= 100)).sum()}")
window = variants.query("POS >= 1e6 and POS <= 2e6 and QUAL > 200 and not INDEL")
print(f"SNPs between 1 and 2 Mb with QUAL > 200: {len(window)}")

# How sure is each call?
sure = variants.assign(POLPROB=1 - 10 ** -(variants["QUAL"] / 10))
least = sure.loc[sure["POLPROB"].idxmin()]
print(f"least sure: QUAL {least['QUAL']:g} POLPROB {least['POLPROB']:.4f}")

# How many variants does each sample have, and how deep are they?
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
