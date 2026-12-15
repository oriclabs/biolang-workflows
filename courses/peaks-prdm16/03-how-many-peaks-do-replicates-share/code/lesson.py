"""How many peaks do the replicates share? Peaks found in every replicate are the
ones to trust; the others may be noise of one sample.

ChIP-seq of H3K27ac in mouse cortex: the three normal (WT) replicates.
"""
import biolang as bl
import pandas as pd

# Read the peaks of each replicate.
# Only where each peak is matters here: chromosome, start and end.
reps = ["WT_H3K27ac_ChIPseq_REP1", "WT_H3K27ac_ChIPseq_REP2", "WT_H3K27ac_ChIPseq_REP3"]
wt = {r: pd.read_csv(f"data/{r}_peaks.narrowPeak.gz", sep="\t", header=None, usecols=[0, 1, 2],
                     names=["chrom", "start", "end"]) for r in reps}
for r in reps:
    print(f"{r} {len(wt[r])} peaks")

# Merge the peaks into regions and see which replicates have each.
# Peaks that overlap by a base or more join into one region, as ChIPpeakAnno's findOverlapsOfPeaks merges them.
membership = bl.interval_membership(wt)
m = membership.to_pandas()
print(f"regions {len(m)}")
group = m[reps].apply(lambda row: "&".join(r.replace("WT_H3K27ac_ChIPseq_", "") for r in reps if row[r]), axis=1)
counts = group.value_counts(sort=False).rename_axis("group").reset_index(name="count")
counts = counts.sort_values("count", ascending=False, kind="stable")
for c in counts.itertuples():
    print(f"{c.group} {c.count}")
print(f"in all three: {(m['n_sets'] == 3).sum()} of {len(m)} regions")

# Draw the overlaps as a Venn diagram.
# In the colours of the course, one circle for each replicate; the circles are not drawn to scale.
bl.save_svg(bl.venn(membership, {
    "sets": reps, "title": "", "width": 700, "height": 700,
    "fill": ["#CC79A7", "#56B4E9", "#F0E442"], "border": ["#D55E00", "#0072B2", "#E69F00"],
    "name_colors": ["#D55E00", "#0072B2", "#E69F00"], "opacity": 0.5, "line_width": 1.5, "name_size": 18, "count_size": 16}),
    "venn.svg")

# Draw them as an UpSet plot.
# One column for each combination of replicates, the largest first, as UpSetR orders them by frequency.
bl.save_svg(bl.upset_plot(membership, {"sets": reps, "order_by": "freq", "text_scale": 1.5, "width": 700, "height": 500}),
            "upset.svg")

# Save the results.
# The regions with a peak in at least two replicates are the course's merged peaks.
shared = m[m["n_sets"] > 1].rename(columns={"n_sets": "replicates"})
shared.insert(0, "region", shared["chrom"] + ":" + shared["start"].astype(str) + "-" + shared["end"].astype(str))
counts.to_csv("counts.csv", index=False)
shared[["region", "chrom", "start", "end", "replicates"]].to_csv("shared.csv", index=False)
print(f"saved counts.csv shared.csv ({len(shared)} regions) venn.svg upset.svg")
