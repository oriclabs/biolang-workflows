"""The same question with pandas, matplotlib-venn and matplotlib.

Peaks are merged as ChIPpeakAnno's findOverlapsOfPeaks merges them with connectedPeaks = "merge":
all peaks of the three replicates, sorted, joined into one region while they overlap.
The UpSet plot is drawn with matplotlib as UpSetR draws it: upsetplot 0.9 does not run with pandas 3.
"""
import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib_venn import venn3, venn3_circles
from matplotlib_venn.layout.venn3 import DefaultLayoutAlgorithm

plt.rcParams.update({"svg.hashsalt": "lesson", "svg.fonttype": "none", "font.family": "Arial"})

# Read the peaks of each replicate.
reps = ["WT_H3K27ac_ChIPseq_REP1", "WT_H3K27ac_ChIPseq_REP2", "WT_H3K27ac_ChIPseq_REP3"]
peaks = []
for k, r in enumerate(reps):
    one = pd.read_csv(f"data/{r}_peaks.narrowPeak.gz", sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    print(f"{r} {len(one)} peaks")
    peaks.append(one.assign(rep=k))

# Merge the peaks into regions and see which replicates have each.
# A peak runs from start to end, both included, as ChIPpeakAnno reads them; the next joins while it begins
# at or before the end of the region.
every = pd.concat(peaks).sort_values(["chrom", "start", "end"], kind="stable").reset_index(drop=True)
regions = []
for chrom, one in every.groupby("chrom", sort=False):
    start = end = None
    members = set()
    for s, e, k in zip(one["start"], one["end"], one["rep"]):
        if start is not None and s <= end:
            end = max(end, e)
            members.add(k)
            continue
        if start is not None:
            regions.append((chrom, start, end, frozenset(members)))
        start, end, members = s, e, {k}
    regions.append((chrom, start, end, frozenset(members)))
merged = pd.DataFrame(regions, columns=["chrom", "start", "end", "members"])
print(f"regions {len(merged)}")
merged["group"] = merged["members"].map(lambda m: "&".join(f"REP{k + 1}" for k in sorted(m)))
counts = merged["group"].value_counts().rename_axis("group").reset_index(name="count")
for c in counts.itertuples():
    print(f"{c.group} {c.count}")
everywhere = int((merged["members"].map(len) == 3).sum())
print(f"in all three: {everywhere} of {len(merged)} regions")

# Draw the overlaps as a Venn diagram.
size = dict(zip(counts["group"], counts["count"]))
order = ["REP1", "REP2", "REP1&REP2", "REP3", "REP1&REP3", "REP2&REP3", "REP1&REP2&REP3"]
figure, axes = plt.subplots(figsize=(7, 7))
# Circles of equal size, as VennDiagram draws them for the course: matplotlib-venn would scale them to the counts.
equal = DefaultLayoutAlgorithm(fixed_subset_sizes=(1, 1, 1, 1, 1, 1, 1))
drawn = venn3(subsets=(1, 1, 1, 1, 1, 1, 1), set_labels=reps, ax=axes, set_colors=("#CC79A7", "#56B4E9", "#F0E442"),
              alpha=0.5, layout_algorithm=equal)
for code, group in zip(("100", "010", "110", "001", "101", "011", "111"), order):
    drawn.get_label_by_id(code).set_text(f"{size.get(group, 0)}")
for label, colour in zip(drawn.set_labels, ("#D55E00", "#0072B2", "#E69F00")):
    label.set_color(colour)
circles = venn3_circles(subsets=(1, 1, 1, 1, 1, 1, 1), ax=axes, linewidth=1.5, layout_algorithm=equal)
for circle, colour in zip(circles, ("#D55E00", "#0072B2", "#E69F00")):
    circle.set_edgecolor(colour)
figure.savefig("venn.svg")
plt.close(figure)

# Draw them as an UpSet plot.
# Columns of combinations, largest first, over a matrix of dots; each replicate's peaks to the left.
# A replicate's size is the number of regions it is in, as UpSetR counts it; the largest is drawn at the bottom.
in_set = {r: int(counts.loc[counts["group"].str.split("&").map(lambda g: r in g), "count"].sum()) for r in ("REP1", "REP2", "REP3")}
names = sorted(in_set, key=lambda r: -in_set[r])
figure = plt.figure(figsize=(7, 5))
bars = figure.add_axes([0.5, 0.42, 0.48, 0.52])
dots = figure.add_axes([0.5, 0.1, 0.48, 0.3], sharex=bars)
sizes = figure.add_axes([0.04, 0.1, 0.17, 0.3], sharey=dots)
x = range(len(counts))
bars.bar(x, counts["count"], color="#464646", width=0.7)
for i, c in zip(x, counts["count"]):
    bars.text(i, c, str(c), ha="center", va="bottom", fontsize=8)
bars.set_ylabel("Intersection Size")
bars.spines[["top", "right", "bottom"]].set_visible(False)
bars.tick_params(axis="x", bottom=False, labelbottom=False)
for i, g in zip(x, counts["group"]):
    inside = [names.index(n) for n in g.split("&")]
    dots.scatter([i] * 3, range(3), color="#E0E0E0", s=60, zorder=2)
    dots.scatter([i] * len(inside), inside, color="#464646", s=60, zorder=3)
    if len(inside) > 1:
        dots.plot([i, i], [min(inside), max(inside)], color="#464646", linewidth=2, zorder=2)
dots.set_yticks(range(3), [r.replace("REP", "WT_H3K27ac_ChIPseq_REP") for r in names])
dots.tick_params(left=False, bottom=False, labelbottom=False)
for side in dots.spines.values():
    side.set_visible(False)
sizes.barh(range(3), [in_set[r] for r in names], color="#464646", height=0.5)
sizes.invert_xaxis()
sizes.set_xlabel("Set Size")
sizes.tick_params(left=False, labelleft=False)
sizes.spines[["top", "left", "right"]].set_visible(False)
figure.savefig("upset.svg")
plt.close(figure)

# Save the results.
shared = merged[merged["members"].map(len) > 1].assign(replicates=lambda t: t["members"].map(len))
shared.insert(0, "region", shared["chrom"] + ":" + shared["start"].astype(str) + "-" + shared["end"].astype(str))
counts.to_csv("counts.csv", index=False)
shared[["region", "chrom", "start", "end", "replicates"]].to_csv("shared.csv", index=False)
print(f"saved counts.csv shared.csv ({len(shared)} regions) venn.svg upset.svg")
