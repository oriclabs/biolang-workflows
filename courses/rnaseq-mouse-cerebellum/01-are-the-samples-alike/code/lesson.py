"""Are the samples alike? Read counts of mouse cerebellum, before and 4 and 8
days after influenza infection, looked at before any test.

Study GSE96870: 22 samples, female and male mice at day 0, 4 and 8.
"""
import biolang as bl
import numpy as np
import pandas as pd

counts_all = pd.read_csv("data/GSE96870_counts_cerebellum.csv.gz")
samples = pd.read_csv("data/GSE96870_coldata_cerebellum.csv")
genes_info = pd.read_csv("data/GSE96870_rowranges.tsv.gz", sep="\t")
print(f"genes {len(counts_all)} samples {len(samples)}")

# Put the samples in order and name them.
# The course orders them by group, female before male, day 0 to day 8, and
# names each by sex, day and mouse.
groups = ["Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8"]
samples["Label"] = samples["sex"] + "_" + samples["time"] + "_" + samples["mouse"].astype(str)
samples["Group"] = samples["sex"] + "_" + samples["time"]
samples = samples.iloc[np.argsort([groups.index(g) for g in samples["Group"]], kind="stable")].reset_index(drop=True)
names = list(samples["sample"])
labels = list(samples["Label"])
print(f"every sample has counts: {str(all(s in counts_all.columns for s in names)).lower()}")

# Leave out genes with too few reads.
# A gene needs more than 5 reads over all 22 samples.
total = counts_all[names].sum(axis=1)
counts = counts_all.loc[total > 5, ["gene"] + names].reset_index(drop=True)
print(f"genes with more than 5 reads: {len(counts)}")
print(f"more than 10: {(total > 10).sum()}, more than 20: {(total > 20).sum()}")
kinds = (counts[["gene"]].merge(genes_info[["gene", "gbkey"]], on="gene")
         .groupby("gbkey").size().reset_index(name="genes"))
for k in kinds.itertuples():
    print(f"  {k.gbkey}: {k.genes}")

# Compare the library sizes.
# The reads counted in each sample, in millions, coloured by group.
lib = counts[names].sum(axis=0).to_numpy()
by_sample = samples.assign(libSize=lib / 1000000.0)
bl.save_svg(bl.layered_plot(by_sample, {
    "x": "Label", "y": "libSize", "fill_by": "Group", "x_levels": labels, "color_levels": groups,
    "legend_title": "Group", "layers": [{"geom": "col"}], "theme": "bw", "xlabel": "Sample",
    "ylabel": "Total count in millions", "x_tick_angle": 45, "x_tick_hjust": 1, "x_tick_vjust": 1,
    "width": 700, "height": 700}), "lib_size.svg")
print(f"library sizes from {lib.min() / 1000000.0:.1f} to {lib.max() / 1000000.0:.1f} million")

# Work out the size factors.
# DESeq2's median of ratios: each sample against the geometric mean of every gene.
factors = bl.size_factors(counts)
print("size factors " + " ".join(f"{f:.4f}" for f in factors))
sized = samples.assign(libSize=lib, sizeFactor=factors)
bl.save_svg(bl.layered_plot(sized, {
    "x": "libSize", "y": "sizeFactor", "color_by": "Group", "color_levels": groups,
    "layers": [{"geom": "point", "size": 5}], "theme": "bw", "minor_grid": True,
    "xlabel": "Library size", "ylabel": "Size factor", "width": 700, "height": 700}), "size_factors.svg")


# See how the spread grows with the mean.
# meanSdPlot of vsn: each gene's standard deviation over the samples against
# its mean, counted in hexagons, with the running median in red.
def mean_sd(values, file):
    genes = pd.DataFrame({"mean": values.mean(axis=1), "sd": values.std(axis=1, ddof=1)}).reset_index(drop=True)
    # The running median: genes ranked by mean, the median sd in windows of
    # a tenth of them, every fortieth.
    ranked_sd = genes.sort_values("mean", kind="stable")["sd"].to_numpy()
    n = len(genes)
    rank = np.arange(1, n + 1) / n
    mids = [i * 0.025 for i in range(1, 40)]
    line = {"mean": [float(np.quantile(genes["mean"], m)) for m in mids],
            "sd": [float(np.median(ranked_sd[np.abs(rank - m) <= 0.05])) for m in mids]}
    bl.save_svg(bl.layered_plot(genes, {
        "x": "mean", "y": "sd", "fill_scale": "log",
        "layers": [{"geom": "hex", "bins": 50}, {"geom": "line", "data": line, "color": "red"}],
        "width": 700, "height": 700}), file)


mean_sd(counts[names], "mean_sd_raw.svg")
# The variance stabilising transformation evens the spread out, as DESeq2's
# vst() with its 1000 spread genes.
level = bl.vst(counts, {"nsub": 1000}).to_pandas()
mean_sd(level[names], "mean_sd_vst.svg")

# Measure how far apart the samples are.
# Euclidean distances between the samples' transformed levels, clustered.
apart = bl.dist_matrix(bl.matrix(level[names].T.values.tolist()), "euclidean")
blues = ["#F7FBFF", "#DEEBF7", "#C6DBEF", "#9ECAE1", "#6BAED6", "#4292C6", "#2171B5", "#08519C", "#08306B"]
bl.save_svg(bl.clustered_heatmap(apart, {
    "order": "hierarchical", "distance": "given", "linkage": "complete", "style": "complexheatmap",
    "row_labels": labels, "col_labels": labels, "colors": blues, "legend_title": "Euclidean\ndistance",
    "column_annotations": {"sex": list(samples["sex"]), "time": list(samples["time"])},
    "annotation_order": ["sex", "time"], "annotation_side": "bottom",
    "annotation_colors": {"sex": {"Female": "red", "Male": "blue"},
                          "time": {"Day0": "yellow", "Day4": "forestgreen", "Day8": "#A020F0"}},
    "width": 700, "height": 700}), "distances.svg")
d = np.array(apart.to_pandas()) + np.diag(np.full(len(names), np.inf))
nearest = d.argmin(axis=1)
group = samples["Group"].to_numpy()
print(f"samples whose nearest is of their own group: {(group == group[nearest]).sum()} of {len(names)}")


# Find the main directions of variation.
# PCA of the 500 genes whose levels vary most, centred, as DESeq2's plotPCA.
def top_pca(values):
    top = values.loc[values.var(axis=1).sort_values(ascending=False, kind="stable").index[:500]]
    return bl.pca(top.T.values.tolist(), 2)


# A component's sign means nothing: turn each so Female_Day0_9 lies below
# and left, as in the course.
def places_of(p):
    scores = np.array(p["scores"])
    scores = scores * np.where(scores[labels.index("Female_Day0_9")] > 0, -1.0, 1.0)
    return samples.assign(libSize=lib / 1000000.0, PC1=scores[:, 0], PC2=scores[:, 1])


p = top_pca(level[names])
share = p["explained_variance_ratio"]
print(f"PC1 {share[0] * 100:.1f}% PC2 {share[1] * 100:.1f}% of the variance")
places = places_of(p)
axes = {"xlabel": f"PC1: {round(share[0] * 100)}% variance", "ylabel": f"PC2: {round(share[1] * 100)}% variance",
        "theme": "minimal", "minor_grid": True, "coord_fixed": True, "layers": [{"geom": "point", "size": 5}],
        "width": 700, "height": 700}
bl.save_svg(bl.layered_plot(places, {"x": "PC1", "y": "PC2", "color_by": "sex", "shape_by": "time",
                                     "palette": {"Male": "blue", "Female": "red"}, **axes}), "pca.svg")
# The exercise: the groups renamed sampleA to sampleF and the days shuffled,
# as if each "sample" were one donor measured at several times.
shuffle = [9, 4, 7, 1, 2, 22, 12, 3, 18, 10, 6, 21, 17, 20, 19, 13, 14, 5, 11, 16, 8, 15]
letters = ["sampleA", "sampleB", "sampleC", "sampleD", "sampleE", "sampleF"]
days = list(places["time"])
exercise = places.assign(sample=[letters[groups.index(g)] for g in places["Group"]],
                         time=[days[i - 1] for i in shuffle])
bl.save_svg(bl.layered_plot(exercise, {"x": "PC1", "y": "PC2", "color_by": "sample", "shape_by": "time", **axes}),
            "pca_exercise.svg")

# Colour the samples by library size.
# On the transformed levels the library size does not line up with the
# components; on the raw counts it is the first one.
bl.save_svg(bl.layered_plot(places, {"x": "PC1", "y": "PC2", "color_by": "libSize", "palette": "viridis",
                                     "legend_title": "Total count in millions", **axes}), "pca_lib.svg")
raw = top_pca(counts[names])
raw_share = raw["explained_variance_ratio"]
print(f"raw counts: PC1 {raw_share[0] * 100:.1f}% PC2 {raw_share[1] * 100:.1f}%")
bl.save_svg(bl.layered_plot(places_of(raw), {
    "x": "PC1", "y": "PC2", "color_by": "libSize", "palette": "viridis", "legend_title": "Total count in millions",
    **axes, "xlabel": f"PC1: {round(raw_share[0] * 100)}% variance",
    "ylabel": f"PC2: {round(raw_share[1] * 100)}% variance"}), "pca_lib_counts.svg")

# Save the results.
places.assign(size_factor=factors)[["sample", "Label", "Group", "libSize", "size_factor", "PC1", "PC2"]].rename(
    columns={"Label": "label", "Group": "group", "libSize": "lib_size_millions"}).to_csv("samples.csv", index=False)
kinds.to_csv("gene_types.csv", index=False)
print("saved samples.csv, gene_types.csv and the plots")
