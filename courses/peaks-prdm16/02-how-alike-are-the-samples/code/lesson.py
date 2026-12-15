"""How alike are the samples? Reads across the whole genome first, then the
strength of each sample's peaks.

ChIP-seq of H3K27ac in mouse cortex: three normal (WT) samples and three without PRDM16 (cKO).
"""
import biolang as bl
import pandas as pd

# Read the reads in bins of the genome.
# deepTools multiBamSummary counted each sample's reads in 10 kb bins; its names keep their quotes.
raw = pd.read_csv("data/multiBAMsummary_noinput.tab.gz", sep="\t")
names = ["cKO_1", "cKO_2", "cKO_3", "WT_1", "WT_2", "WT_3"]
counts = raw[[f"'{n}'" for n in names]].set_axis(names, axis=1)
counts.insert(0, "bin", raw.iloc[:, 0].astype(str) + ":" + raw["'start'"].astype(str))
genotype = [n.split("_")[0] for n in names]
print(f"bins {len(counts)} samples {len(names)}")

# Where does each sample sit on the principal components?
# The counts on a scale where a bin's spread does not grow with its level, as DESeq2's vst() makes it.
level = bl.vst(counts, {"nsub": 1000})
values = level.to_pandas()
p = bl.pca(values[names].T.values.tolist(), 2)
share = p["explained_variance_ratio"]
print(f"PC1 {share[0] * 100:.1f}% PC2 {share[1] * 100:.1f}%")
# The sign of a component means nothing: turn PC1 so that WT_3 is positive, and PC2 so that WT_1 is.
scores = p["scores"]
turn = [-1.0 if scores[s][c] < 0 else 1.0 for c, s in ((0, 5), (1, 3))]
places = pd.DataFrame({"sample": names, "genotype": genotype,
                       "PC1": [r[0] * turn[0] for r in scores], "PC2": [r[1] * turn[1] for r in scores]})
for s in places.itertuples():
    print(f"{s.sample} {s.PC1:.2f} {s.PC2:.2f}")
bl.save_svg(bl.layered_plot(places, {
    "x": "PC1", "y": "PC2", "color_by": "genotype", "theme": "bw", "width": 700, "height": 500,
    "xlabel": f"PC1 ({round(share[0] * 100)}% of variance)", "ylabel": f"PC2 ({round(share[1] * 100)}% of variance)",
    "x_expand": [0.3, 0.3], "axis_size": 22.9, "tick_size": 19.1,
    "layers": [{"geom": "point"}, {"geom": "text", "label": "sample", "repel": True}]}), "pca.svg")

# How alike is every pair of samples?
# The correlation of the transformed counts over all bins, clustered, with each genotype above its column.
alike = bl.cor_matrix(level)
pairs = alike.to_pandas()
least = min(pairs.loc[a, b] for a in names for b in names if a != b and a.split("_")[0] == b.split("_")[0])
print(f"least alike in a group: {least:.4f}")
yl_or_rd = ["#FFFFB2", "#FED976", "#FEB24C", "#FD8D3C", "#F03B20", "#BD0026"]
bl.save_svg(bl.clustered_heatmap(alike, {
    "order": "hierarchical", "title": "", "theme": "ggplot", "colors": yl_or_rd, "border": "#999999",
    "column_annotations": {"genotype": genotype}, "palette": "ggplot", "legend_title": "",
    "annotation_colors": {"genotype": {"cKO": "#00DAE0", "WT": "#FF9289"}},
    "row_labels_side": "right", "column_label_angle": 90, "width": 700, "height": 600}), "heatmap.svg")

# How strong are each sample's peaks?
# Each sample's peaks, strongest first: the signal column of the narrowPeak file against its rank.
samples = [f"{g}_H3K27ac_ChIPseq_REP{r}" for g in ("cKO", "WT") for r in (1, 2, 3)]
ranked = []
for s in samples:
    enrichment = pd.read_csv(f"data/{s}_peaks.narrowPeak.gz", sep="\t", header=None)[6]
    ranked.append(pd.DataFrame({"reps": s, "peak_enrichment": enrichment,
                                "peak_rank": enrichment.rank(ascending=False)}))
every = pd.concat(ranked, ignore_index=True)


def rank_plot(table, title):
    return bl.layered_plot(table, {
        "x": "peak_rank", "y": "peak_enrichment", "color_by": "reps", "theme": "bw", "width": 700, "height": 500,
        "title": title, "title_align": "center", "xlabel": "Peak rank", "ylabel": "Peak enrichment", "legend_title": "",
        "vertical_grid": False, "horizontal_grid": False,
        "layers": [{"geom": "line"}, {"geom": "hline", "yintercept": 4, "linetype": "dashed", "color": "red"}]})


bl.save_svg(rank_plot(every[every["reps"].str.startswith("WT")], "WT samples"), "wt_rank.svg")
bl.save_svg(rank_plot(every[every["reps"].str.startswith("cKO")], "cKO samples"), "cko_rank.svg")
strength = pd.DataFrame([{
    "sample": s, "genotype": s.split("_")[0], "peaks": len(one), "median_enrichment": one["peak_enrichment"].median(),
    "above_4": int((one["peak_enrichment"] >= 4).sum())} for s, one in zip(samples, ranked)])
for s in strength.itertuples():
    print(f"{s.sample} peaks {s.peaks} median {s.median_enrichment:.2f} at least 4: {s.above_4}")

# How are the enrichments spread in each genotype?
# The course's dashed black line is the median of the last file it read, WT replicate 3.
middle = ranked[-1]["peak_enrichment"].median()
print(f"median line at {middle:.4f}")
both = every.assign(genotype=every["reps"].str.split("_").str[0])
bl.save_svg(bl.layered_plot(both, {
    "x": "peak_enrichment", "fill_by": "genotype", "theme": "bw", "width": 700, "height": 500,
    "title": "Histogram of peak enrichment values", "title_align": "center", "xlabel": "Peak enrichment",
    "legend_title": "", "vertical_grid": False, "horizontal_grid": False,
    "layers": [{"geom": "histogram"}, {"geom": "vline", "xintercept": middle, "linetype": "dashed"},
               {"geom": "vline", "xintercept": 4, "linetype": "dashed", "color": "red"}]}), "histogram.svg")

# Save the results.
places.to_csv("pca.csv", index=False)
pairs.rename_axis("sample").to_csv("correlation.csv")
strength.to_csv("enrichment.csv", index=False)
values.rename_axis("bin").to_csv("vst.csv")
print("saved pca.csv correlation.csv enrichment.csv vst.csv pca.svg heatmap.svg wt_rank.svg cko_rank.svg histogram.svg")
