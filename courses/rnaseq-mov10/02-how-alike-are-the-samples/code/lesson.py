"""Are the samples what they say they are? Samples of one group should be alike,
and the groups should be the largest difference between them.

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

# Put the counts on a scale where a gene's spread does not grow with its level.
level = bl.vst(counts)
genes = level.to_pandas()

# The principal components of the 500 genes that vary the most.
top = genes.loc[genes.var(axis=1).sort_values(ascending=False, kind="stable").index[:500]]
p = bl.pca(top.T.values.tolist(), 2)
share = p["explained_variance_ratio"]
print(f"PC1 {share[0] * 100:.1f}% PC2 {share[1] * 100:.1f}%")
scores = pd.DataFrame(p["scores"], columns=["PC1", "PC2"])
# The sign of a component means nothing: turn each so that OE.1 is positive.
scores = scores * [1.0 if scores.iloc[2, c] >= 0 else -1.0 for c in range(2)]
places = pd.concat([samples, scores], axis=1)
for s in places.itertuples():
    print(f"{s.sample} {s.group} {s.PC1:.2f} {s.PC2:.2f}")
bl.save_svg(bl.pca_plot(places, {"precomputed": True, "color": "group", "title": "Samples", "theme": "ggplot", "palette": "ggplot",
                            "pc1_variance_percent": share[0] * 100, "pc2_variance_percent": share[1] * 100}), "pca.svg")

# The third and fourth components, over all genes.
# A difference smaller than the groups can still show on later components.
q = bl.pca(genes.T.values.tolist(), 4)
more = q["explained_variance_ratio"]
print(f"PC3 {more[2] * 100:.1f}% PC4 {more[3] * 100:.1f}%")
later = pd.DataFrame([r[2:4] for r in q["scores"]], columns=["PC3", "PC4"])
later = later * [1.0 if later.iloc[2, c] >= 0 else -1.0 for c in range(2)]
further = pd.concat([samples, later], axis=1)
bl.save_svg(bl.pca_plot(further, {"precomputed": True, "pc1_col": "PC3", "pc2_col": "PC4", "x_label": "PC3", "y_label": "PC4",
                              "color": "group", "title": "", "theme": "ggplot", "palette": "ggplot"}), "pca34.svg")

# How alike is every pair of samples, over all genes?
alike = bl.cor_matrix(level)
pairs = alike.to_pandas()
group = dict(zip(samples["sample"], samples["group"]))
least = min(pairs.loc[a, b] for a in pairs.index for b in pairs.columns if a != b and group[a] == group[b])
print(f"least alike in a group: {least:.4f}")
# Each sample's group above its column, in pheatmap's colours and order.
marks = {"column_annotations": {"group": list(samples["group"])}, "palette": "ggplot",
         "annotation_colors": {"group": {"control": "#00d65c", "knockdown": "#ff9289", "overexpression": "#82b7ff"}}}
look = {"order": "hierarchical", "title": "Correlation of the samples", "theme": "ggplot",
        "row_labels_side": "right", "column_label_angle": 90, "width": 600, "height": 600, **marks}
bl.save_svg(bl.clustered_heatmap(alike, {**look, "colors": "rdylbu", "border": "#999999"}), "heatmap.svg")
# The same in six blues without borders: the colours change how alike the samples look.
blues = ["#eff3ff", "#c6dbef", "#9ecae1", "#6baed6", "#3182bd", "#08519c"]
bl.save_svg(bl.clustered_heatmap(alike, {**look, "colors": blues, "border": False}), "heatmap_blues.svg")

# Save the results.
places.to_csv("pca.csv", index=False)
further.to_csv("pca34.csv", index=False)
pairs.rename_axis("sample").to_csv("correlation.csv")
genes.rename_axis("gene").to_csv("vst.csv")
print("saved pca.csv pca34.csv correlation.csv vst.csv pca.svg pca34.svg heatmap.svg heatmap_blues.svg")
