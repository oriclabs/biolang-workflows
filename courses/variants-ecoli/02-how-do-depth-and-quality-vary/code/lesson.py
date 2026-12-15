"""How do depth and quality vary along the genome? One table of variant calls,
drawn layer by layer as ggplot2 draws it.

Three E. coli samples of one population, after 5,000, 15,000 and 50,000
generations. One row per variant of a sample.
"""
import biolang as bl
import pandas as pd

variants = pd.read_csv("data/combined_tidy_vcf.csv")
print(f"variants {len(variants)}")


def plot(options, file):
    bl.save_svg(bl.layered_plot(variants, {"width": 700, "height": 500, **options}), file)


# Plot the read depth along the genome.
# Each variant is a point: its position (POS) across, its read depth (DP) up.
depth = {"x": "POS", "y": "DP"}
plot({**depth, "layers": [{"geom": "point"}]}, "depth.svg")
# Points half see-through show where they pile up, and a colour can be set for all.
plot({**depth, "layers": [{"geom": "point", "alpha": 0.5}]}, "depth_alpha.svg")
plot({**depth, "layers": [{"geom": "point", "alpha": 0.5, "color": "blue"}]}, "depth_blue.svg")
deepest = variants.loc[variants["DP"].idxmax()]
print(f"deepest {deepest['DP']} at {deepest['POS']}")

# Colour the points by sample.
# A column mapped to colour gives each sample its own, and a legend.
by_sample = {**depth, "color_by": "sample_id"}
plot({**by_sample, "layers": [{"geom": "point", "alpha": 0.5}]}, "depth_samples.svg")
# Lines join each sample's variants in order of position.
plot({**by_sample, "layers": [{"geom": "line", "alpha": 0.5}]}, "depth_lines.svg")

# Name the axes and give the plot a title.
labelled = {**by_sample, "xlabel": "Base Pair Position", "ylabel": "Read Depth (DP)", "layers": [{"geom": "point", "alpha": 0.5}]}
plot(labelled, "depth_labels.svg")
plot({**labelled, "title": "Read Depth vs. Position"}, "depth_title.svg")
# The same for mapping quality (MQ), and the first plot again in another typeface.
quality = {"x": "POS", "y": "MQ", "color_by": "sample_id", "xlabel": "Base Pair Position",
           "ylabel": "Mapping Quality (MQ)", "layers": [{"geom": "point"}]}
plot(quality, "quality.svg")
plot({**labelled, "title": "Read Depth vs. Position", "font_family": "Bookman"}, "depth_font.svg")

# Split the plot into one panel for each sample.
# Panels side by side, as facet_grid(~ sample_id), or one above another, as facet_grid(sample_id ~ .).
plot({**quality, "facet_by": "sample_id", "facet_layout": "columns"}, "quality_columns.svg")
plot({**quality, "facet_by": "sample_id", "facet_layout": "rows"}, "quality_rows.svg")
# A white background without grid lines, as theme_bw() and no panel grid.
plot({**quality, "facet_by": "sample_id", "facet_layout": "rows", "theme": "bw",
      "vertical_grid": False, "horizontal_grid": False}, "quality_white.svg")
plot({"x": "POS", "y": "QUAL", "color_by": "sample_id", "xlabel": "Base Pair Position", "ylabel": "PHRED-sacled Quality (QUAL)",
      "facet_by": "sample_id", "facet_layout": "rows", "layers": [{"geom": "point"}]}, "qual_rows.svg")
print(f"calls with MQ below 40: {(variants['MQ'] < 40).sum()}")

# Count the indels of each sample.
# A bar layer counts the rows of each value of x: here false and true.
plot({"x": "INDEL", "fill_by": "sample_id", "facet_by": "sample_id", "facet_layout": "rows",
      "layers": [{"geom": "bar"}]}, "indels.svg")
plot({"x": "INDEL", "color_by": "sample_id", "legend": False, "facet_by": "sample_id", "facet_layout": "rows",
      "layers": [{"geom": "bar"}]}, "indels_outline.svg")
indels = variants.groupby("sample_id").agg(snps=("INDEL", lambda x: int((~x).sum())), indels=("INDEL", "sum")).reset_index()
for s in indels.itertuples():
    print(f"{s.sample_id} {s.snps} SNPs {s.indels} indels")

# How is the read depth spread?
# A density curve is a smoothed histogram whose area is 1.
plot({"x": "DP", "layers": [{"geom": "density"}]}, "depth_density.svg")
plot({"x": "DP", "fill_by": "sample_id", "theme": "bw", "layers": [{"geom": "density", "alpha": 0.5}]}, "depth_density_samples.svg")
curve = bl.layered_plot(variants, {"x": "DP", "layers": [{"geom": "density"}], "format": "data"})
points = pd.DataFrame(curve["panels"][0]["layers"][0]["curves"][0]["data"])
print(f"most common depth about {points.loc[points['density'].idxmax(), 'x']:.1f}")

# Save the results.
samples = variants.groupby("sample_id").agg(
    variants=("DP", "size"), mean_DP=("DP", "mean"), mean_MQ=("MQ", "mean"), mean_QUAL=("QUAL", "mean")).reset_index()
indels.to_csv("indels.csv", index=False)
samples.to_csv("samples.csv", index=False)
print("saved indels.csv samples.csv and 17 plots")
