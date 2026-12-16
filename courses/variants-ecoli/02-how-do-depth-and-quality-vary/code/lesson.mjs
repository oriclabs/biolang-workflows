// How do depth and quality vary along the genome? One table of variant calls,
// drawn layer by layer as ggplot2 draws it.
// Three E. coli samples of one population, after 5,000, 15,000 and 50,000
// generations. One row per variant of a sample.
import { BioLang } from "biolang";

const bl = await BioLang.create({ write: true });
const table = bl.readCsv("data/combined_tidy_vcf.csv");
const variants = table.toRows();
console.log(`variants ${variants.length}`);
const plot = (options, file) => bl.saveSvg(bl.layeredPlot(table, { width: 700, height: 500, ...options }), file);

// Plot the read depth along the genome.
// Each variant is a point: its position (POS) across, its read depth (DP) up.
const depth = { x: "POS", y: "DP" };
plot({ ...depth, layers: [{ geom: "point" }] }, "depth.svg");
// Points half see-through show where they pile up, and a colour can be set for all.
plot({ ...depth, layers: [{ geom: "point", alpha: 0.5 }] }, "depth_alpha.svg");
plot({ ...depth, layers: [{ geom: "point", alpha: 0.5, color: "blue" }] }, "depth_blue.svg");
const deepest = variants.reduce((top, v) => (v.DP > top.DP ? v : top));
console.log(`deepest ${deepest.DP} at ${deepest.POS}`);

// Colour the points by sample.
// A column mapped to colour gives each sample its own, and a legend.
const bySample = { ...depth, color_by: "sample_id" };
plot({ ...bySample, layers: [{ geom: "point", alpha: 0.5 }] }, "depth_samples.svg");
// Lines join each sample's variants in order of position.
plot({ ...bySample, layers: [{ geom: "line", alpha: 0.5 }] }, "depth_lines.svg");

// Name the axes and give the plot a title.
const labelled = { ...bySample, xlabel: "Base Pair Position", ylabel: "Read Depth (DP)", layers: [{ geom: "point", alpha: 0.5 }] };
plot(labelled, "depth_labels.svg");
plot({ ...labelled, title: "Read Depth vs. Position" }, "depth_title.svg");
// The same for mapping quality (MQ), and the first plot again in another typeface.
const quality = {
  x: "POS", y: "MQ", color_by: "sample_id", xlabel: "Base Pair Position", ylabel: "Mapping Quality (MQ)",
  layers: [{ geom: "point" }],
};
plot(quality, "quality.svg");
plot({ ...labelled, title: "Read Depth vs. Position", font_family: "Bookman" }, "depth_font.svg");

// Split the plot into one panel for each sample.
// Panels side by side, as facet_grid(~ sample_id), or one above another, as facet_grid(sample_id ~ .).
plot({ ...quality, facet_by: "sample_id", facet_layout: "columns" }, "quality_columns.svg");
plot({ ...quality, facet_by: "sample_id", facet_layout: "rows" }, "quality_rows.svg");
// A white background without grid lines, as theme_bw() and no panel grid.
plot({ ...quality, facet_by: "sample_id", facet_layout: "rows", theme: "bw", vertical_grid: false, horizontal_grid: false },
  "quality_white.svg");
plot({
  x: "POS", y: "QUAL", color_by: "sample_id", xlabel: "Base Pair Position", ylabel: "PHRED-sacled Quality (QUAL)",
  facet_by: "sample_id", facet_layout: "rows", layers: [{ geom: "point" }],
}, "qual_rows.svg");
console.log(`calls with MQ below 40: ${variants.filter((v) => v.MQ < 40).length}`);

// Count the indels of each sample.
// A bar layer counts the rows of each value of x: here false and true.
plot({ x: "INDEL", fill_by: "sample_id", facet_by: "sample_id", facet_layout: "rows", layers: [{ geom: "bar" }] }, "indels.svg");
plot({ x: "INDEL", color_by: "sample_id", legend: false, facet_by: "sample_id", facet_layout: "rows", layers: [{ geom: "bar" }] },
  "indels_outline.svg");
const ids = [...new Set(variants.map((v) => v.sample_id))].sort();
const of = (id) => variants.filter((v) => v.sample_id === id);
const indels = ids.map((id) => ({
  sample_id: id, snps: of(id).filter((v) => !v.INDEL).length, indels: of(id).filter((v) => v.INDEL).length,
}));
for (const s of indels) console.log(`${s.sample_id} ${s.snps} SNPs ${s.indels} indels`);

// How is the read depth spread?
// A density curve is a smoothed histogram whose area is 1.
plot({ x: "DP", layers: [{ geom: "density" }] }, "depth_density.svg");
plot({ x: "DP", fill_by: "sample_id", theme: "bw", layers: [{ geom: "density", alpha: 0.5 }] }, "depth_density_samples.svg");
const curve = bl.layeredPlot(table, { x: "DP", layers: [{ geom: "density" }], format: "data" });
const points = curve.panels[0].layers[0].curves[0].data.toRows();
const peak = points.reduce((top, p) => (p.density > top.density ? p : top));
console.log(`most common depth about ${peak.x.toFixed(1)}`);

// Save the results.
const mean = (xs) => xs.reduce((a, b) => a + b, 0) / xs.length;
const samples = ids.map((id) => ({
  sample_id: id, variants: of(id).length, mean_DP: mean(of(id).map((v) => v.DP)),
  mean_MQ: mean(of(id).map((v) => v.MQ)), mean_QUAL: mean(of(id).map((v) => v.QUAL)),
}));
bl.writeCsv(bl.table(indels), "indels.csv");
bl.writeCsv(bl.table(samples), "samples.csv");
console.log("saved indels.csv samples.csv and 17 plots");
