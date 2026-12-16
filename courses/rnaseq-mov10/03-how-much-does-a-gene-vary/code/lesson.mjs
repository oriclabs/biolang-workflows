// How deeply was each sample sequenced, and how much does each gene vary
// between samples of one group? The model of the first lesson needs both.
// Counts of study GSE50499: three control samples, two with MOV10 knocked down
// and three that make too much of it.
import { writeFileSync } from "node:fs";
import { BioLang } from "biolang";

const bl = await BioLang.create({ write: true });
const csv = (head, rows) => [head, ...rows].map((r) => r.map((v) => v ?? "").join(",")).join("\n") + "\n";

const counts = bl.readTsv("data/GSE50499_GEO_Ceman_counts.txt.gz");
const samples = [
  ...["KD.2", "KD.3"].map((sample) => ({ sample, group: "knockdown" })),
  ...["OE.1", "OE.2", "OE.3"].map((sample) => ({ sample, group: "overexpression" })),
  ...["IR.1", "IR.2", "IR.3"].map((sample) => ({ sample, group: "control" })),
];
const names = samples.map((s) => s.sample);
const rows = counts.toRows();
console.log(`genes ${rows.length} samples ${samples.length}`);

// Look at how the counts are spread.
// Most genes have few reads and a few very many. Between samples of one group,
// a count would vary as much as its mean if it were Poisson: the red line.
const medianOf = (values) => {
  const sorted = [...values].sort((a, b) => a - b), middle = sorted.length >> 1;
  return sorted.length % 2 ? sorted[middle] : (sorted[middle - 1] + sorted[middle]) / 2;
};
bl.saveSvg(bl.histogram(rows.map((g) => g["OE.1"]), {
  bins: 200, theme: "ggplot", title: "", xlabel: "Raw expression counts", ylabel: "Number of genes", width: 600, height: 400,
}), "counts.svg");
const controls = ["IR.1", "IR.2", "IR.3"];
const spread = rows.map((g) => {
  const values = controls.map((s) => g[s]);
  const mean = values.reduce((a, v) => a + v, 0) / values.length;
  return { gene: g.ID, mean_counts: mean, variance_counts: values.reduce((a, v) => a + (v - mean) ** 2, 0) / (values.length - 1) };
});
const read = spread.filter((g) => g.mean_counts > 0);
console.log(`variance over mean, median of ${read.length} genes: ${medianOf(read.map((g) => g.variance_counts / g.mean_counts)).toFixed(2)}`);
// Saved as SVG, as the dispersion plot below: this package has no PNG writer in a browser.
bl.saveSvg(bl.layeredPlot(bl.table(spread), {
  x: "mean_counts", y: "variance_counts", x_scale: "log10", y_scale: "log10",
  x_limits: [1, 1e9], y_limits: [1, 1e9], expand: 0.05, x_breaks: [100, 100000, 100000000],
  y_breaks: [100, 100000, 100000000], theme: "grey", width: 600, height: 400, names: false,
  layers: [{ geom: "point" }, { geom: "abline", intercept: 0, slope: 1, color: "red", linewidth: 1.5 }],
}), "mean_variance.svg");

// Correct for how deeply each sample was sequenced.
const factors = bl.sizeFactors(counts);
console.log(`size factors ${factors.map((f) => f.toFixed(4)).join(" ")}`);
const normalized = rows.map((g) => ({ gene: g.ID, ...Object.fromEntries(names.map((n, i) => [n, g[n] / factors[i]])) }));
const millions = (table) => names.map((n) => (table.reduce((a, g) => a + g[n], 0) / 1000000).toFixed(2)).join(" ");
console.log(`reads in millions ${millions(rows)}`);
console.log(`normalized in millions ${millions(normalized)}`);

// Estimate how much each gene varies.
const design = bl.modelMatrix(bl.table(samples), "~ group", { rows: "sample", reference: { group: "control" } });
const fit = bl.nbFit(counts, design);
const genes = fit.genes.toRows();
const tested = genes.filter((g) => g.gene_dispersion !== null);
console.log(`genes with reads: ${tested.length}`);
console.log(`kept their own value: ${tested.filter((g) => g.dispersion_outlier).length} genes`);
console.log(`typical dispersion: ${medianOf(tested.map((g) => g.dispersion)).toFixed(4)}`);

// Plot the dispersions.
// As DESeq2's plotDispEsts draws them: each gene's own estimate in black, the
// curve in red, the final values in blue, those that kept their own circled.
// This package runs in a browser too, where there is no PNG writer: the plot is saved as SVG.
bl.saveSvg(bl.dispersionPlot(fit), "dispersions.svg");

// Save the results.
writeFileSync("spread.csv", csv(["gene", "mean_counts", "variance_counts"], spread.map((g) => [g.gene, g.mean_counts, g.variance_counts])));
writeFileSync("normalized.csv", csv(["gene", ...names], normalized.map((g) => [g.gene, ...names.map((n) => g[n])])));
const columns = ["gene", "base_mean", "gene_dispersion", "trend_dispersion", "dispersion"];
writeFileSync("dispersions.csv", csv(columns, genes.map((g) => columns.map((c) => g[c]))));
console.log("saved spread.csv normalized.csv dispersions.csv and the plots");
bl.dispose();
