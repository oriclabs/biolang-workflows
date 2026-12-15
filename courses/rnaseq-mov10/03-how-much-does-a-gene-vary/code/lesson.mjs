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
const sorted = tested.map((g) => g.dispersion).sort((a, b) => a - b), middle = sorted.length >> 1;
const median = sorted.length % 2 ? sorted[middle] : (sorted[middle - 1] + sorted[middle]) / 2;
console.log(`typical dispersion: ${median.toFixed(4)}`);

// Plot the dispersions.
const points = tested.flatMap((g) => [
  { gene: g.gene, mean: g.base_mean, dispersion: g.gene_dispersion, estimate: "gene's own" },
  { gene: g.gene, mean: g.base_mean, dispersion: g.trend_dispersion, estimate: "curve" },
  { gene: g.gene, mean: g.base_mean, dispersion: g.dispersion, estimate: "final" },
]);
// This package runs in a browser too, where there is no PNG writer: the plot is saved as SVG.
bl.saveSvg(bl.layeredPlot(bl.table(points), {
  x: "mean", y: "dispersion", color_by: "estimate", x_scale: "log10", y_scale: "log10",
  layers: [{ geom: "point", alpha: 0.3 }], title: "Dispersion of each gene",
}), "dispersions.svg");

// Save the results.
writeFileSync("normalized.csv", csv(["gene", ...names], normalized.map((g) => [g.gene, ...names.map((n) => g[n])])));
const columns = ["gene", "base_mean", "gene_dispersion", "trend_dispersion", "dispersion"];
writeFileSync("dispersions.csv", csv(columns, genes.map((g) => columns.map((c) => g[c]))));
console.log("saved normalized.csv dispersions.csv and the plot");
bl.dispose();
