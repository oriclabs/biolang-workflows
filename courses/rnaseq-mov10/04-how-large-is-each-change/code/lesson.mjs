// How large is each change, and how sure is it? A gene with few reads can
// show a large change by chance; shrinking says how large it surely is.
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
console.log(`genes ${counts.toRows().length} samples ${samples.length}`);

// Test the overexpression against the control.
const design = bl.modelMatrix(bl.table(samples), "~ group", { rows: "sample", reference: { group: "control" } });
const fit = bl.nbFit(counts, design);
const test = bl.nbTest(fit, "groupoverexpression", { alpha: 0.05 });
const s = test.summary;
console.log(`no reads: ${s.no_counts} genes`);
console.log(`an outlying count: ${s.outliers} genes`);
console.log(`too few reads to count: ${s.low_mean} genes`);
console.log(`change: ${s.significant} genes, ${s.up} up and ${s.down} down`);

// Shrink the changes where the evidence is weak.
const shrunk = bl.nbShrink(fit, "groupoverexpression").results.toRows();
// Both tables have a row for each gene, in the same order.
const genes = test.results.toRows().map((g, i) => ({ ...g, shrunk: shrunk[i].log2fc, shrunk_sd: shrunk[i].posterior_sd }));
const tested = genes.filter((g) => g.padj !== null);
const doubled = (column) => tested.filter((g) => Math.abs(g[column]) > 1).length;
console.log(`more than doubled or halved: ${doubled("log2fc")} genes, ${doubled("shrunk")} after shrinking`);

// Draw the changes against the mean level.
// As DESeq2's plotMA draws them: genes with padj below 0.05 in blue,
// and changes beyond 2 as triangles at the edge.
const table = bl.table(genes);
const ma = (column, title) => bl.maPlot(table, {
  a: "base_mean", m: column, alpha: 0.05, y_limits: [-2, 2], x_scale: "log10",
  xlabel: "mean of normalized counts", ylabel: "log2 fold change", title,
});
// This package runs in a browser too, where there is no PNG writer: the plots are saved as SVG.
bl.saveSvg(ma("log2fc", "Overexpression against control"), "ma.svg");
bl.saveSvg(ma("shrunk", "The same changes, shrunk"), "ma_shrunk.svg");

// Save the results.
const columns = ["gene", "base_mean", "log2fc", "se", "pvalue", "padj", "shrunk", "shrunk_sd"];
writeFileSync("overexpression.csv", csv(columns, genes.map((g) => columns.map((c) => g[c]))));
console.log("saved overexpression.csv and the plots");
bl.dispose();
