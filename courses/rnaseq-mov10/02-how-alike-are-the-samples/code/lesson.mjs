// Are the samples what they say they are? Samples of one group should be alike,
// and the groups should be the largest difference between them.
// Counts of study GSE50499: three control samples, two with MOV10 knocked down
// and three that make too much of it.
import { writeFileSync } from "node:fs";
import { BioLang } from "biolang";

const bl = await BioLang.create({ write: true });

const csv = (head, rows) => [head, ...rows].map((r) => r.join(",")).join("\n") + "\n";

const counts = bl.readTsv("data/GSE50499_GEO_Ceman_counts.txt.gz");
const samples = [
  ...["KD.2", "KD.3"].map((sample) => ({ sample, group: "knockdown" })),
  ...["OE.1", "OE.2", "OE.3"].map((sample) => ({ sample, group: "overexpression" })),
  ...["IR.1", "IR.2", "IR.3"].map((sample) => ({ sample, group: "control" })),
];
console.log(`genes ${counts.rows ?? counts.toRows().length} samples ${samples.length}`);

// Put the counts on a scale where a gene's spread does not grow with its level.
const level = bl.vst(counts);
const values = level.toArrays();

// The principal components of the 500 genes that vary the most.
const variance = (xs) => { const m = xs.reduce((a, b) => a + b) / xs.length; return xs.reduce((a, x) => a + (x - m) ** 2, 0) / (xs.length - 1); };
const order = values.map((r, i) => [variance(r), i]).sort((a, b) => b[0] - a[0] || a[1] - b[1]).slice(0, 500);
const top = order.map(([, i]) => values[i]);
const p = bl.pca(samples.map((_, j) => top.map((r) => r[j])), 2);
const share = p.explained_variance_ratio;
console.log(`PC1 ${(share[0] * 100).toFixed(1)}% PC2 ${(share[1] * 100).toFixed(1)}%`);
// The sign of a component means nothing: turn each so that OE.1 is positive.
const turn = [0, 1].map((c) => (p.scores[2][c] < 0 ? -1 : 1));
const places = samples.map((s, i) => ({ ...s, PC1: p.scores[i][0] * turn[0], PC2: p.scores[i][1] * turn[1] }));
for (const s of places) console.log(`${s.sample} ${s.group} ${s.PC1.toFixed(2)} ${s.PC2.toFixed(2)}`);
bl.saveSvg(bl.pcaPlot(bl.table(places), {
  precomputed: true, color: "group", title: "Samples", theme: "ggplot", palette: "ggplot",
  pc1_variance_percent: share[0] * 100, pc2_variance_percent: share[1] * 100,
}), "pca.svg");

// The third and fourth components, over all genes.
// A difference smaller than the groups can still show on later components.
const q = bl.pca(samples.map((_, j) => values.map((r) => r[j])), 4);
const more = q.explained_variance_ratio;
console.log(`PC3 ${(more[2] * 100).toFixed(1)}% PC4 ${(more[3] * 100).toFixed(1)}%`);
const turn34 = [2, 3].map((c) => (q.scores[2][c] < 0 ? -1 : 1));
const further = samples.map((s, i) => ({ ...s, PC3: q.scores[i][2] * turn34[0], PC4: q.scores[i][3] * turn34[1] }));
bl.saveSvg(bl.pcaPlot(bl.table(further), {
  precomputed: true, pc1_col: "PC3", pc2_col: "PC4", x_label: "PC3", y_label: "PC4",
  color: "group", title: "", theme: "ggplot", palette: "ggplot",
}), "pca34.svg");

// How alike is every pair of samples, over all genes?
const alike = bl.corMatrix(level);
const pairs = alike.toArrays();
let least = Infinity;
samples.forEach((a, i) => samples.forEach((b, j) => { if (i !== j && a.group === b.group) least = Math.min(least, pairs[i][j]); }));
console.log(`least alike in a group: ${least.toFixed(4)}`);
// Each sample's group above its column, in pheatmap's colours and order.
const look = {
  order: "hierarchical", title: "Correlation of the samples", theme: "ggplot",
  row_labels_side: "right", column_label_angle: 90, width: 600, height: 600,
  column_annotations: { group: samples.map((s) => s.group) }, palette: "ggplot",
  annotation_colors: { group: { control: "#00d65c", knockdown: "#ff9289", overexpression: "#82b7ff" } },
};
bl.saveSvg(bl.clusteredHeatmap(alike, { ...look, colors: "rdylbu", border: "#999999" }), "heatmap.svg");
// The same in six blues without borders: the colours change how alike the samples look.
const blues = ["#eff3ff", "#c6dbef", "#9ecae1", "#6baed6", "#3182bd", "#08519c"];
bl.saveSvg(bl.clusteredHeatmap(alike, { ...look, colors: blues, border: false }), "heatmap_blues.svg");

// Save the results.
writeFileSync("pca.csv", csv(["sample", "group", "PC1", "PC2"], places.map((s) => [s.sample, s.group, s.PC1, s.PC2])));
writeFileSync("pca34.csv", csv(["sample", "group", "PC3", "PC4"], further.map((s) => [s.sample, s.group, s.PC3, s.PC4])));
writeFileSync("correlation.csv", csv(["sample", ...alike.columnNames], pairs.map((r, i) => [alike.rowNames[i], ...r])));
const geneNames = level.rowNames;
writeFileSync("vst.csv", csv(["gene", ...level.columnNames], values.map((r, i) => [geneNames[i], ...r])));
console.log("saved pca.csv pca34.csv correlation.csv vst.csv pca.svg pca34.svg heatmap.svg heatmap_blues.svg");
bl.dispose();
