// Are the samples alike? Read counts of mouse cerebellum, before and 4 and 8
// days after influenza infection, looked at before any test.
// Study GSE96870: 22 samples, female and male mice at day 0, 4 and 8.
import { writeFileSync } from "node:fs";
import { BioLang } from "biolang";

const bl = await BioLang.create({ write: true });

const csv = (head, rows) => [head, ...rows].map((r) => r.join(",")).join("\n") + "\n";
const sum = (xs) => xs.reduce((a, b) => a + b, 0);
const mean = (xs) => sum(xs) / xs.length;
const variance = (xs) => { const m = mean(xs); return sum(xs.map((x) => (x - m) ** 2)) / (xs.length - 1); };
const median = (xs) => { const s = [...xs].sort((a, b) => a - b); const h = s.length >> 1; return s.length % 2 ? s[h] : (s[h - 1] + s[h]) / 2; };
// R's quantile, type 7.
const quantile = (xs, p) => { const s = [...xs].sort((a, b) => a - b); const h = (s.length - 1) * p; const lo = Math.floor(h); return s[lo] + (h - lo) * ((s[Math.min(lo + 1, s.length - 1)]) - s[lo]); };

const countsAll = bl.readCsv("data/GSE96870_counts_cerebellum.csv.gz").toRows();
const sampleRows = bl.readCsv("data/GSE96870_coldata_cerebellum.csv").toRows();
const genesInfo = bl.readTsv("data/GSE96870_rowranges.tsv.gz").toRows();
console.log(`genes ${countsAll.length} samples ${sampleRows.length}`);

// Put the samples in order and name them.
// The course orders them by group, female before male, day 0 to day 8, and
// names each by sex, day and mouse.
const groups = ["Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8"];
const info = sampleRows
  .map((s) => ({ ...s, Label: `${s.sex}_${s.time}_${s.mouse}`, Group: `${s.sex}_${s.time}` }))
  .map((s, i) => ({ s, i }))
  .sort((a, b) => groups.indexOf(a.s.Group) - groups.indexOf(b.s.Group) || a.i - b.i)
  .map(({ s }) => s);
const names = info.map((s) => s.sample);
const labels = info.map((s) => s.Label);
console.log(`every sample has counts: ${names.every((s) => s in countsAll[0])}`);

// Leave out genes with too few reads.
// A gene needs more than 5 reads over all 22 samples.
const total = (g) => sum(names.map((s) => g[s]));
const kept = countsAll.filter((g) => total(g) > 5).map((g) => Object.fromEntries([["gene", g.gene], ...names.map((s) => [s, g[s]])]));
console.log(`genes with more than 5 reads: ${kept.length}`);
console.log(`more than 10: ${countsAll.filter((g) => total(g) > 10).length}, more than 20: ${countsAll.filter((g) => total(g) > 20).length}`);
const kindOf = new Map(genesInfo.map((g) => [g.gene, g.gbkey]));
const tally = new Map();
for (const g of kept) { const k = kindOf.get(g.gene); if (k !== undefined) tally.set(k, (tally.get(k) ?? 0) + 1); }
const kinds = [...tally].sort((a, b) => (a[0] < b[0] ? -1 : 1)).map(([gbkey, genes]) => ({ gbkey, genes }));
for (const k of kinds) console.log(`  ${k.gbkey}: ${k.genes}`);
const counts = bl.table(kept);

// Compare the library sizes.
// The reads counted in each sample, in millions, coloured by group.
const lib = names.map((s) => sum(kept.map((g) => g[s])));
const bySample = info.map((s, i) => ({ ...s, libSize: lib[i] / 1000000 }));
bl.saveSvg(bl.layeredPlot(bl.table(bySample), {
  x: "Label", y: "libSize", fill_by: "Group", x_levels: labels, color_levels: groups, legend_title: "Group",
  layers: [{ geom: "col" }], theme: "bw", xlabel: "Sample", ylabel: "Total count in millions",
  x_tick_angle: 45, x_tick_hjust: 1, x_tick_vjust: 1, width: 700, height: 700,
}), "lib_size.svg");
console.log(`library sizes from ${(Math.min(...lib) / 1000000).toFixed(1)} to ${(Math.max(...lib) / 1000000).toFixed(1)} million`);

// Work out the size factors.
// DESeq2's median of ratios: each sample against the geometric mean of every gene.
const factors = bl.sizeFactors(counts);
console.log("size factors " + factors.map((f) => f.toFixed(4)).join(" "));
bl.saveSvg(bl.layeredPlot(bl.table(info.map((s, i) => ({ ...s, libSize: lib[i], sizeFactor: factors[i] }))), {
  x: "libSize", y: "sizeFactor", color_by: "Group", color_levels: groups, layers: [{ geom: "point", size: 5 }],
  theme: "bw", minor_grid: true, xlabel: "Library size", ylabel: "Size factor", width: 700, height: 700,
}), "size_factors.svg");

// See how the spread grows with the mean.
// meanSdPlot of vsn: each gene's standard deviation over the samples against
// its mean, counted in hexagons, with the running median in red.
const meanSd = (rows, file) => {
  const genes = rows.map((v) => ({ mean: mean(v), sd: Math.sqrt(variance(v)) }));
  // The running median: genes ranked by mean, the median sd in windows of
  // a tenth of them, every fortieth.
  const rankedSd = genes.map((g, i) => [g.mean, i, g.sd]).sort((a, b) => a[0] - b[0] || a[1] - b[1]).map((r) => r[2]);
  const n = genes.length;
  const means = genes.map((g) => g.mean);
  const line = { mean: [], sd: [] };
  for (let i = 1; i < 40; i++) {
    const mid = i * 0.025;
    line.mean.push(quantile(means, mid));
    line.sd.push(median(rankedSd.filter((_, k) => Math.abs((k + 1) / n - mid) <= 0.05)));
  }
  bl.saveSvg(bl.layeredPlot(bl.table(genes), {
    x: "mean", y: "sd", fill_scale: "log", width: 700, height: 700,
    layers: [{ geom: "hex", bins: 50 }, { geom: "line", data: line, color: "red" }],
  }), file);
};
meanSd(kept.map((g) => names.map((s) => g[s])), "mean_sd_raw.svg");
// The variance stabilising transformation evens the spread out, as DESeq2's
// vst() with its 1000 spread genes.
const level = bl.vst(counts, { nsub: 1000 }).toArrays();
meanSd(level, "mean_sd_vst.svg");

// Measure how far apart the samples are.
// Euclidean distances between the samples' transformed levels, clustered.
const bySampleLevels = names.map((_, j) => level.map((r) => r[j]));
const apart = bl.distMatrix(bl.matrix(bySampleLevels), "euclidean");
const blues = ["#F7FBFF", "#DEEBF7", "#C6DBEF", "#9ECAE1", "#6BAED6", "#4292C6", "#2171B5", "#08519C", "#08306B"];
bl.saveSvg(bl.clusteredHeatmap(apart, {
  order: "hierarchical", distance: "given", linkage: "complete", style: "complexheatmap",
  row_labels: labels, col_labels: labels, colors: blues, legend_title: "Euclidean\ndistance",
  column_annotations: { sex: info.map((s) => s.sex), time: info.map((s) => s.time) },
  annotation_order: ["sex", "time"], annotation_side: "bottom",
  annotation_colors: { sex: { Female: "red", Male: "blue" }, time: { Day0: "yellow", Day4: "forestgreen", Day8: "#A020F0" } },
  width: 700, height: 700,
}), "distances.svg");
const d = apart.toArrays();
const nearest = d.map((row, i) => row.map((v, j) => [j === i ? Infinity : v, j]).sort((a, b) => a[0] - b[0])[0][1]);
const sameGroup = nearest.filter((j, i) => info[i].Group === info[j].Group).length;
console.log(`samples whose nearest is of their own group: ${sameGroup} of ${names.length}`);

// Find the main directions of variation.
// PCA of the 500 genes whose levels vary most, centred, as DESeq2's plotPCA.
const topPca = (rows) => {
  const top = rows.map((r, i) => [variance(r), i]).sort((a, b) => b[0] - a[0] || a[1] - b[1]).slice(0, 500).map(([, i]) => rows[i]);
  return bl.pca(names.map((_, j) => top.map((r) => r[j])), 2);
};
// A component's sign means nothing: turn each so Female_Day0_9 lies below
// and left, as in the course.
const placesOf = (p) => {
  const first = labels.indexOf("Female_Day0_9");
  const turn = [0, 1].map((c) => (p.scores[first][c] > 0 ? -1 : 1));
  return info.map((s, i) => ({ ...s, libSize: lib[i] / 1000000, PC1: p.scores[i][0] * turn[0], PC2: p.scores[i][1] * turn[1] }));
};
const p = topPca(level);
const share = p.explained_variance_ratio;
const pct = (x) => Math.round(x * 100);
console.log(`PC1 ${(share[0] * 100).toFixed(1)}% PC2 ${(share[1] * 100).toFixed(1)}% of the variance`);
const places = placesOf(p);
const axes = {
  xlabel: `PC1: ${pct(share[0])}% variance`, ylabel: `PC2: ${pct(share[1])}% variance`,
  theme: "minimal", minor_grid: true, coord_fixed: true, layers: [{ geom: "point", size: 5 }], width: 700, height: 700,
};
bl.saveSvg(bl.layeredPlot(bl.table(places), {
  x: "PC1", y: "PC2", color_by: "sex", shape_by: "time", palette: { Male: "blue", Female: "red" }, ...axes,
}), "pca.svg");
// The exercise: the groups renamed sampleA to sampleF and the days shuffled,
// as if each "sample" were one donor measured at several times.
const shuffle = [9, 4, 7, 1, 2, 22, 12, 3, 18, 10, 6, 21, 17, 20, 19, 13, 14, 5, 11, 16, 8, 15];
const letters = ["sampleA", "sampleB", "sampleC", "sampleD", "sampleE", "sampleF"];
const exercise = places.map((s, i) => ({ ...s, sample: letters[groups.indexOf(s.Group)], time: places[shuffle[i] - 1].time }));
bl.saveSvg(bl.layeredPlot(bl.table(exercise), { x: "PC1", y: "PC2", color_by: "sample", shape_by: "time", ...axes }), "pca_exercise.svg");

// Colour the samples by library size.
// On the transformed levels the library size does not line up with the
// components; on the raw counts it is the first one.
const bySize = { x: "PC1", y: "PC2", color_by: "libSize", palette: "viridis", legend_title: "Total count in millions" };
bl.saveSvg(bl.layeredPlot(bl.table(places), { ...bySize, ...axes }), "pca_lib.svg");
const raw = topPca(kept.map((g) => names.map((s) => g[s])));
const rawShare = raw.explained_variance_ratio;
console.log(`raw counts: PC1 ${(rawShare[0] * 100).toFixed(1)}% PC2 ${(rawShare[1] * 100).toFixed(1)}%`);
bl.saveSvg(bl.layeredPlot(bl.table(placesOf(raw)), {
  ...bySize, ...axes, xlabel: `PC1: ${pct(rawShare[0])}% variance`, ylabel: `PC2: ${pct(rawShare[1])}% variance`,
}), "pca_lib_counts.svg");

// Save the results.
writeFileSync("samples.csv", csv(["sample", "label", "group", "lib_size_millions", "size_factor", "PC1", "PC2"],
  places.map((s, i) => [s.sample, s.Label, s.Group, s.libSize, factors[i], s.PC1, s.PC2])));
writeFileSync("gene_types.csv", csv(["gbkey", "genes"], kinds.map((k) => [k.gbkey, k.genes])));
console.log("saved samples.csv, gene_types.csv and the plots");
bl.dispose();
