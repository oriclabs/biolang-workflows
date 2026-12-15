// How alike are the samples? Reads across the whole genome first, then the
// strength of each sample's peaks.
// ChIP-seq of H3K27ac in mouse cortex: three normal (WT) samples and three without PRDM16 (cKO).
import { writeFileSync } from "node:fs";
import { BioLang } from "biolang";

const bl = await BioLang.create({ write: true });

/** A table's rows. A large table stays in BioLang's memory and is read 1000 rows at a time. */
function rows(table) {
  if (!table.page) return table.toRows();
  const out = [];
  while (out.length < table.rows) out.push(...table.page({ offset: out.length, limit: 1000 }).toRows());
  return out;
}
const csv = (head, lines) => [head, ...lines].map((r) => r.join(",")).join("\n") + "\n";
const median = (xs) => {
  const s = [...xs].sort((a, b) => a - b), h = s.length >> 1;
  return s.length % 2 ? s[h] : (s[h - 1] + s[h]) / 2;
};
/** Ranks, largest first; values that tie share the mean of their ranks, as R's rank() gives them. */
function ranksDown(xs) {
  const order = xs.map((x, i) => i).sort((a, b) => xs[b] - xs[a] || a - b);
  const out = new Array(xs.length);
  for (let i = 0; i < order.length; ) {
    let j = i;
    while (j + 1 < order.length && xs[order[j + 1]] === xs[order[i]]) j++;
    for (let k = i; k <= j; k++) out[order[k]] = (i + j) / 2 + 1;
    i = j + 1;
  }
  return out;
}

// Read the reads in bins of the genome.
// deepTools multiBamSummary counted each sample's reads in 10 kb bins; its names keep their quotes.
const raw = rows(bl.readTsv("data/multiBAMsummary_noinput.tab.gz"));
const names = ["cKO_1", "cKO_2", "cKO_3", "WT_1", "WT_2", "WT_3"];
const chrom = Object.keys(raw[0])[0];
const counts = raw.map((r) => ({ bin: `${r[chrom]}:${r["'start'"]}`, ...Object.fromEntries(names.map((n) => [n, r[`'${n}'`]])) }));
const genotype = names.map((n) => n.split("_")[0]);
console.log(`bins ${counts.length} samples ${names.length}`);

// Where does each sample sit on the principal components?
// The counts on a scale where a bin's spread does not grow with its level, as DESeq2's vst() makes it.
const level = bl.vst(bl.table(counts), { nsub: 1000 });
const values = level.toArrays();
const p = bl.pca(names.map((_, j) => values.map((r) => r[j])), 2);
const share = p.explained_variance_ratio;
console.log(`PC1 ${(share[0] * 100).toFixed(1)}% PC2 ${(share[1] * 100).toFixed(1)}%`);
// The sign of a component means nothing: turn PC1 so that WT_3 is positive, and PC2 so that WT_1 is.
const turn = [[0, 5], [1, 3]].map(([c, s]) => (p.scores[s][c] < 0 ? -1 : 1));
const places = names.map((sample, i) => ({ sample, genotype: genotype[i], PC1: p.scores[i][0] * turn[0], PC2: p.scores[i][1] * turn[1] }));
for (const s of places) console.log(`${s.sample} ${s.PC1.toFixed(2)} ${s.PC2.toFixed(2)}`);
bl.saveSvg(bl.layeredPlot(bl.table(places), {
  x: "PC1", y: "PC2", color_by: "genotype", theme: "bw", width: 700, height: 500,
  xlabel: `PC1 (${Math.round(share[0] * 100)}% of variance)`, ylabel: `PC2 (${Math.round(share[1] * 100)}% of variance)`,
  x_expand: [0.3, 0.3], axis_size: 22.9, tick_size: 19.1,
  layers: [{ geom: "point" }, { geom: "text", label: "sample", repel: true }],
}), "pca.svg");

// How alike is every pair of samples?
// The correlation of the transformed counts over all bins, clustered, with each genotype above its column.
const alike = bl.corMatrix(level);
const pairs = alike.toArrays();
let least = Infinity;
names.forEach((a, i) => names.forEach((b, j) => { if (i !== j && genotype[i] === genotype[j]) least = Math.min(least, pairs[i][j]); }));
console.log(`least alike in a group: ${least.toFixed(4)}`);
const ylOrRd = ["#FFFFB2", "#FED976", "#FEB24C", "#FD8D3C", "#F03B20", "#BD0026"];
bl.saveSvg(bl.clusteredHeatmap(alike, {
  order: "hierarchical", title: "", theme: "ggplot", colors: ylOrRd, border: "#999999",
  column_annotations: { genotype }, palette: "ggplot", legend_title: "",
  annotation_colors: { genotype: { cKO: "#00DAE0", WT: "#FF9289" } },
  row_labels_side: "right", column_label_angle: 90, width: 700, height: 600,
}), "heatmap.svg");

// How strong are each sample's peaks?
// Each sample's peaks, strongest first: the signal column of the narrowPeak file against its rank.
const samples = ["cKO", "WT"].flatMap((g) => [1, 2, 3].map((r) => `${g}_H3K27ac_ChIPseq_REP${r}`));
const ranked = samples.map((s) => {
  const enrichment = rows(bl.readTsv(`data/${s}_peaks.narrowPeak.gz`, { header: false })).map((p) => p.col7);
  const rank = ranksDown(enrichment);
  return enrichment.map((e, i) => ({ reps: s, peak_enrichment: e, peak_rank: rank[i] }));
});
const every = ranked.flat();
const rankPlot = (t, title) => bl.layeredPlot(bl.table(t), {
  x: "peak_rank", y: "peak_enrichment", color_by: "reps", theme: "bw", width: 700, height: 500,
  title, title_align: "center", xlabel: "Peak rank", ylabel: "Peak enrichment", legend_title: "",
  vertical_grid: false, horizontal_grid: false,
  layers: [{ geom: "line" }, { geom: "hline", yintercept: 4, linetype: "dashed", color: "red" }],
});
bl.saveSvg(rankPlot(every.filter((r) => r.reps.startsWith("WT")), "WT samples"), "wt_rank.svg");
bl.saveSvg(rankPlot(every.filter((r) => r.reps.startsWith("cKO")), "cKO samples"), "cko_rank.svg");
const strength = samples.map((s, i) => {
  const e = ranked[i].map((r) => r.peak_enrichment);
  return { sample: s, genotype: s.split("_")[0], peaks: e.length, median_enrichment: median(e), above_4: e.filter((x) => x >= 4).length };
});
for (const s of strength) console.log(`${s.sample} peaks ${s.peaks} median ${s.median_enrichment.toFixed(2)} at least 4: ${s.above_4}`);

// How are the enrichments spread in each genotype?
// The course's dashed black line is the median of the last file it read, WT replicate 3.
const middle = median(ranked[5].map((r) => r.peak_enrichment));
console.log(`median line at ${middle.toFixed(4)}`);
const both = every.map((r) => ({ ...r, genotype: r.reps.split("_")[0] }));
bl.saveSvg(bl.layeredPlot(bl.table(both), {
  x: "peak_enrichment", fill_by: "genotype", theme: "bw", width: 700, height: 500,
  title: "Histogram of peak enrichment values", title_align: "center", xlabel: "Peak enrichment",
  legend_title: "", vertical_grid: false, horizontal_grid: false,
  layers: [{ geom: "histogram" }, { geom: "vline", xintercept: middle, linetype: "dashed" },
    { geom: "vline", xintercept: 4, linetype: "dashed", color: "red" }],
}), "histogram.svg");

// Save the results.
writeFileSync("pca.csv", csv(["sample", "genotype", "PC1", "PC2"], places.map((s) => [s.sample, s.genotype, s.PC1, s.PC2])));
writeFileSync("correlation.csv", csv(["sample", ...alike.columnNames], pairs.map((r, i) => [alike.rowNames[i], ...r])));
writeFileSync("enrichment.csv", csv(["sample", "genotype", "peaks", "median_enrichment", "above_4"],
  strength.map((s) => [s.sample, s.genotype, s.peaks, s.median_enrichment, s.above_4])));
const bins = level.rowNames; // read once: there are 273,121
writeFileSync("vst.csv", csv(["bin", ...level.columnNames], values.map((r, i) => [bins[i], ...r])));
console.log("saved pca.csv correlation.csv enrichment.csv vst.csv pca.svg heatmap.svg wt_rank.svg cko_rank.svg histogram.svg");
