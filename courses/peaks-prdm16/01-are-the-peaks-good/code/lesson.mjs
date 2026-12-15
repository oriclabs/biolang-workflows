// Are the peaks good? A peak file first, then the quality of every sample.
// ChIP-seq of H3K27ac in mouse cortex: three normal (WT) samples and three
// without PRDM16 (cKO), each with an input sample of the same chromatin.
import { BioLang } from "biolang";

const bl = await BioLang.create({ write: true });

/** A table's rows. A large table stays in BioLang's memory and is read 1000 rows at a time. */
function rows(table) {
  if (!table.page) return table.toRows();
  const out = [];
  while (out.length < table.rows) out.push(...table.page({ offset: out.length, limit: 1000 }).toRows());
  return out;
}
const min = (xs) => Math.min(...xs), max = (xs) => Math.max(...xs);

const metrics = rows(bl.readCsv("data/metrics.csv"));
console.log(`samples ${metrics.length}`);

// Read a peak file and see what each peak holds.
// A narrowPeak file is BED with four more columns; it has no header line.
const peaks = rows(bl.readTsv("data/WT_H3K27ac_ChIPseq_REP1_peaks.narrowPeak.gz", { header: false }))
  .map((p) => ({ chrom: p.col1, start: p.col2, end: p.col3, signal: p.col7, summit: p.col10, width: p.col3 - p.col2 }));
const widths = peaks.map((p) => p.width).sort((a, b) => a - b), half = widths.length >> 1;
console.log(`peaks ${peaks.length}`);
console.log(`median width ${(widths.length % 2 ? widths[half] : (widths[half - 1] + widths[half]) / 2).toFixed(0)}`);
console.log(`widest ${widths.at(-1)}`);
const top = peaks.reduce((best, p) => (p.signal > best.signal ? p : best));
console.log(`strongest ${top.chrom}:${top.start + top.summit}`);

// Did every sample get enough reads, and did they map?
// Samples in R's order (letters before case), last first, as the course's plots show them.
const bars = (table, y, title, axis, more, legend) => bl.layeredPlot(bl.table(table), {
  x: "sample", y, flip: true,
  x_levels: table.map((r) => r.sample).sort((a, b) => (a.toLowerCase() < b.toLowerCase() ? 1 : -1)),
  theme: "bw", minor_grid: true, width: 700, height: 450,
  title, title_align: "center", xlabel: "", ylabel: axis,
  legend, legend_title: "Antibody", legend_title_align: "center",
  layers: [{ geom: "col", fill_by: "antibody" }, ...more],
});
const dashed = (at, colour) => ({ geom: "hline", yintercept: at, color: colour, linetype: "dashed", linewidth: 1.5 });
const qc = metrics.map((r) => ({ ...r, millions: r.total_reads / 1e6 }));
bl.saveSvg(bars(qc, "millions", "Total reads", "Millions of reads", [dashed(20, "black")], true), "total_reads.svg");
bl.saveSvg(bars(qc, "mapped_reads_pct", "Mapping Rate", "Percent of Reads Mapped", [dashed(70, "black")], true), "mapping_rate.svg");
console.log(`under 20 million reads: ${qc.filter((r) => r.millions < 20).length}`);
console.log(`lowest mapping rate ${min(qc.map((r) => r.mapped_reads_pct))}%`);

// Is there more signal than noise?
// Strand cross-correlation and the reads in peaks exist only for the ChIP samples.
const chip = qc.filter((r) => r.antibody !== "input");
bl.saveSvg(bars(chip, "nsc", "Normalized Strand Cross-Correlation", "NSC coefficient", [], false), "nsc.svg");
bl.saveSvg(bars(chip, "rsc", "Relative Strand Cross-Correlation", "RSC Coefficient", [], false), "rsc.svg");
bl.saveSvg(bars(chip, "frip", "Fraction of Reads in Peaks", "FRiP", [], false), "frip.svg");
console.log(`lowest NSC ${min(chip.map((r) => r.nsc))} lowest RSC ${min(chip.map((r) => r.rsc))}`);
console.log(`FRiP from ${min(chip.map((r) => r.frip))} to ${max(chip.map((r) => r.frip))}`);

// Is each library complex enough, and are the peak counts alike?
bl.saveSvg(bars(qc, "nrf", "Non-Redundant Fraction", "Non-Redundant Fraction",
  [dashed(0.9, "#00ff00"), dashed(0.8, "orange"), dashed(0.5, "red")], true), "nrf.svg");
bl.saveSvg(bars(chip, "peak_count", "Number of Peaks", "Number of Peaks", [], false), "peaks.svg");
console.log(`lowest NRF ${min(qc.map((r) => r.nrf)).toFixed(3)}`);
console.log(`peaks from ${min(chip.map((r) => r.peak_count))} to ${max(chip.map((r) => r.peak_count))}`);

// Save the results.
// One row per sample, with ENCODE's guidelines for reads, mapping and library complexity.
const level = (n) => (n > 0.9 ? "ideal" : n >= 0.8 ? "compliant" : n >= 0.5 ? "acceptable" : "concerning");
const checked = qc.map((r) => ({
  sample: r.sample, antibody: r.antibody, genotype: r.genotype, millions: r.millions, mapped_reads_pct: r.mapped_reads_pct,
  nsc: r.nsc, rsc: r.rsc, frip: r.frip, nrf: r.nrf, peak_count: r.peak_count,
  enough_reads: r.millions >= 20, mapped: r.mapped_reads_pct >= 70, library: level(r.nrf),
}));
bl.writeCsv(bl.table(checked), "quality.csv");
console.log("saved quality.csv total_reads.svg mapping_rate.svg nsc.svg rsc.svg frip.svg nrf.svg peaks.svg");
