// How many peaks do the replicates share? Peaks found in every replicate are the
// ones to trust; the others may be noise of one sample.
// ChIP-seq of H3K27ac in mouse cortex: the three normal (WT) replicates.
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

// Read the peaks of each replicate.
// Only where each peak is matters here: chromosome, start and end.
const reps = ["WT_H3K27ac_ChIPseq_REP1", "WT_H3K27ac_ChIPseq_REP2", "WT_H3K27ac_ChIPseq_REP3"];
const peaks = (name) => {
  let t = bl.readTsv(`data/${name}_peaks.narrowPeak.gz`, { header: false });
  for (const [from, to] of [["col1", "chrom"], ["col2", "start"], ["col3", "end"]]) t = bl.rename(t, from, to);
  return bl.select(t, ["chrom", "start", "end"]);
};
const wt = Object.fromEntries(reps.map((r) => [r, peaks(r)]));
for (const r of reps) console.log(`${r} ${wt[r].rows} peaks`);

// Merge the peaks into regions and see which replicates have each.
// Peaks that overlap by a base or more join into one region, as ChIPpeakAnno's findOverlapsOfPeaks merges them.
const membership = bl.intervalMembership(wt);
const m = rows(membership);
console.log(`regions ${m.length}`);
const tally = new Map();
for (const row of m) {
  const group = reps.filter((r) => row[r]).map((r) => r.replace("WT_H3K27ac_ChIPseq_", "")).join("&");
  tally.set(group, (tally.get(group) ?? 0) + 1);
}
const counts = [...tally].sort((a, b) => b[1] - a[1]);
for (const [group, count] of counts) console.log(`${group} ${count}`);
console.log(`in all three: ${m.filter((r) => r.n_sets === 3).length} of ${m.length} regions`);

// Draw the overlaps as a Venn diagram.
// In the colours of the course, one circle for each replicate; the circles are not drawn to scale.
bl.saveSvg(bl.venn(membership, {
  sets: reps, title: "", width: 700, height: 700,
  fill: ["#CC79A7", "#56B4E9", "#F0E442"], border: ["#D55E00", "#0072B2", "#E69F00"],
  name_colors: ["#D55E00", "#0072B2", "#E69F00"], opacity: 0.5, line_width: 1.5, name_size: 18, count_size: 16,
}), "venn.svg");

// Draw them as an UpSet plot.
// One column for each combination of replicates, the largest first, as UpSetR orders them by frequency.
bl.saveSvg(bl.upsetPlot(membership, { sets: reps, order_by: "freq", text_scale: 1.5, width: 700, height: 500 }), "upset.svg");

// Save the results.
// The regions with a peak in at least two replicates are the course's merged peaks.
const shared = m.filter((r) => r.n_sets > 1).map((r) => [`${r.chrom}:${r.start}-${r.end}`, r.chrom, r.start, r.end, r.n_sets]);
writeFileSync("counts.csv", csv(["group", "count"], counts));
writeFileSync("shared.csv", csv(["region", "chrom", "start", "end", "replicates"], shared));
console.log(`saved counts.csv shared.csv (${shared.length} regions) venn.svg upset.svg`);
