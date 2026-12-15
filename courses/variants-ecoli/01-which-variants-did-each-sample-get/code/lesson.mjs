// Which variants did each sample get? A table of variant calls, the bases
// the SNPs change to, and the counts that sum up each sample.
// Three E. coli samples from a long-term evolution experiment, each called
// against the ancestor's genome. One row per variant of a sample.
import { BioLang } from "biolang";

const bl = await BioLang.create({ write: true });
const variants = bl.readCsv("data/combined_tidy_vcf.csv").toRows();
console.log(`variants ${variants.length} columns ${Object.keys(variants[0]).length}`);

// Which bases do the SNPs change to?
// A SNP's ALT is one base; an indel's is longer. Bars as R's plot() of a factor draws them.
const snps = variants.filter((v) => ["A", "C", "G", "T"].includes(v.ALT)).map((v) => ({ ALT: v.ALT }));
const counts = new Map();
for (const s of snps) counts.set(s.ALT, (counts.get(s.ALT) ?? 0) + 1);
const bases = [...counts].map(([base, count]) => ({ base, count })).sort((a, b) => (a.base < b.base ? -1 : 1));
for (const b of bases) console.log(`${b.base} ${b.count}`);
const bars = (levels) => bl.layeredPlot(bl.table(snps), {
  x: "ALT", x_levels: levels, theme: "base", width: 504, height: 504,
  xlabel: "", ylabel: "", legend: false, layers: [{ geom: "bar" }],
});
bl.saveSvg(bars(bases.map((b) => b.base)), "snps.svg");
// The same bars from the rarest base to the commonest.
const rising = [...bases].sort((a, b) => a.count - b.count);
bl.saveSvg(bars(rising.map((b) => b.base)), "snps_ordered.svg");
console.log(`rarest ${rising[0].base} commonest ${rising[3].base}`);

// Which calls pass a filter?
// Each filter keeps the rows for which its test is true.
const first = variants.filter((v) => v.sample_id === "SRR2584863");
console.log(`SRR2584863 ${first.length}`);
console.log(`SRR2584863 with QUAL >= 100: ${first.filter((v) => v.QUAL >= 100).length}`);
console.log(`SRR2584863 with MQ >= 50 or QUAL >= 100: ${first.filter((v) => v.MQ >= 50 || v.QUAL >= 100).length}`);
const window = variants.filter((v) => v.POS >= 1e6 && v.POS <= 2e6 && v.QUAL > 200 && !v.INDEL);
console.log(`SNPs between 1 and 2 Mb with QUAL > 200: ${window.length}`);

// How sure is each call?
// QUAL is PHRED-scaled: the chance that the site does not vary is 10^(-QUAL/10).
const sure = variants.map((v) => ({ ...v, POLPROB: 1 - 10 ** -(v.QUAL / 10) }));
const least = sure.reduce((low, v) => (v.POLPROB < low.POLPROB ? v : low));
console.log(`least sure: QUAL ${least.QUAL} POLPROB ${least.POLPROB.toFixed(4)}`);

// How many variants does each sample have, and how deep are they?
// DP is the number of reads that cover the site.
const median = (xs) => {
  const s = [...xs].sort((a, b) => a - b), half = s.length >> 1;
  return s.length % 2 ? s[half] : (s[half - 1] + s[half]) / 2;
};
const ids = [...new Set(variants.map((v) => v.sample_id))].sort();
const samples = ids.map((id) => {
  const rows = variants.filter((v) => v.sample_id === id), depth = rows.map((v) => v.DP);
  return {
    sample_id: id, variants: rows.length, indels: rows.filter((v) => v.INDEL).length,
    mean_DP: depth.reduce((a, b) => a + b, 0) / depth.length, median_DP: median(depth),
    min_DP: Math.min(...depth), max_DP: Math.max(...depth),
  };
});
for (const s of samples) console.log(`${s.sample_id} ${s.variants} variants, ${s.indels} indels, mean DP ${s.mean_DP.toFixed(2)}`);
console.log(`indels ${variants.filter((v) => v.INDEL).length}`);

// Save the results.
bl.writeCsv(bl.table(bases), "alt_bases.csv");
bl.writeCsv(bl.table(samples), "samples.csv");
console.log("saved alt_bases.csv samples.csv snps.svg snps_ordered.svg");
