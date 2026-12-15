// Which genes change when cells make more, or less, of the protein MOV10?
// Counts of study GSE50499: three control samples, two with MOV10 knocked down
// and three that make too much of it.
import { BioLang } from "biolang";

const bl = await BioLang.create({ write: true });

/** A table's rows. A large table stays in BioLang's memory and is read 1000 rows at a time. */
function rows(table) {
  if (!table.page) return table.toRows();
  const out = [];
  while (out.length < table.rows) out.push(...table.page({ offset: out.length, limit: 1000 }).toRows());
  return out;
}

const counts = bl.readTsv("data/GSE50499_GEO_Ceman_counts.txt.gz");
const samples = bl.table([
  ...["KD.2", "KD.3"].map((sample) => ({ sample, group: "knockdown" })),
  ...["OE.1", "OE.2", "OE.3"].map((sample) => ({ sample, group: "overexpression" })),
  ...["IR.1", "IR.2", "IR.3"].map((sample) => ({ sample, group: "control" })),
]);
console.log(`genes ${counts.rows ?? counts.toRows().length} samples 8`);

// Compare every group with the control.
const design = bl.modelMatrix(samples, "~ group", { rows: "sample", reference: { group: "control" } });
const fit = bl.nbFit(counts, design);
console.log("size factors", [...fit.size_factors].map((f) => f.toFixed(4)).join(" "));

// How many genes change in each group?
const tests = {}, results = {};
for (const group of ["overexpression", "knockdown"]) {
  tests[group] = bl.nbTest(fit, `group${group}`, { alpha: 0.05 }).results;
  results[group] = rows(tests[group]).filter((g) => g.padj !== null);
  const found = results[group].filter((g) => g.padj < 0.05);
  const up = found.filter((g) => g.log2fc > 0).length;
  console.log(`${group}: ${found.length} genes change, ${up} up and ${found.length - up} down`);
}

// Genes that differ between any of the three groups.
const same = bl.modelMatrix(samples, "~ 1", { rows: "sample" });
const any = bl.nbTest(fit, { reduced: same }, { alpha: 0.05 });
console.log(`any difference: ${any.summary.significant} genes`);

// The surest changes of the overexpression.
console.log("gene log2fc stat");
const surest = results.overexpression.sort((a, b) => Math.abs(b.stat) - Math.abs(a.stat));
for (const g of surest.slice(0, 5)) console.log(`${g.gene} ${g.log2fc.toFixed(3)} ${g.stat.toFixed(1)}`);

// Save every gene.
tests.any = any.results;
for (const [name, table] of Object.entries(tests)) bl.writeCsv(table, `${name}.csv`);
console.log("saved overexpression.csv knockdown.csv any.csv");
bl.dispose();
