// Which variants did each sample get? A table of variant calls, the bases
// the SNPs change to, and the counts that sum up each sample.
// Three E. coli samples from a long-term evolution experiment, each called
// against the ancestor's genome. One row per variant of a sample.
using System.Globalization;
using System.Text.Json.Nodes;
using BioLang;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
using var bl = new Session();

var variants = bl.ToTable(bl.ReadCsv("data/combined_tidy_vcf.csv"));
Console.WriteLine($"variants {variants.RowCount} columns {variants.Columns.Count}");
var ids = variants.Column<string>("sample_id");
var alt = variants.Column<string?>("ALT");
var pos = variants.Column<double>("POS");
var qual = variants.Column<double>("QUAL");
var mq = variants.Column<double>("MQ");
var depth = variants.Column<double>("DP");
var indel = variants.Column<bool>("INDEL");
var rows = Enumerable.Range(0, variants.RowCount).ToArray();

// Which bases do the SNPs change to?
// A SNP's ALT is one base; an indel's is longer. Bars as R's plot() of a factor draws them.
string[] letters = ["A", "C", "G", "T"];
var snps = rows.Where(i => letters.Contains(alt[i])).Select(i => alt[i]!).ToArray();
var bases = snps.GroupBy(b => b).Select(g => (Base: g.Key, Count: g.Count())).OrderBy(b => b.Base, StringComparer.Ordinal).ToArray();
foreach (var b in bases) Console.WriteLine($"{b.Base} {b.Count}");
JsonNode? Bars(IEnumerable<string> levels) => bl.LayeredPlot(
    new Table(["ALT"], snps.Select(b => new JsonNode?[] { b })),
    new JsonObject
    {
        ["x"] = "ALT", ["x_levels"] = new JsonArray(levels.Select(l => (JsonNode)l).ToArray()), ["theme"] = "base",
        ["width"] = 504, ["height"] = 504, ["xlabel"] = "", ["ylabel"] = "", ["legend"] = false,
        ["layers"] = new JsonArray(new JsonObject { ["geom"] = "bar" }),
    });
bl.SaveSvg(Bars(bases.Select(b => b.Base)), "snps.svg");
// The same bars from the rarest base to the commonest.
var rising = bases.OrderBy(b => b.Count).ToArray();
bl.SaveSvg(Bars(rising.Select(b => b.Base)), "snps_ordered.svg");
Console.WriteLine($"rarest {rising[0].Base} commonest {rising[3].Base}");

// Which calls pass a filter?
// Each filter keeps the rows for which its test is true.
var first = rows.Where(i => ids[i] == "SRR2584863").ToArray();
Console.WriteLine($"SRR2584863 {first.Length}");
Console.WriteLine($"SRR2584863 with QUAL >= 100: {first.Count(i => qual[i] >= 100)}");
Console.WriteLine($"SRR2584863 with MQ >= 50 or QUAL >= 100: {first.Count(i => mq[i] >= 50 || qual[i] >= 100)}");
var window = rows.Count(i => pos[i] >= 1e6 && pos[i] <= 2e6 && qual[i] > 200 && !indel[i]);
Console.WriteLine($"SNPs between 1 and 2 Mb with QUAL > 200: {window}");

// How sure is each call?
// QUAL is PHRED-scaled: the chance that the site does not vary is 10^(-QUAL/10).
var polprob = rows.Select(i => 1 - Math.Pow(10, -qual[i] / 10)).ToArray();
var least = rows.MinBy(i => polprob[i]);
Console.WriteLine($"least sure: QUAL {qual[least]} POLPROB {polprob[least]:F4}");

// How many variants does each sample have, and how deep are they?
// DP is the number of reads that cover the site.
static double Median(double[] xs)
{
    var s = xs.Order().ToArray();
    var half = s.Length / 2;
    return s.Length % 2 == 1 ? s[half] : (s[half - 1] + s[half]) / 2;
}
var samples = rows.GroupBy(i => ids[i]).OrderBy(g => g.Key, StringComparer.Ordinal).Select(g =>
{
    var dp = g.Select(i => depth[i]).ToArray();
    return (Id: g.Key, Variants: g.Count(), Indels: g.Count(i => indel[i]),
        Mean: dp.Average(), Median: Median(dp), Min: dp.Min(), Max: dp.Max());
}).ToArray();
foreach (var s in samples) Console.WriteLine($"{s.Id} {s.Variants} variants, {s.Indels} indels, mean DP {s.Mean:F2}");
Console.WriteLine($"indels {indel.Count(x => x)}");

// Save the results.
bl.WriteCsv(new Table(["base", "count"], bases.Select(b => new JsonNode?[] { b.Base, b.Count })), "alt_bases.csv");
bl.WriteCsv(new Table(["sample_id", "variants", "indels", "mean_DP", "median_DP", "min_DP", "max_DP"],
    samples.Select(s => new JsonNode?[] { s.Id, s.Variants, s.Indels, s.Mean, s.Median, s.Min, s.Max })), "samples.csv");
Console.WriteLine("saved alt_bases.csv samples.csv snps.svg snps_ordered.svg");
