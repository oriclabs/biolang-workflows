// How many peaks do the replicates share? Peaks found in every replicate are the
// ones to trust; the others may be noise of one sample.
// ChIP-seq of H3K27ac in mouse cortex: the three normal (WT) replicates.
using System.Globalization;
using System.Text.Json.Nodes;
using BioLang;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
using var bl = new Session();

static JsonArray Strings(IEnumerable<string> xs) => new(xs.Select(x => (JsonNode)x).ToArray());

// Read the peaks of each replicate.
// Only where each peak is matters here: chromosome, start and end.
string[] reps = ["WT_H3K27ac_ChIPseq_REP1", "WT_H3K27ac_ChIPseq_REP2", "WT_H3K27ac_ChIPseq_REP3"];
Table Peaks(string name)
{
    var t = bl.ReadTsv($"data/{name}_peaks.narrowPeak.gz", new JsonObject { ["header"] = false });
    foreach (var (from, to) in new[] { ("col1", "chrom"), ("col2", "start"), ("col3", "end") }) t = bl.Rename(t, from, to);
    return bl.Select(t, Strings(["chrom", "start", "end"]));
}
var wt = reps.ToDictionary(r => r, Peaks);
foreach (var r in reps) Console.WriteLine($"{r} {wt[r].RowCount} peaks");

// Merge the peaks into regions and see which replicates have each.
// Peaks that overlap by a base or more join into one region, as ChIPpeakAnno's findOverlapsOfPeaks merges them.
var sets = new JsonObject();
foreach (var r in reps) sets[r] = wt[r];
var m = bl.IntervalMembership(sets);
Console.WriteLine($"regions {m.RowCount}");
var inside = reps.Select(r => m.Column<bool>(r)).ToArray();
var nSets = m.Column<long>("n_sets");
var groups = Enumerable.Range(0, m.RowCount)
    .Select(i => string.Join("&", reps.Where((r, k) => inside[k][i]).Select(r => r.Replace("WT_H3K27ac_ChIPseq_", ""))));
var counts = groups.GroupBy(g => g).Select(g => (Group: g.Key, Count: g.Count())).OrderByDescending(c => c.Count).ToArray();
foreach (var c in counts) Console.WriteLine($"{c.Group} {c.Count}");
Console.WriteLine($"in all three: {nSets.Count(n => n == 3)} of {m.RowCount} regions");

// Draw the overlaps as a Venn diagram.
// In the colours of the course, one circle for each replicate; the circles are not drawn to scale.
bl.SaveSvg(bl.Venn(m, new JsonObject {
    ["sets"] = Strings(reps), ["title"] = "", ["width"] = 700, ["height"] = 700,
    ["fill"] = Strings(["#CC79A7", "#56B4E9", "#F0E442"]), ["border"] = Strings(["#D55E00", "#0072B2", "#E69F00"]),
    ["name_colors"] = Strings(["#D55E00", "#0072B2", "#E69F00"]), ["opacity"] = 0.5, ["line_width"] = 1.5,
    ["name_size"] = 18, ["count_size"] = 16,
}), "venn.svg");

// Draw them as an UpSet plot.
// One column for each combination of replicates, the largest first, as UpSetR orders them by frequency.
bl.SaveSvg(bl.UpsetPlot(m, new JsonObject {
    ["sets"] = Strings(reps), ["order_by"] = "freq", ["text_scale"] = 1.5, ["width"] = 700, ["height"] = 500,
}), "upset.svg");

// Save the results.
// The regions with a peak in at least two replicates are the course's merged peaks.
var chrom = m.Column<string>("chrom");
var start = m.Column<long>("start");
var end = m.Column<long>("end");
var shared = new Table(["region", "chrom", "start", "end", "replicates"],
    Enumerable.Range(0, m.RowCount).Where(i => nSets[i] > 1)
        .Select(i => new JsonNode?[] { $"{chrom[i]}:{start[i]}-{end[i]}", chrom[i], start[i], end[i], nSets[i] }));
bl.WriteCsv(new Table(["group", "count"], counts.Select(c => new JsonNode?[] { c.Group, c.Count })), "counts.csv");
bl.WriteCsv(shared, "shared.csv");
Console.WriteLine($"saved counts.csv shared.csv ({shared.RowCount} regions) venn.svg upset.svg");
