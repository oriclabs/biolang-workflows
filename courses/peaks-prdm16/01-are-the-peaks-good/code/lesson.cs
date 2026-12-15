// Are the peaks good? A peak file first, then the quality of every sample.
// ChIP-seq of H3K27ac in mouse cortex: three normal (WT) samples and three
// without PRDM16 (cKO), each with an input sample of the same chromatin.
using System.Globalization;
using System.Text.Json.Nodes;
using BioLang;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
using var bl = new Session();

var metrics = bl.ToTable(bl.ReadCsv("data/metrics.csv"));
Console.WriteLine($"samples {metrics.RowCount}");

// Read a peak file and see what each peak holds.
// A narrowPeak file is BED with four more columns; it has no header line.
var peaks = bl.ReadTsv("data/WT_H3K27ac_ChIPseq_REP1_peaks.narrowPeak.gz", new JsonObject { ["header"] = false });
var starts = peaks.Column<long>("col2");
var widths = peaks.Column<long>("col3").Select((end, i) => end - starts[i]).ToArray();
var sorted = widths.Order().ToArray();
var half = sorted.Length / 2;
Console.WriteLine($"peaks {peaks.RowCount}");
Console.WriteLine($"median width {(sorted.Length % 2 == 1 ? sorted[half] : (sorted[half - 1] + sorted[half]) / 2.0):F0}");
Console.WriteLine($"widest {sorted[^1]}");
var signal = peaks.Column<double>("col7");
var top = Enumerable.Range(0, peaks.RowCount).MaxBy(i => signal[i]);
Console.WriteLine($"strongest {peaks.Column<string>("col1")[top]}:{starts[top] + peaks.Column<long>("col10")[top]}");

// Did every sample get enough reads, and did they map?
// Samples in R's order (letters before case), last first, as the course's plots show them.
var columns = metrics.Columns.Append("millions").ToArray();
var qc = metrics.Rows.Select(r => r.Append((JsonNode)((double)r[metrics.Columns.ToList().IndexOf("total_reads")]! / 1e6)).ToArray()).ToList();
double Value(JsonNode?[] row, string column) => (double)row[Array.IndexOf(columns, column)]!;
string Text(JsonNode?[] row, string column) => (string)row[Array.IndexOf(columns, column)]!;

JsonNode? Bars(List<JsonNode?[]> table, string y, string title, string axis, JsonNode[] more, bool legend)
{
    var order = table.Select(r => Text(r, "sample")).OrderByDescending(s => s.ToLowerInvariant(), StringComparer.Ordinal);
    var layers = new JsonArray(new JsonObject { ["geom"] = "col", ["fill_by"] = "antibody" });
    foreach (var layer in more) layers.Add(layer);
    return bl.LayeredPlot(new Table(columns, table.Select(r => r.Select(v => v?.DeepClone()).ToArray())), new JsonObject
    {
        ["x"] = "sample", ["y"] = y, ["flip"] = true, ["x_levels"] = new JsonArray(order.Select(s => (JsonNode)s).ToArray()),
        ["theme"] = "bw", ["minor_grid"] = true, ["width"] = 700, ["height"] = 450,
        ["title"] = title, ["title_align"] = "center", ["xlabel"] = "", ["ylabel"] = axis,
        ["legend"] = legend, ["legend_title"] = "Antibody", ["legend_title_align"] = "center",
        ["layers"] = layers,
    });
}
JsonNode Dashed(double at, string colour) =>
    new JsonObject { ["geom"] = "hline", ["yintercept"] = at, ["color"] = colour, ["linetype"] = "dashed", ["linewidth"] = 1.5 };
bl.SaveSvg(Bars(qc, "millions", "Total reads", "Millions of reads", [Dashed(20, "black")], true), "total_reads.svg");
bl.SaveSvg(Bars(qc, "mapped_reads_pct", "Mapping Rate", "Percent of Reads Mapped", [Dashed(70, "black")], true), "mapping_rate.svg");
Console.WriteLine($"under 20 million reads: {qc.Count(r => Value(r, "millions") < 20)}");
Console.WriteLine($"lowest mapping rate {qc.Min(r => Value(r, "mapped_reads_pct"))}%");

// Is there more signal than noise?
// Strand cross-correlation and the reads in peaks exist only for the ChIP samples.
var chip = qc.Where(r => Text(r, "antibody") != "input").ToList();
bl.SaveSvg(Bars(chip, "nsc", "Normalized Strand Cross-Correlation", "NSC coefficient", [], false), "nsc.svg");
bl.SaveSvg(Bars(chip, "rsc", "Relative Strand Cross-Correlation", "RSC Coefficient", [], false), "rsc.svg");
bl.SaveSvg(Bars(chip, "frip", "Fraction of Reads in Peaks", "FRiP", [], false), "frip.svg");
Console.WriteLine($"lowest NSC {chip.Min(r => Value(r, "nsc"))} lowest RSC {chip.Min(r => Value(r, "rsc"))}");
Console.WriteLine($"FRiP from {chip.Min(r => Value(r, "frip"))} to {chip.Max(r => Value(r, "frip"))}");

// Is each library complex enough, and are the peak counts alike?
bl.SaveSvg(Bars(qc, "nrf", "Non-Redundant Fraction", "Non-Redundant Fraction",
    [Dashed(0.9, "#00ff00"), Dashed(0.8, "orange"), Dashed(0.5, "red")], true), "nrf.svg");
bl.SaveSvg(Bars(chip, "peak_count", "Number of Peaks", "Number of Peaks", [], false), "peaks.svg");
Console.WriteLine($"lowest NRF {qc.Min(r => Value(r, "nrf")):F3}");
Console.WriteLine($"peaks from {chip.Min(r => Value(r, "peak_count"))} to {chip.Max(r => Value(r, "peak_count"))}");

// Save the results.
// One row per sample, with ENCODE's guidelines for reads, mapping and library complexity.
string Level(double n) => n > 0.9 ? "ideal" : n >= 0.8 ? "compliant" : n >= 0.5 ? "acceptable" : "concerning";
string[] keep = ["sample", "antibody", "genotype", "millions", "mapped_reads_pct", "nsc", "rsc", "frip", "nrf", "peak_count"];
var checkedRows = qc.Select(r => keep.Select(c => r[Array.IndexOf(columns, c)]?.DeepClone())
    .Append(Value(r, "millions") >= 20).Append(Value(r, "mapped_reads_pct") >= 70).Append(Level(Value(r, "nrf"))).ToArray());
bl.WriteCsv(new Table([.. keep, "enough_reads", "mapped", "library"], checkedRows), "quality.csv");
Console.WriteLine("saved quality.csv total_reads.svg mapping_rate.svg nsc.svg rsc.svg frip.svg nrf.svg peaks.svg");
