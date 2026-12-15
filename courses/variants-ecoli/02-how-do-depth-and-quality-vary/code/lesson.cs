// How do depth and quality vary along the genome? One table of variant calls,
// drawn layer by layer as ggplot2 draws it.
// Three E. coli samples of one population, after 5,000, 15,000 and 50,000
// generations. One row per variant of a sample.
using System.Globalization;
using System.Text.Json.Nodes;
using BioLang;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
using var bl = new Session();

var variants = bl.ToTable(bl.ReadCsv("data/combined_tidy_vcf.csv"));
Console.WriteLine($"variants {variants.RowCount}");
var ids = variants.Column<string>("sample_id");
var pos = variants.Column<double>("POS");
var dp = variants.Column<double>("DP");
var mq = variants.Column<double>("MQ");
var qual = variants.Column<double>("QUAL");
var indel = variants.Column<bool>("INDEL");
var rows = Enumerable.Range(0, variants.RowCount).ToArray();

// The options of each plot, with its size, as a JSON object.
JsonObject With(JsonObject options, params (string Key, JsonNode? Value)[] more)
{
    var all = (JsonObject)options.DeepClone();
    foreach (var (key, value) in more) all[key] = value;
    return all;
}
JsonArray Layer(string geom, params (string Key, JsonNode? Value)[] more) => [With(new JsonObject { ["geom"] = geom }, more)];
void Plot(JsonObject options, string file) =>
    bl.SaveSvg(bl.LayeredPlot(variants, With(options, ("width", 700), ("height", 500))), file);

// Plot the read depth along the genome.
// Each variant is a point: its position (POS) across, its read depth (DP) up.
var depth = new JsonObject { ["x"] = "POS", ["y"] = "DP" };
Plot(With(depth, ("layers", Layer("point"))), "depth.svg");
// Points half see-through show where they pile up, and a colour can be set for all.
Plot(With(depth, ("layers", Layer("point", ("alpha", 0.5)))), "depth_alpha.svg");
Plot(With(depth, ("layers", Layer("point", ("alpha", 0.5), ("color", "blue")))), "depth_blue.svg");
var deepest = rows.MaxBy(i => dp[i]);
Console.WriteLine($"deepest {dp[deepest]} at {pos[deepest]}");

// Colour the points by sample.
// A column mapped to colour gives each sample its own, and a legend.
var bySample = With(depth, ("color_by", "sample_id"));
Plot(With(bySample, ("layers", Layer("point", ("alpha", 0.5)))), "depth_samples.svg");
// Lines join each sample's variants in order of position.
Plot(With(bySample, ("layers", Layer("line", ("alpha", 0.5)))), "depth_lines.svg");

// Name the axes and give the plot a title.
var labelled = With(bySample, ("xlabel", "Base Pair Position"), ("ylabel", "Read Depth (DP)"), ("layers", Layer("point", ("alpha", 0.5))));
Plot(labelled, "depth_labels.svg");
Plot(With(labelled, ("title", "Read Depth vs. Position")), "depth_title.svg");
// The same for mapping quality (MQ), and the first plot again in another typeface.
var quality = new JsonObject
{
    ["x"] = "POS", ["y"] = "MQ", ["color_by"] = "sample_id", ["xlabel"] = "Base Pair Position",
    ["ylabel"] = "Mapping Quality (MQ)", ["layers"] = Layer("point"),
};
Plot(quality, "quality.svg");
Plot(With(labelled, ("title", "Read Depth vs. Position"), ("font_family", "Bookman")), "depth_font.svg");

// Split the plot into one panel for each sample.
// Panels side by side, as facet_grid(~ sample_id), or one above another, as facet_grid(sample_id ~ .).
Plot(With(quality, ("facet_by", "sample_id"), ("facet_layout", "columns")), "quality_columns.svg");
Plot(With(quality, ("facet_by", "sample_id"), ("facet_layout", "rows")), "quality_rows.svg");
// A white background without grid lines, as theme_bw() and no panel grid.
Plot(With(quality, ("facet_by", "sample_id"), ("facet_layout", "rows"), ("theme", "bw"),
    ("vertical_grid", false), ("horizontal_grid", false)), "quality_white.svg");
Plot(With(quality, ("y", "QUAL"), ("ylabel", "PHRED-sacled Quality (QUAL)"), ("facet_by", "sample_id"), ("facet_layout", "rows")),
    "qual_rows.svg");
Console.WriteLine($"calls with MQ below 40: {mq.Count(m => m < 40)}");

// Count the indels of each sample.
// A bar layer counts the rows of each value of x: here false and true.
var bars = new JsonObject { ["x"] = "INDEL", ["facet_by"] = "sample_id", ["facet_layout"] = "rows", ["layers"] = Layer("bar") };
Plot(With(bars, ("fill_by", "sample_id")), "indels.svg");
Plot(With(bars, ("color_by", "sample_id"), ("legend", false)), "indels_outline.svg");
var samples = rows.GroupBy(i => ids[i]).OrderBy(g => g.Key, StringComparer.Ordinal).ToArray();
foreach (var g in samples) Console.WriteLine($"{g.Key} {g.Count(i => !indel[i])} SNPs {g.Count(i => indel[i])} indels");

// How is the read depth spread?
// A density curve is a smoothed histogram whose area is 1.
var density = new JsonObject { ["x"] = "DP", ["layers"] = Layer("density") };
Plot(density, "depth_density.svg");
Plot(new JsonObject { ["x"] = "DP", ["fill_by"] = "sample_id", ["theme"] = "bw", ["layers"] = Layer("density", ("alpha", 0.5)) },
    "depth_density_samples.svg");
var curve = bl.LayeredPlot(variants, With(density, ("format", "data")))!;
var points = bl.ToTable(curve["panels"]![0]!["layers"]![0]!["curves"]![0]!["data"]);
var xs = points.Column<double>("x");
var ys = points.Column<double>("density");
var peak = Enumerable.Range(0, ys.Count).MaxBy(i => ys[i]);
Console.WriteLine($"most common depth about {xs[peak]:F1}");

// Save the results.
bl.WriteCsv(new Table(["sample_id", "snps", "indels"],
    samples.Select(g => new JsonNode?[] { g.Key, g.Count(i => !indel[i]), g.Count(i => indel[i]) })), "indels.csv");
bl.WriteCsv(new Table(["sample_id", "variants", "mean_DP", "mean_MQ", "mean_QUAL"],
    samples.Select(g => new JsonNode?[] { g.Key, g.Count(), g.Average(i => dp[i]), g.Average(i => mq[i]), g.Average(i => qual[i]) })),
    "samples.csv");
Console.WriteLine("saved indels.csv samples.csv and 17 plots");
