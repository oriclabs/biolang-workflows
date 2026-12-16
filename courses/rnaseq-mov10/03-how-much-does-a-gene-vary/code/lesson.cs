// How deeply was each sample sequenced, and how much does each gene vary
// between samples of one group? The model of the first lesson needs both.
// Counts of study GSE50499: three control samples, two with MOV10 knocked down
// and three that make too much of it.
using System.Globalization;
using System.Text.Json.Nodes;
using BioLang;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
using var bl = new Session();

var counts = bl.ReadTsv("data/GSE50499_GEO_Ceman_counts.txt.gz");
var samples = new Table(["sample", "group"], [
    ["KD.2", "knockdown"], ["KD.3", "knockdown"],
    ["OE.1", "overexpression"], ["OE.2", "overexpression"], ["OE.3", "overexpression"],
    ["IR.1", "control"], ["IR.2", "control"], ["IR.3", "control"],
]);
var names = samples.Column<string>("sample").ToArray();
Console.WriteLine($"genes {counts.RowCount} samples {samples.RowCount}");

// Look at how the counts are spread.
// Most genes have few reads and a few very many. Between samples of one group,
// a count would vary as much as its mean if it were Poisson: the red line.
static double MedianOf(IEnumerable<double> values)
{
    var sorted = values.Order().ToArray();
    var middle = sorted.Length / 2;
    return sorted.Length % 2 == 1 ? sorted[middle] : (sorted[middle - 1] + sorted[middle]) / 2;
}
bl.SaveSvg(bl.Histogram(new JsonArray(counts.Column<double>("OE.1").Select(v => (JsonNode)v).ToArray()), new JsonObject {
    ["bins"] = 200, ["theme"] = "ggplot", ["title"] = "", ["xlabel"] = "Raw expression counts",
    ["ylabel"] = "Number of genes", ["width"] = 600, ["height"] = 400,
}), "counts.svg");
var genesInFile = counts.Column<string>(counts.Columns[0]).ToArray();
var controls = new[] { "IR.1", "IR.2", "IR.3" }.Select(s => counts.Column<double>(s).ToArray()).ToArray();
var means = genesInFile.Select((_, r) => controls.Sum(c => c[r]) / controls.Length).ToArray();
var variances = genesInFile.Select((_, r) => controls.Sum(c => (c[r] - means[r]) * (c[r] - means[r])) / (controls.Length - 1)).ToArray();
var spread = new Table(["gene", "mean_counts", "variance_counts"],
    genesInFile.Select((g, r) => new JsonNode?[] { g, means[r], variances[r] }));
var read = Enumerable.Range(0, means.Length).Where(r => means[r] > 0).ToArray();
Console.WriteLine($"variance over mean, median of {read.Length} genes: {MedianOf(read.Select(r => variances[r] / means[r])):F2}");
bl.SavePng(bl.LayeredPlot(spread, new JsonObject {
    ["x"] = "mean_counts", ["y"] = "variance_counts", ["x_scale"] = "log10", ["y_scale"] = "log10",
    ["x_limits"] = new JsonArray(1, 1e9), ["y_limits"] = new JsonArray(1, 1e9), ["expand"] = 0.05,
    ["x_breaks"] = new JsonArray(100, 100000, 100000000), ["y_breaks"] = new JsonArray(100, 100000, 100000000),
    ["theme"] = "grey", ["width"] = 600, ["height"] = 400, ["names"] = false,
    ["layers"] = new JsonArray(new JsonObject { ["geom"] = "point" },
        new JsonObject { ["geom"] = "abline", ["intercept"] = 0, ["slope"] = 1, ["color"] = "red", ["linewidth"] = 1.5 }),
}), "mean_variance.png");

// Correct for how deeply each sample was sequenced.
var factors = bl.SizeFactors(counts).Select(f => (double)f!).ToArray();
Console.WriteLine("size factors " + string.Join(" ", factors.Select(f => $"{f:F4}")));
var raw = names.Select(n => counts.Column<double>(n).ToArray()).ToArray();
var scaled = raw.Select((column, i) => column.Select(x => x / factors[i]).ToArray()).ToArray();
var normalized = new Table(["gene", .. names],
    genesInFile.Select((g, r) => new JsonNode?[] { g }.Concat(scaled.Select(c => (JsonNode?)c[r])).ToArray()));
static string Millions(double[][] columns) => string.Join(" ", columns.Select(c => $"{c.Sum() / 1000000:F2}"));
Console.WriteLine("reads in millions " + Millions(raw));
Console.WriteLine("normalized in millions " + Millions(scaled));

// Estimate how much each gene varies.
var design = bl.ModelMatrix(samples, "~ group",
    new JsonObject { ["rows"] = "sample", ["reference"] = new JsonObject { ["group"] = "control" } });
var fit = bl.NbFit(counts, design);
var genes = bl.ToTable(fit["genes"]);
var tested = genes.Rows.Where(r => r[genes.Columns.ToList().IndexOf("gene_dispersion")] is not null).ToList();
int Col(string name) => genes.Columns.ToList().IndexOf(name);
Console.WriteLine($"genes with reads: {tested.Count}");
Console.WriteLine($"kept their own value: {tested.Count(r => (bool)r[Col("dispersion_outlier")]!)} genes");
Console.WriteLine($"typical dispersion: {MedianOf(tested.Select(r => (double)r[Col("dispersion")]!)):F4}");

// Plot the dispersions.
// As DESeq2's plotDispEsts draws them: each gene's own estimate in black, the
// curve in red, the final values in blue, those that kept their own circled.
bl.SavePng(bl.DispersionPlot(fit), "dispersions.png");

// Save the results.
bl.WriteCsv(spread, "spread.csv");
bl.WriteCsv(normalized, "normalized.csv");
bl.WriteCsv(bl.Select(genes, new JsonArray("gene", "base_mean", "gene_dispersion", "trend_dispersion", "dispersion")), "dispersions.csv");
Console.WriteLine("saved spread.csv normalized.csv dispersions.csv and the plots");
