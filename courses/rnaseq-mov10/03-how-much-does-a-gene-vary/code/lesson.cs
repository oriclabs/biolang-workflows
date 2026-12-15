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

// Correct for how deeply each sample was sequenced.
var factors = bl.SizeFactors(counts).Select(f => (double)f!).ToArray();
Console.WriteLine("size factors " + string.Join(" ", factors.Select(f => $"{f:F4}")));
var raw = names.Select(n => counts.Column<double>(n).ToArray()).ToArray();
var scaled = raw.Select((column, i) => column.Select(x => x / factors[i]).ToArray()).ToArray();
var genesInFile = counts.Column<string>(counts.Columns[0]).ToArray();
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
var sorted = tested.Select(r => (double)r[Col("dispersion")]!).Order().ToArray();
var median = sorted.Length % 2 == 1 ? sorted[sorted.Length / 2] : (sorted[sorted.Length / 2 - 1] + sorted[sorted.Length / 2]) / 2;
Console.WriteLine($"typical dispersion: {median:F4}");

// Plot the dispersions.
var estimates = new[] { ("gene_dispersion", "gene's own"), ("trend_dispersion", "curve"), ("dispersion", "final") };
var points = new Table(["gene", "mean", "dispersion", "estimate"],
    tested.SelectMany(r => estimates.Select(e => new JsonNode?[] {
        r[Col("gene")]!.DeepClone(), r[Col("base_mean")]!.DeepClone(), r[Col(e.Item1)]!.DeepClone(), e.Item2 })));
bl.SavePng(bl.LayeredPlot(points, new JsonObject {
    ["x"] = "mean", ["y"] = "dispersion", ["color_by"] = "estimate", ["x_scale"] = "log10", ["y_scale"] = "log10",
    ["layers"] = new JsonArray(new JsonObject { ["geom"] = "point", ["alpha"] = 0.3 }), ["title"] = "Dispersion of each gene",
}), "dispersions.png");

// Save the results.
bl.WriteCsv(normalized, "normalized.csv");
bl.WriteCsv(bl.Select(genes, new JsonArray("gene", "base_mean", "gene_dispersion", "trend_dispersion", "dispersion")), "dispersions.csv");
Console.WriteLine("saved normalized.csv dispersions.csv and the plot");
