// How large is each change, and how sure is it? A gene with few reads can
// show a large change by chance; shrinking says how large it surely is.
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
Console.WriteLine($"genes {counts.RowCount} samples {samples.RowCount}");

// Test the overexpression against the control.
var design = bl.ModelMatrix(samples, "~ group",
    new JsonObject { ["rows"] = "sample", ["reference"] = new JsonObject { ["group"] = "control" } });
var fit = bl.NbFit(counts, design);
var test = bl.NbTest(fit, "groupoverexpression", new JsonObject { ["alpha"] = 0.05 });
var s = test!["summary"]!;
Console.WriteLine($"no reads: {s["no_counts"]} genes");
Console.WriteLine($"an outlying count: {s["outliers"]} genes");
Console.WriteLine($"too few reads to count: {s["low_mean"]} genes");
Console.WriteLine($"change: {s["significant"]} genes, {s["up"]} up and {s["down"]} down");

// Shrink the changes where the evidence is weak.
var shrunk = bl.ToTable(bl.NbShrink(fit, "groupoverexpression")!["results"]);
// Both tables have a row for each gene, in the same order.
var results = bl.ToTable(test["results"]);
var genes = new Table([.. results.Columns, "shrunk", "shrunk_sd"], results.Rows.Select((r, i) =>
    r.Select(v => v?.DeepClone()).Concat([shrunk.Rows[i][shrunk.Columns.ToList().IndexOf("log2fc")]?.DeepClone(),
        shrunk.Rows[i][shrunk.Columns.ToList().IndexOf("posterior_sd")]?.DeepClone()]).ToArray()));
int Col(string name) => genes.Columns.ToList().IndexOf(name);
var tested = genes.Rows.Where(g => g[Col("padj")] is not null).ToList();
int Doubled(string column) => tested.Count(g => Math.Abs((double)g[Col(column)]!) > 1);
Console.WriteLine($"more than doubled or halved: {Doubled("log2fc")} genes, {Doubled("shrunk")} after shrinking");

// Draw the changes against the mean level.
// As DESeq2's plotMA draws them: genes with padj below 0.05 in blue,
// and changes beyond 2 as triangles at the edge.
JsonNode? Ma(string column, string title) => bl.MaPlot(genes, new JsonObject {
    ["a"] = "base_mean", ["m"] = column, ["alpha"] = 0.05, ["y_limits"] = new JsonArray(-2, 2),
    ["x_scale"] = "log10", ["xlabel"] = "mean of normalized counts", ["ylabel"] = "log2 fold change", ["title"] = title,
});
bl.SavePng(Ma("log2fc", "Overexpression against control"), "ma.png");
bl.SavePng(Ma("shrunk", "The same changes, shrunk"), "ma_shrunk.png");

// Save the results.
bl.WriteCsv(bl.Select(genes, new JsonArray("gene", "base_mean", "log2fc", "se", "pvalue", "padj", "shrunk", "shrunk_sd")), "overexpression.csv");
Console.WriteLine("saved overexpression.csv and the plots");
