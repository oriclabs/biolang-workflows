// Which genes change when cells make more, or less, of the protein MOV10?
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

// Compare every group with the control.
var design = bl.ModelMatrix(samples, "~ group",
    new JsonObject { ["rows"] = "sample", ["reference"] = new JsonObject { ["group"] = "control" } });
var fit = bl.NbFit(counts, design);
Console.WriteLine("size factors " + string.Join(" ", fit["size_factors"]!.AsArray().Select(f => $"{(double)f!:F4}")));

// How many genes change in each group?
// For each tested gene: name, change, statistic and adjusted p-value.
List<(string Gene, double Change, double Stat, double Padj)> Tested(JsonObject test)
{
    var table = test["results"]!["$table"]!;
    var columns = table["columns"]!.AsArray().Select(c => (string)c!).ToList();
    int gene = columns.IndexOf("gene"), change = columns.IndexOf("log2fc"), stat = columns.IndexOf("stat"), padj = columns.IndexOf("padj");
    return table["rows"]!.AsArray().Where(r => r![padj] is not null)
        .Select(r => ((string)r![gene]!, (double)r[change]!, (double)r[stat]!, (double)r[padj]!)).ToList();
}

var alpha = new JsonObject { ["alpha"] = 0.05 };
var tables = new Dictionary<string, JsonNode>();
var results = new Dictionary<string, List<(string Gene, double Change, double Stat, double Padj)>>();
foreach (var group in new[] { "overexpression", "knockdown" })
{
    var test = bl.NbTest(fit, "group" + group, alpha);
    tables[group] = test["results"]!;
    results[group] = Tested(test);
    var found = results[group].Where(g => g.Padj < 0.05).ToList();
    var up = found.Count(g => g.Change > 0);
    Console.WriteLine($"{group}: {found.Count} genes change, {up} up and {found.Count - up} down");
}

// Genes that differ between any of the three groups.
var same = bl.ModelMatrix(samples, "~ 1", new JsonObject { ["rows"] = "sample" });
var any = bl.NbTest(fit, new JsonObject { ["reduced"] = same }, alpha);
Console.WriteLine($"any difference: {any["summary"]!["significant"]} genes");

// The surest changes of the overexpression.
Console.WriteLine("gene log2fc stat");
foreach (var g in results["overexpression"].OrderByDescending(g => Math.Abs(g.Stat)).Take(5))
    Console.WriteLine($"{g.Gene} {g.Change:F3} {g.Stat:F1}");

// Save every gene.
tables["any"] = any["results"]!;
foreach (var (name, table) in tables)
    bl.WriteCsv(table, name + ".csv");
Console.WriteLine("saved overexpression.csv knockdown.csv any.csv");
