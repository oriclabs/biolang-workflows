// Are the samples what they say they are? Samples of one group should be alike,
// and the groups should be the largest difference between them.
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
var groups = samples.Column<string>("group").ToArray();
Console.WriteLine($"genes {counts.RowCount} samples {samples.RowCount}");

// Put the counts on a scale where a gene's spread does not grow with its level.
var level = bl.Vst(counts);
var genes = bl.ToTable(level);
var values = genes.Rows.Select(r => names.Select(n => (double)r[genes.Columns.ToList().IndexOf(n)]!).ToArray()).ToArray();

// The principal components of the 500 genes that vary the most.
static double Variance(double[] xs) { var m = xs.Average(); return xs.Sum(x => (x - m) * (x - m)) / (xs.Length - 1); }
var top = Enumerable.Range(0, values.Length).OrderByDescending(i => Variance(values[i])).ThenBy(i => i).Take(500).ToArray();
var rows = new JsonArray(names.Select((_, j) => (JsonNode)new JsonArray(top.Select(i => (JsonNode)values[i][j]).ToArray())).ToArray());
var p = bl.Pca(rows, 2);
var share = p["explained_variance_ratio"]!.AsArray().Select(x => (double)x!).ToArray();
Console.WriteLine($"PC1 {share[0] * 100:F1}% PC2 {share[1] * 100:F1}%");
var scores = p["scores"]!.AsArray().Select(r => r!.AsArray().Select(x => (double)x!).ToArray()).ToArray();
// The sign of a component means nothing: turn each so that OE.1 is positive.
var turn = new[] { 0, 1 }.Select(c => scores[2][c] < 0 ? -1.0 : 1.0).ToArray();
var places = new Table(["sample", "group", "PC1", "PC2"],
    names.Select((n, i) => new JsonNode?[] { n, groups[i], scores[i][0] * turn[0], scores[i][1] * turn[1] }));
foreach (var s in places.Rows) Console.WriteLine($"{s[0]} {s[1]} {(double)s[2]!:F2} {(double)s[3]!:F2}");
bl.SaveSvg(bl.PcaPlot(places, new JsonObject {
    ["precomputed"] = true, ["color"] = "group", ["title"] = "Samples", ["theme"] = "ggplot", ["palette"] = "ggplot",
    ["pc1_variance_percent"] = share[0] * 100, ["pc2_variance_percent"] = share[1] * 100,
}), "pca.svg");

// The third and fourth components, over all genes.
// A difference smaller than the groups can still show on later components.
var all = new JsonArray(names.Select((_, j) => (JsonNode)new JsonArray(values.Select(r => (JsonNode)r[j]).ToArray())).ToArray());
var q = bl.Pca(all, 4);
var more = q["explained_variance_ratio"]!.AsArray().Select(x => (double)x!).ToArray();
Console.WriteLine($"PC3 {more[2] * 100:F1}% PC4 {more[3] * 100:F1}%");
var later = q["scores"]!.AsArray().Select(r => r!.AsArray().Select(x => (double)x!).ToArray()).ToArray();
var turn34 = new[] { 2, 3 }.Select(c => later[2][c] < 0 ? -1.0 : 1.0).ToArray();
var further = new Table(["sample", "group", "PC3", "PC4"],
    names.Select((n, i) => new JsonNode?[] { n, groups[i], later[i][2] * turn34[0], later[i][3] * turn34[1] }));
bl.SaveSvg(bl.PcaPlot(further, new JsonObject {
    ["precomputed"] = true, ["pc1_col"] = "PC3", ["pc2_col"] = "PC4", ["x_label"] = "PC3", ["y_label"] = "PC4",
    ["color"] = "group", ["title"] = "", ["theme"] = "ggplot", ["palette"] = "ggplot",
}), "pca34.svg");

// How alike is every pair of samples, over all genes?
var alike = bl.CorMatrix(level);
var pairs = bl.ToTable(alike);
var least = double.MaxValue;
for (var i = 0; i < names.Length; i++)
    for (var j = 0; j < names.Length; j++)
        if (i != j && groups[i] == groups[j]) least = Math.Min(least, (double)pairs.Rows[i][j + 1]!);
Console.WriteLine($"least alike in a group: {least:F4}");
// Each sample's group above its column, in pheatmap's colours and order.
JsonObject Look(JsonNode colours, JsonNode border) => new JsonObject {
    ["order"] = "hierarchical", ["title"] = "Correlation of the samples", ["theme"] = "ggplot",
    ["row_labels_side"] = "right", ["column_label_angle"] = 90, ["width"] = 600, ["height"] = 600,
    ["column_annotations"] = new JsonObject { ["group"] = new JsonArray(groups.Select(g => (JsonNode)g).ToArray()) },
    ["palette"] = "ggplot",
    ["annotation_colors"] = new JsonObject { ["group"] = new JsonObject {
        ["control"] = "#00d65c", ["knockdown"] = "#ff9289", ["overexpression"] = "#82b7ff" } },
    ["colors"] = colours, ["border"] = border,
};
bl.SaveSvg(bl.ClusteredHeatmap(alike, Look("rdylbu", "#999999")), "heatmap.svg");
// The same in six blues without borders: the colours change how alike the samples look.
bl.SaveSvg(bl.ClusteredHeatmap(alike, Look(new JsonArray("#eff3ff", "#c6dbef", "#9ecae1", "#6baed6", "#3182bd", "#08519c"), false)),
    "heatmap_blues.svg");

// Save the results.
bl.WriteCsv(places, "pca.csv");
bl.WriteCsv(further, "pca34.csv");
bl.WriteCsv(bl.Rename(pairs, "name", "sample"), "correlation.csv");
bl.WriteCsv(bl.Rename(genes, "name", "gene"), "vst.csv");
Console.WriteLine("saved pca.csv pca34.csv correlation.csv vst.csv pca.svg pca34.svg heatmap.svg heatmap_blues.svg");
