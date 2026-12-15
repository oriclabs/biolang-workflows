// Are the samples alike? Read counts of mouse cerebellum, before and 4 and 8
// days after influenza infection, looked at before any test.
// Study GSE96870: 22 samples, female and male mice at day 0, 4 and 8.
using System.Globalization;
using System.Text.Json.Nodes;
using BioLang;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
using var bl = new Session();

static double Variance(double[] xs) { var m = xs.Average(); return xs.Sum(x => (x - m) * (x - m)) / (xs.Length - 1); }
static double Median(IEnumerable<double> xs)
{
    var s = xs.Order().ToArray();
    var h = s.Length / 2;
    return s.Length % 2 == 1 ? s[h] : (s[h - 1] + s[h]) / 2;
}
// R's quantile, type 7.
static double Quantile(IEnumerable<double> xs, double p)
{
    var s = xs.Order().ToArray();
    var h = (s.Length - 1) * p;
    var lo = (int)Math.Floor(h);
    return s[lo] + (h - lo) * (s[Math.Min(lo + 1, s.Length - 1)] - s[lo]);
}
// A number from the SDK, whether it came as an integer or not.
static double Num(JsonNode? x) => double.Parse(x!.ToJsonString(), CultureInfo.InvariantCulture);
static JsonArray Strings(IEnumerable<string> xs) => new(xs.Select(x => (JsonNode)x).ToArray());
static JsonArray Numbers(IEnumerable<double> xs) => new(xs.Select(x => (JsonNode)x).ToArray());
static JsonArray Rows(double[][] rows) => new(rows.Select(r => (JsonNode)Numbers(r)).ToArray());
static double[][] Columns(double[][] rows, int n) => Enumerable.Range(0, n).Select(j => rows.Select(r => r[j]).ToArray()).ToArray();

var countsAll = bl.ReadCsv("data/GSE96870_counts_cerebellum.csv.gz");
var sampleTable = bl.ReadCsv("data/GSE96870_coldata_cerebellum.csv");
var genesInfo = bl.ReadTsv("data/GSE96870_rowranges.tsv.gz");
Console.WriteLine($"genes {countsAll.RowCount} samples {sampleTable.RowCount}");

// Put the samples in order and name them.
// The course orders them by group, female before male, day 0 to day 8, and
// names each by sex, day and mouse.
string[] groups = ["Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8"];
var sc = sampleTable.Columns.ToList();
string Cell(JsonNode?[] row, string name) => row[sc.IndexOf(name)]!.ToString();
var info = sampleTable.Rows.Select((r, i) => (r, i))
    .OrderBy(x => Array.IndexOf(groups, $"{Cell(x.r, "sex")}_{Cell(x.r, "time")}")).ThenBy(x => x.i)
    .Select(x => x.r).ToArray();
var names = info.Select(r => Cell(r, "sample")).ToArray();
var sex = info.Select(r => Cell(r, "sex")).ToArray();
var time = info.Select(r => Cell(r, "time")).ToArray();
var group = info.Select((r, i) => $"{sex[i]}_{time[i]}").ToArray();
var labels = info.Select((r, i) => $"{group[i]}_{Cell(r, "mouse")}").ToArray();
var cc = countsAll.Columns.ToList();
Console.WriteLine($"every sample has counts: {names.All(cc.Contains).ToString().ToLowerInvariant()}");

// Leave out genes with too few reads.
// A gene needs more than 5 reads over all 22 samples.
var at = names.Select(cc.IndexOf).ToArray();
var geneAt = cc.IndexOf("gene");
var allReads = countsAll.Rows.Select(r => at.Select(j => Num(r[j])).ToArray()).ToArray();
var total = allReads.Select(r => r.Sum()).ToArray();
var keep = Enumerable.Range(0, total.Length).Where(i => total[i] > 5).ToArray();
Console.WriteLine($"genes with more than 5 reads: {keep.Length}");
Console.WriteLine($"more than 10: {total.Count(t => t > 10)}, more than 20: {total.Count(t => t > 20)}");
var gi = genesInfo.Columns.ToList();
var kindOf = new Dictionary<string, string>();
foreach (var g in genesInfo.Rows) kindOf.TryAdd(g[gi.IndexOf("gene")]!.ToString(), g[gi.IndexOf("gbkey")]!.ToString());
var geneNames = keep.Select(i => countsAll.Rows[i][geneAt]!.ToString()).ToArray();
var kinds = geneNames.Where(kindOf.ContainsKey).GroupBy(g => kindOf[g]).OrderBy(k => k.Key, StringComparer.Ordinal)
    .Select(k => (gbkey: k.Key, genes: k.Count())).ToArray();
foreach (var k in kinds) Console.WriteLine($"  {k.gbkey}: {k.genes}");
var reads = keep.Select(i => allReads[i]).ToArray();
var counts = new Table(["gene", .. names],
    reads.Select((r, i) => new JsonNode?[] { geneNames[i] }.Concat(r.Select(x => (JsonNode?)x)).ToArray()));

// Compare the library sizes.
// The reads counted in each sample, in millions, coloured by group.
var lib = Enumerable.Range(0, names.Length).Select(j => reads.Sum(r => r[j])).ToArray();
bl.SaveSvg(bl.LayeredPlot(new Table(["Label", "Group", "libSize"],
    names.Select((_, i) => new JsonNode?[] { labels[i], group[i], lib[i] / 1000000 })), new JsonObject {
    ["x"] = "Label", ["y"] = "libSize", ["fill_by"] = "Group", ["x_levels"] = Strings(labels), ["color_levels"] = Strings(groups),
    ["legend_title"] = "Group", ["layers"] = new JsonArray(new JsonObject { ["geom"] = "col" }), ["theme"] = "bw",
    ["xlabel"] = "Sample", ["ylabel"] = "Total count in millions", ["x_tick_angle"] = 45, ["x_tick_hjust"] = 1,
    ["x_tick_vjust"] = 1, ["width"] = 700, ["height"] = 700,
}), "lib_size.svg");
Console.WriteLine($"library sizes from {lib.Min() / 1000000:F1} to {lib.Max() / 1000000:F1} million");

// Work out the size factors.
// DESeq2's median of ratios: each sample against the geometric mean of every gene.
var factors = bl.SizeFactors(counts).Select(f => Num(f)).ToArray();
Console.WriteLine("size factors " + string.Join(" ", factors.Select(f => f.ToString("F4"))));
bl.SaveSvg(bl.LayeredPlot(new Table(["Group", "libSize", "sizeFactor"],
    names.Select((_, i) => new JsonNode?[] { group[i], lib[i], factors[i] })), new JsonObject {
    ["x"] = "libSize", ["y"] = "sizeFactor", ["color_by"] = "Group", ["color_levels"] = Strings(groups),
    ["layers"] = new JsonArray(new JsonObject { ["geom"] = "point", ["size"] = 5 }), ["theme"] = "bw", ["minor_grid"] = true,
    ["xlabel"] = "Library size", ["ylabel"] = "Size factor", ["width"] = 700, ["height"] = 700,
}), "size_factors.svg");

// See how the spread grows with the mean.
// meanSdPlot of vsn: each gene's standard deviation over the samples against
// its mean, counted in hexagons, with the running median in red.
void MeanSd(double[][] rows, string file)
{
    var means = rows.Select(r => r.Average()).ToArray();
    var sds = rows.Select(r => Math.Sqrt(Variance(r))).ToArray();
    // The running median: genes ranked by mean, the median sd in windows of
    // a tenth of them, every fortieth.
    var rankedSd = Enumerable.Range(0, rows.Length).OrderBy(i => means[i]).ThenBy(i => i).Select(i => sds[i]).ToArray();
    var n = rows.Length;
    var mids = Enumerable.Range(1, 39).Select(i => i * 0.025).ToArray();
    var line = new JsonObject {
        ["mean"] = Numbers(mids.Select(m => Quantile(means, m))),
        ["sd"] = Numbers(mids.Select(m => Median(Enumerable.Range(0, n).Where(k => Math.Abs((k + 1.0) / n - m) <= 0.05).Select(k => rankedSd[k])))),
    };
    bl.SaveSvg(bl.LayeredPlot(new Table(["mean", "sd"], means.Select((m, i) => new JsonNode?[] { m, sds[i] })), new JsonObject {
        ["x"] = "mean", ["y"] = "sd", ["fill_scale"] = "log", ["width"] = 700, ["height"] = 700,
        ["layers"] = new JsonArray(new JsonObject { ["geom"] = "hex", ["bins"] = 50 },
            new JsonObject { ["geom"] = "line", ["data"] = line, ["color"] = "red" }),
    }), file);
}
MeanSd(reads, "mean_sd_raw.svg");
// The variance stabilising transformation evens the spread out, as DESeq2's
// vst() with its 1000 spread genes.
var level = bl.ToTable(bl.Vst(counts, new JsonObject { ["nsub"] = 1000 })).Rows
    .Select(r => r.Skip(1).Select(x => Num(x)).ToArray()).ToArray();
MeanSd(level, "mean_sd_vst.svg");

// Measure how far apart the samples are.
// Euclidean distances between the samples' transformed levels, clustered.
var apart = bl.DistMatrix(bl.Matrix(Rows(Columns(level, names.Length))), "euclidean");
bl.SaveSvg(bl.ClusteredHeatmap(apart, new JsonObject {
    ["order"] = "hierarchical", ["distance"] = "given", ["linkage"] = "complete", ["style"] = "complexheatmap",
    ["row_labels"] = Strings(labels), ["col_labels"] = Strings(labels),
    ["colors"] = Strings(["#F7FBFF", "#DEEBF7", "#C6DBEF", "#9ECAE1", "#6BAED6", "#4292C6", "#2171B5", "#08519C", "#08306B"]),
    ["legend_title"] = "Euclidean\ndistance",
    ["column_annotations"] = new JsonObject { ["sex"] = Strings(sex), ["time"] = Strings(time) },
    ["annotation_order"] = Strings(["sex", "time"]), ["annotation_side"] = "bottom",
    ["annotation_colors"] = new JsonObject {
        ["sex"] = new JsonObject { ["Female"] = "red", ["Male"] = "blue" },
        ["time"] = new JsonObject { ["Day0"] = "yellow", ["Day4"] = "forestgreen", ["Day8"] = "#A020F0" } },
    ["width"] = 700, ["height"] = 700,
}), "distances.svg");
var d = bl.ToTable(apart).Rows.Select(r => r.Select(x => Num(x)).ToArray()).ToArray();
var sameGroup = Enumerable.Range(0, names.Length).Count(i =>
    group[i] == group[Enumerable.Range(0, names.Length).Where(j => j != i).OrderBy(j => d[i][j]).ThenBy(j => j).First()]);
Console.WriteLine($"samples whose nearest is of their own group: {sameGroup} of {names.Length}");

// Find the main directions of variation.
// PCA of the 500 genes whose levels vary most, centred, as DESeq2's plotPCA.
JsonNode TopPca(double[][] rows)
{
    var top = Enumerable.Range(0, rows.Length).OrderByDescending(i => Variance(rows[i])).ThenBy(i => i).Take(500)
        .Select(i => rows[i]).ToArray();
    return bl.Pca(Rows(Columns(top, names.Length)), 2);
}
// A component's sign means nothing: turn each so Female_Day0_9 lies below
// and left, as in the course.
var first = Array.IndexOf(labels, "Female_Day0_9");
double[][] PlacesOf(JsonNode p)
{
    var scores = p["scores"]!.AsArray().Select(r => r!.AsArray().Select(x => Num(x)).ToArray()).ToArray();
    var turn = new[] { 0, 1 }.Select(c => scores[first][c] > 0 ? -1.0 : 1.0).ToArray();
    return scores.Select(s => new[] { s[0] * turn[0], s[1] * turn[1] }).ToArray();
}
double[] Share(JsonNode p) => p["explained_variance_ratio"]!.AsArray().Select(x => Num(x)).ToArray();
Table Placed(double[][] at, string[] days, string[] who) => new(["sample", "sex", "time", "libSize", "PC1", "PC2"],
    names.Select((_, i) => new JsonNode?[] { who[i], sex[i], days[i], lib[i] / 1000000, at[i][0], at[i][1] }));
JsonObject Plot(double[] share, JsonObject extra)
{
    var o = new JsonObject {
        ["x"] = "PC1", ["y"] = "PC2",
        ["xlabel"] = $"PC1: {Math.Round(share[0] * 100)}% variance", ["ylabel"] = $"PC2: {Math.Round(share[1] * 100)}% variance",
        ["theme"] = "minimal", ["minor_grid"] = true, ["coord_fixed"] = true,
        ["layers"] = new JsonArray(new JsonObject { ["geom"] = "point", ["size"] = 5 }), ["width"] = 700, ["height"] = 700,
    };
    foreach (var (k, v) in extra) o[k] = v?.DeepClone();
    return o;
}
var p = TopPca(level);
var share = Share(p);
Console.WriteLine($"PC1 {share[0] * 100:F1}% PC2 {share[1] * 100:F1}% of the variance");
var places = PlacesOf(p);
bl.SaveSvg(bl.LayeredPlot(Placed(places, time, names), Plot(share, new JsonObject {
    ["color_by"] = "sex", ["shape_by"] = "time", ["palette"] = new JsonObject { ["Male"] = "blue", ["Female"] = "red" } })), "pca.svg");
// The exercise: the groups renamed sampleA to sampleF and the days shuffled,
// as if each "sample" were one donor measured at several times.
int[] shuffle = [9, 4, 7, 1, 2, 22, 12, 3, 18, 10, 6, 21, 17, 20, 19, 13, 14, 5, 11, 16, 8, 15];
string[] letters = ["sampleA", "sampleB", "sampleC", "sampleD", "sampleE", "sampleF"];
var donors = group.Select(g => letters[Array.IndexOf(groups, g)]).ToArray();
bl.SaveSvg(bl.LayeredPlot(Placed(places, shuffle.Select(i => time[i - 1]).ToArray(), donors),
    Plot(share, new JsonObject { ["color_by"] = "sample", ["shape_by"] = "time" })), "pca_exercise.svg");

// Colour the samples by library size.
// On the transformed levels the library size does not line up with the
// components; on the raw counts it is the first one.
JsonObject BySize() => new() { ["color_by"] = "libSize", ["palette"] = "viridis", ["legend_title"] = "Total count in millions" };
bl.SaveSvg(bl.LayeredPlot(Placed(places, time, names), Plot(share, BySize())), "pca_lib.svg");
var raw = TopPca(reads);
var rawShare = Share(raw);
Console.WriteLine($"raw counts: PC1 {rawShare[0] * 100:F1}% PC2 {rawShare[1] * 100:F1}%");
bl.SaveSvg(bl.LayeredPlot(Placed(PlacesOf(raw), time, names), Plot(rawShare, BySize())), "pca_lib_counts.svg");

// Save the results.
bl.WriteCsv(new Table(["sample", "label", "group", "lib_size_millions", "size_factor", "PC1", "PC2"],
    names.Select((n, i) => new JsonNode?[] { n, labels[i], group[i], lib[i] / 1000000, factors[i], places[i][0], places[i][1] })),
    "samples.csv");
bl.WriteCsv(new Table(["gbkey", "genes"], kinds.Select(k => new JsonNode?[] { k.gbkey, k.genes })), "gene_types.csv");
Console.WriteLine("saved samples.csv, gene_types.csv and the plots");
