// How alike are the samples? Reads across the whole genome first, then the
// strength of each sample's peaks.
// ChIP-seq of H3K27ac in mouse cortex: three normal (WT) samples and three without PRDM16 (cKO).
using System.Globalization;
using System.Text.Json.Nodes;
using BioLang;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
using var bl = new Session();

static double Median(IEnumerable<double> xs)
{
    var s = xs.Order().ToArray();
    var h = s.Length / 2;
    return s.Length % 2 == 1 ? s[h] : (s[h - 1] + s[h]) / 2;
}

// Ranks, largest first; values that tie share the mean of their ranks, as R's rank() gives them.
static double[] RanksDown(double[] xs)
{
    var order = Enumerable.Range(0, xs.Length).OrderByDescending(i => xs[i]).ThenBy(i => i).ToArray();
    var ranks = new double[xs.Length];
    for (var i = 0; i < order.Length;)
    {
        var j = i;
        while (j + 1 < order.Length && xs[order[j + 1]] == xs[order[i]]) j++;
        for (var k = i; k <= j; k++) ranks[order[k]] = (i + j) / 2.0 + 1;
        i = j + 1;
    }
    return ranks;
}

static JsonArray Strings(IEnumerable<string> xs) => new(xs.Select(x => (JsonNode)x).ToArray());

// Read the reads in bins of the genome.
// deepTools multiBamSummary counted each sample's reads in 10 kb bins; its names keep their quotes.
var raw = bl.ReadTsv("data/multiBAMsummary_noinput.tab.gz");
string[] names = ["cKO_1", "cKO_2", "cKO_3", "WT_1", "WT_2", "WT_3"];
var columns = raw.Columns.ToList();
var at = names.Select(n => columns.IndexOf($"'{n}'")).ToArray();
var start = columns.IndexOf("'start'");
var counts = new Table(["bin", .. names], raw.Rows.Select(r =>
    new JsonNode?[] { $"{r[0]}:{r[start]}" }.Concat(at.Select(j => r[j]?.DeepClone())).ToArray()));
var genotype = names.Select(n => n.Split('_')[0]).ToArray();
Console.WriteLine($"bins {counts.RowCount} samples {names.Length}");

// Where does each sample sit on the principal components?
// The counts on a scale where a bin's spread does not grow with its level, as DESeq2's vst() makes it.
var level = bl.Vst(counts, new JsonObject { ["nsub"] = 1000 });
var bins = bl.ToTable(level);
var values = bins.Rows.Select(r => r.Skip(1).Select(x => (double)x!).ToArray()).ToArray();
var rows = new JsonArray(names.Select((_, j) => (JsonNode)new JsonArray(values.Select(r => (JsonNode)r[j]).ToArray())).ToArray());
var p = bl.Pca(rows, 2);
var share = p["explained_variance_ratio"]!.AsArray().Select(x => (double)x!).ToArray();
Console.WriteLine($"PC1 {share[0] * 100:F1}% PC2 {share[1] * 100:F1}%");
var scores = p["scores"]!.AsArray().Select(r => r!.AsArray().Select(x => (double)x!).ToArray()).ToArray();
// The sign of a component means nothing: turn PC1 so that WT_3 is positive, and PC2 so that WT_1 is.
double[] turn = [scores[5][0] < 0 ? -1.0 : 1.0, scores[3][1] < 0 ? -1.0 : 1.0];
var places = new Table(["sample", "genotype", "PC1", "PC2"],
    names.Select((n, i) => new JsonNode?[] { n, genotype[i], scores[i][0] * turn[0], scores[i][1] * turn[1] }));
foreach (var s in places.Rows) Console.WriteLine($"{s[0]} {(double)s[2]!:F2} {(double)s[3]!:F2}");
bl.SaveSvg(bl.LayeredPlot(places, new JsonObject {
    ["x"] = "PC1", ["y"] = "PC2", ["color_by"] = "genotype", ["theme"] = "bw", ["width"] = 700, ["height"] = 500,
    ["xlabel"] = $"PC1 ({Math.Round(share[0] * 100)}% of variance)", ["ylabel"] = $"PC2 ({Math.Round(share[1] * 100)}% of variance)",
    ["x_expand"] = new JsonArray(0.3, 0.3), ["axis_size"] = 22.9, ["tick_size"] = 19.1,
    ["layers"] = new JsonArray(new JsonObject { ["geom"] = "point" },
        new JsonObject { ["geom"] = "text", ["label"] = "sample", ["repel"] = true }),
}), "pca.svg");

// How alike is every pair of samples?
// The correlation of the transformed counts over all bins, clustered, with each genotype above its column.
var alike = bl.CorMatrix(level);
var pairs = bl.ToTable(alike);
var least = double.MaxValue;
for (var i = 0; i < names.Length; i++)
    for (var j = 0; j < names.Length; j++)
        if (i != j && genotype[i] == genotype[j]) least = Math.Min(least, (double)pairs.Rows[i][j + 1]!);
Console.WriteLine($"least alike in a group: {least:F4}");
bl.SaveSvg(bl.ClusteredHeatmap(alike, new JsonObject {
    ["order"] = "hierarchical", ["title"] = "", ["theme"] = "ggplot",
    ["colors"] = Strings(["#FFFFB2", "#FED976", "#FEB24C", "#FD8D3C", "#F03B20", "#BD0026"]), ["border"] = "#999999",
    ["column_annotations"] = new JsonObject { ["genotype"] = Strings(genotype) }, ["palette"] = "ggplot", ["legend_title"] = "",
    ["annotation_colors"] = new JsonObject { ["genotype"] = new JsonObject { ["cKO"] = "#00DAE0", ["WT"] = "#FF9289" } },
    ["row_labels_side"] = "right", ["column_label_angle"] = 90, ["width"] = 700, ["height"] = 600,
}), "heatmap.svg");

// How strong are each sample's peaks?
// Each sample's peaks, strongest first: the signal column of the narrowPeak file against its rank.
var samples = new[] { "cKO", "WT" }.SelectMany(g => new[] { 1, 2, 3 }.Select(r => $"{g}_H3K27ac_ChIPseq_REP{r}")).ToArray();
var enrichments = samples.Select(s =>
    bl.ReadTsv($"data/{s}_peaks.narrowPeak.gz", new JsonObject { ["header"] = false }).Column<double>("col7").ToArray()).ToArray();
var every = samples.SelectMany((s, i) => RanksDown(enrichments[i]).Select((rank, k) => (reps: s, e: enrichments[i][k], rank))).ToArray();
JsonNode? RankPlot(string prefix, string title) => bl.LayeredPlot(
    new Table(["reps", "peak_enrichment", "peak_rank"],
        every.Where(r => r.reps.StartsWith(prefix)).Select(r => new JsonNode?[] { r.reps, r.e, r.rank })),
    new JsonObject {
        ["x"] = "peak_rank", ["y"] = "peak_enrichment", ["color_by"] = "reps", ["theme"] = "bw", ["width"] = 700, ["height"] = 500,
        ["title"] = title, ["title_align"] = "center", ["xlabel"] = "Peak rank", ["ylabel"] = "Peak enrichment", ["legend_title"] = "",
        ["vertical_grid"] = false, ["horizontal_grid"] = false,
        ["layers"] = new JsonArray(new JsonObject { ["geom"] = "line" },
            new JsonObject { ["geom"] = "hline", ["yintercept"] = 4, ["linetype"] = "dashed", ["color"] = "red" }),
    });
bl.SaveSvg(RankPlot("WT", "WT samples"), "wt_rank.svg");
bl.SaveSvg(RankPlot("cKO", "cKO samples"), "cko_rank.svg");
var strength = new Table(["sample", "genotype", "peaks", "median_enrichment", "above_4"],
    samples.Select((s, i) => new JsonNode?[] {
        s, s.Split('_')[0], enrichments[i].Length, Median(enrichments[i]), enrichments[i].Count(x => x >= 4) }));
foreach (var s in strength.Rows) Console.WriteLine($"{s[0]} peaks {s[2]} median {(double)s[3]!:F2} at least 4: {s[4]}");

// How are the enrichments spread in each genotype?
// The course's dashed black line is the median of the last file it read, WT replicate 3.
var middle = Median(enrichments[5]);
Console.WriteLine($"median line at {middle:F4}");
var both = new Table(["reps", "peak_enrichment", "peak_rank", "genotype"],
    every.Select(r => new JsonNode?[] { r.reps, r.e, r.rank, r.reps.Split('_')[0] }));
bl.SaveSvg(bl.LayeredPlot(both, new JsonObject {
    ["x"] = "peak_enrichment", ["fill_by"] = "genotype", ["theme"] = "bw", ["width"] = 700, ["height"] = 500,
    ["title"] = "Histogram of peak enrichment values", ["title_align"] = "center", ["xlabel"] = "Peak enrichment",
    ["legend_title"] = "", ["vertical_grid"] = false, ["horizontal_grid"] = false,
    ["layers"] = new JsonArray(new JsonObject { ["geom"] = "histogram" },
        new JsonObject { ["geom"] = "vline", ["xintercept"] = middle, ["linetype"] = "dashed" },
        new JsonObject { ["geom"] = "vline", ["xintercept"] = 4, ["linetype"] = "dashed", ["color"] = "red" }),
}), "histogram.svg");

// Save the results.
bl.WriteCsv(places, "pca.csv");
bl.WriteCsv(bl.Rename(pairs, "name", "sample"), "correlation.csv");
bl.WriteCsv(strength, "enrichment.csv");
bl.WriteCsv(bl.Rename(bins, "name", "bin"), "vst.csv");
Console.WriteLine("saved pca.csv correlation.csv enrichment.csv vst.csv pca.svg heatmap.svg wt_rank.svg cko_rank.svg histogram.svg");
