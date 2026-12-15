// Are the samples alike? Read counts of mouse cerebellum, before and 4 and 8
// days after influenza infection, looked at before any test.
// Study GSE96870: 22 samples, female and male mice at day 0, 4 and 8.
package main

import (
	"fmt"
	"log"
	"math"
	"os"
	"slices"
	"sort"
	"strings"

	biolang "github.com/oriclabs/biolang/sdk/go"
)

// must gives the value, or stops the program on an error.
func must[T any](value T, err error) T {
	if err != nil {
		log.Fatal(err)
	}
	return value
}

// num is a whole number or a fraction, as a float64.
func num(value any) float64 {
	if whole, ok := value.(int64); ok {
		return float64(whole)
	}
	return value.(float64)
}

func mean(xs []float64) float64 {
	s := 0.0
	for _, x := range xs {
		s += x
	}
	return s / float64(len(xs))
}

func variance(xs []float64) float64 {
	m, s := mean(xs), 0.0
	for _, x := range xs {
		s += (x - m) * (x - m)
	}
	return s / float64(len(xs)-1)
}

func median(xs []float64) float64 {
	s := slices.Clone(xs)
	slices.Sort(s)
	h := len(s) / 2
	if len(s)%2 == 1 {
		return s[h]
	}
	return (s[h-1] + s[h]) / 2
}

// quantile is R's quantile, type 7.
func quantile(xs []float64, p float64) float64 {
	s := slices.Clone(xs)
	slices.Sort(s)
	h := float64(len(s)-1) * p
	lo := int(math.Floor(h))
	return s[lo] + (h-float64(lo))*(s[min(lo+1, len(s)-1)]-s[lo])
}

// columns turns rows of genes into rows of samples.
func columns(rows [][]float64, n int) [][]float64 {
	out := make([][]float64, n)
	for _, r := range rows {
		for j := 0; j < n; j++ {
			out[j] = append(out[j], r[j])
		}
	}
	return out
}

func strs(xs []string) []any {
	out := make([]any, len(xs))
	for i, x := range xs {
		out[i] = x
	}
	return out
}

func main() {
	// The BioLang C library: see Setup.
	library := must(biolang.Open(os.Getenv("BIOLANG_LIBRARY")))
	bl := must(library.Session())
	defer bl.Close()

	countsAll := must(bl.ReadCsv("data/GSE96870_counts_cerebellum.csv.gz"))
	sampleTable := must(bl.ReadCsv("data/GSE96870_coldata_cerebellum.csv"))
	genesInfo := must(bl.ReadTsv("data/GSE96870_rowranges.tsv.gz"))
	fmt.Printf("genes %d samples %d\n", len(countsAll.Rows), len(sampleTable.Rows))

	// Put the samples in order and name them.
	// The course orders them by group, female before male, day 0 to day 8, and
	// names each by sex, day and mouse.
	groups := []string{"Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8"}
	cell := func(row []any, name string) string { return fmt.Sprint(row[slices.Index(sampleTable.Columns, name)]) }
	info := slices.Clone(sampleTable.Rows)
	rank := func(r []any) int { return slices.Index(groups, cell(r, "sex")+"_"+cell(r, "time")) }
	sort.SliceStable(info, func(a, b int) bool { return rank(info[a]) < rank(info[b]) })
	n := len(info)
	names, sex, time, group, labels := make([]string, n), make([]string, n), make([]string, n), make([]string, n), make([]string, n)
	for i, r := range info {
		names[i], sex[i], time[i] = cell(r, "sample"), cell(r, "sex"), cell(r, "time")
		group[i] = sex[i] + "_" + time[i]
		labels[i] = group[i] + "_" + cell(r, "mouse")
	}
	every := true
	for _, s := range names {
		every = every && slices.Contains(countsAll.Columns, s)
	}
	fmt.Printf("every sample has counts: %v\n", every)

	// Leave out genes with too few reads.
	// A gene needs more than 5 reads over all 22 samples.
	at := make([]int, n)
	for k, s := range names {
		at[k] = slices.Index(countsAll.Columns, s)
	}
	geneAt := slices.Index(countsAll.Columns, "gene")
	counts := biolang.Table{Columns: append([]string{"gene"}, names...)}
	var reads [][]float64
	var geneNames []string
	over10, over20 := 0, 0
	for _, r := range countsAll.Rows {
		row, total := make([]float64, n), 0.0
		for k, j := range at {
			row[k] = num(r[j])
			total += row[k]
		}
		if total > 10 {
			over10++
		}
		if total > 20 {
			over20++
		}
		if total > 5 {
			reads = append(reads, row)
			geneNames = append(geneNames, fmt.Sprint(r[geneAt]))
			counts.Rows = append(counts.Rows, append([]any{r[geneAt]}, func() []any {
				out := make([]any, n)
				for k, x := range row {
					out[k] = x
				}
				return out
			}()...))
		}
	}
	fmt.Printf("genes with more than 5 reads: %d\n", len(reads))
	fmt.Printf("more than 10: %d, more than 20: %d\n", over10, over20)
	kindOf := map[string]string{}
	gAt, kAt := slices.Index(genesInfo.Columns, "gene"), slices.Index(genesInfo.Columns, "gbkey")
	for _, g := range genesInfo.Rows {
		if _, seen := kindOf[fmt.Sprint(g[gAt])]; !seen {
			kindOf[fmt.Sprint(g[gAt])] = fmt.Sprint(g[kAt])
		}
	}
	tally := map[string]int{}
	for _, g := range geneNames {
		if k, ok := kindOf[g]; ok {
			tally[k]++
		}
	}
	var kinds []string
	for k := range tally {
		kinds = append(kinds, k)
	}
	slices.Sort(kinds)
	for _, k := range kinds {
		fmt.Printf("  %s: %d\n", k, tally[k])
	}

	// Compare the library sizes.
	// The reads counted in each sample, in millions, coloured by group.
	lib := make([]float64, n)
	for _, r := range reads {
		for j := range r {
			lib[j] += r[j]
		}
	}
	bars := biolang.Table{Columns: []string{"Label", "Group", "libSize"}}
	for i := range names {
		bars.Rows = append(bars.Rows, []any{labels[i], group[i], lib[i] / 1000000})
	}
	must(bl.SaveSvg(must(bl.LayeredPlot(bars, map[string]any{
		"x": "Label", "y": "libSize", "fill_by": "Group", "x_levels": strs(labels), "color_levels": strs(groups),
		"legend_title": "Group", "layers": []any{map[string]any{"geom": "col"}}, "theme": "bw", "xlabel": "Sample",
		"ylabel": "Total count in millions", "x_tick_angle": 45, "x_tick_hjust": 1, "x_tick_vjust": 1,
		"width": 700, "height": 700,
	})), "lib_size.svg"))
	fmt.Printf("library sizes from %.1f to %.1f million\n", slices.Min(lib)/1000000, slices.Max(lib)/1000000)

	// Work out the size factors.
	// DESeq2's median of ratios: each sample against the geometric mean of every gene.
	sized := must(bl.SizeFactors(counts))
	factors := make([]float64, n)
	text := make([]string, n)
	for i, f := range sized {
		factors[i] = num(f)
		text[i] = fmt.Sprintf("%.4f", factors[i])
	}
	fmt.Println("size factors " + strings.Join(text, " "))
	points := biolang.Table{Columns: []string{"Group", "libSize", "sizeFactor"}}
	for i := range names {
		points.Rows = append(points.Rows, []any{group[i], lib[i], factors[i]})
	}
	must(bl.SaveSvg(must(bl.LayeredPlot(points, map[string]any{
		"x": "libSize", "y": "sizeFactor", "color_by": "Group", "color_levels": strs(groups),
		"layers": []any{map[string]any{"geom": "point", "size": 5}}, "theme": "bw", "minor_grid": true,
		"xlabel": "Library size", "ylabel": "Size factor", "width": 700, "height": 700,
	})), "size_factors.svg"))

	// See how the spread grows with the mean.
	// meanSdPlot of vsn: each gene's standard deviation over the samples against
	// its mean, counted in hexagons, with the running median in red.
	meanSd := func(rows [][]float64, file string) {
		genes := biolang.Table{Columns: []string{"mean", "sd"}}
		means, sds := make([]float64, len(rows)), make([]float64, len(rows))
		for i, r := range rows {
			means[i], sds[i] = mean(r), math.Sqrt(variance(r))
			genes.Rows = append(genes.Rows, []any{means[i], sds[i]})
		}
		// The running median: genes ranked by mean, the median sd in windows of
		// a tenth of them, every fortieth.
		order := make([]int, len(rows))
		for i := range order {
			order[i] = i
		}
		sort.SliceStable(order, func(a, b int) bool { return means[order[a]] < means[order[b]] })
		total := float64(len(rows))
		var lineMean, lineSd []any
		for i := 1; i < 40; i++ {
			mid := float64(i) * 0.025
			var window []float64
			for k, g := range order {
				if math.Abs(float64(k+1)/total-mid) <= 0.05 {
					window = append(window, sds[g])
				}
			}
			lineMean = append(lineMean, quantile(means, mid))
			lineSd = append(lineSd, median(window))
		}
		must(bl.SaveSvg(must(bl.LayeredPlot(genes, map[string]any{
			"x": "mean", "y": "sd", "fill_scale": "log", "width": 700, "height": 700,
			"layers": []any{map[string]any{"geom": "hex", "bins": 50},
				map[string]any{"geom": "line", "data": map[string]any{"mean": lineMean, "sd": lineSd}, "color": "red"}},
		})), file))
	}
	meanSd(reads, "mean_sd_raw.svg")
	// The variance stabilising transformation evens the spread out, as DESeq2's
	// vst() with its 1000 spread genes.
	levelTable := must(bl.ToTable(must(bl.Vst(counts, map[string]any{"nsub": 1000}))))
	level := make([][]float64, len(levelTable.Rows))
	for i, r := range levelTable.Rows {
		for _, v := range r[1:] {
			level[i] = append(level[i], num(v))
		}
	}
	meanSd(level, "mean_sd_vst.svg")

	// Measure how far apart the samples are.
	// Euclidean distances between the samples' transformed levels, clustered.
	apart := must(bl.DistMatrix(must(bl.Matrix(columns(level, n))), "euclidean"))
	must(bl.SaveSvg(must(bl.ClusteredHeatmap(apart, map[string]any{
		"order": "hierarchical", "distance": "given", "linkage": "complete", "style": "complexheatmap",
		"row_labels": strs(labels), "col_labels": strs(labels),
		"colors":             []any{"#F7FBFF", "#DEEBF7", "#C6DBEF", "#9ECAE1", "#6BAED6", "#4292C6", "#2171B5", "#08519C", "#08306B"},
		"legend_title":       "Euclidean\ndistance",
		"column_annotations": map[string]any{"sex": strs(sex), "time": strs(time)},
		"annotation_order":   []any{"sex", "time"}, "annotation_side": "bottom",
		"annotation_colors": map[string]any{
			"sex":  map[string]any{"Female": "red", "Male": "blue"},
			"time": map[string]any{"Day0": "yellow", "Day4": "forestgreen", "Day8": "#A020F0"}},
		"width": 700, "height": 700,
	})), "distances.svg"))
	d := must(bl.ToTable(apart))
	sameGroup := 0
	for i := 0; i < n; i++ {
		nearest := -1
		for j := 0; j < n; j++ {
			if j != i && (nearest < 0 || num(d.Rows[i][j]) < num(d.Rows[i][nearest])) {
				nearest = j
			}
		}
		if group[i] == group[nearest] {
			sameGroup++
		}
	}
	fmt.Printf("samples whose nearest is of their own group: %d of %d\n", sameGroup, n)

	// Find the main directions of variation.
	// PCA of the 500 genes whose levels vary most, centred, as DESeq2's plotPCA.
	topPca := func(rows [][]float64) map[string]any {
		spread := make([]float64, len(rows))
		order := make([]int, len(rows))
		for i, r := range rows {
			spread[i], order[i] = variance(r), i
		}
		sort.SliceStable(order, func(a, b int) bool { return spread[order[a]] > spread[order[b]] })
		top := make([][]float64, 500)
		for k := range top {
			top[k] = rows[order[k]]
		}
		return must(bl.Pca(columns(top, n), 2))
	}
	// A component's sign means nothing: turn each so Female_Day0_9 lies below
	// and left, as in the course.
	first := slices.Index(labels, "Female_Day0_9")
	placesOf := func(p map[string]any) [][]float64 {
		scores := p["scores"].([]any)
		score := func(i, c int) float64 { return num(scores[i].([]any)[c]) }
		turn := []float64{1, 1}
		for c := range turn {
			if score(first, c) > 0 {
				turn[c] = -1
			}
		}
		out := make([][]float64, n)
		for i := range out {
			out[i] = []float64{score(i, 0) * turn[0], score(i, 1) * turn[1]}
		}
		return out
	}
	shareOf := func(p map[string]any) []float64 {
		s := p["explained_variance_ratio"].([]any)
		return []float64{num(s[0]), num(s[1])}
	}
	placed := func(at [][]float64, days, who []string) biolang.Table {
		t := biolang.Table{Columns: []string{"sample", "sex", "time", "libSize", "PC1", "PC2"}}
		for i := range names {
			t.Rows = append(t.Rows, []any{who[i], sex[i], days[i], lib[i] / 1000000, at[i][0], at[i][1]})
		}
		return t
	}
	plot := func(share []float64, extra map[string]any) map[string]any {
		o := map[string]any{
			"x": "PC1", "y": "PC2",
			"xlabel": fmt.Sprintf("PC1: %d%% variance", int(math.Round(share[0]*100))),
			"ylabel": fmt.Sprintf("PC2: %d%% variance", int(math.Round(share[1]*100))),
			"theme":  "minimal", "minor_grid": true, "coord_fixed": true,
			"layers": []any{map[string]any{"geom": "point", "size": 5}}, "width": 700, "height": 700,
		}
		for k, v := range extra {
			o[k] = v
		}
		return o
	}
	p := topPca(level)
	share := shareOf(p)
	fmt.Printf("PC1 %.1f%% PC2 %.1f%% of the variance\n", share[0]*100, share[1]*100)
	places := placesOf(p)
	must(bl.SaveSvg(must(bl.LayeredPlot(placed(places, time, names), plot(share, map[string]any{
		"color_by": "sex", "shape_by": "time", "palette": map[string]any{"Male": "blue", "Female": "red"}}))), "pca.svg"))
	// The exercise: the groups renamed sampleA to sampleF and the days shuffled,
	// as if each "sample" were one donor measured at several times.
	shuffle := []int{9, 4, 7, 1, 2, 22, 12, 3, 18, 10, 6, 21, 17, 20, 19, 13, 14, 5, 11, 16, 8, 15}
	letters := []string{"sampleA", "sampleB", "sampleC", "sampleD", "sampleE", "sampleF"}
	donors, shuffled := make([]string, n), make([]string, n)
	for i := range names {
		donors[i] = letters[slices.Index(groups, group[i])]
		shuffled[i] = time[shuffle[i]-1]
	}
	must(bl.SaveSvg(must(bl.LayeredPlot(placed(places, shuffled, donors),
		plot(share, map[string]any{"color_by": "sample", "shape_by": "time"}))), "pca_exercise.svg"))

	// Colour the samples by library size.
	// On the transformed levels the library size does not line up with the
	// components; on the raw counts it is the first one.
	bySize := map[string]any{"color_by": "libSize", "palette": "viridis", "legend_title": "Total count in millions"}
	must(bl.SaveSvg(must(bl.LayeredPlot(placed(places, time, names), plot(share, bySize))), "pca_lib.svg"))
	raw := topPca(reads)
	rawShare := shareOf(raw)
	fmt.Printf("raw counts: PC1 %.1f%% PC2 %.1f%%\n", rawShare[0]*100, rawShare[1]*100)
	must(bl.SaveSvg(must(bl.LayeredPlot(placed(placesOf(raw), time, names), plot(rawShare, bySize))), "pca_lib_counts.svg"))

	// Save the results.
	out := biolang.Table{Columns: []string{"sample", "label", "group", "lib_size_millions", "size_factor", "PC1", "PC2"}}
	for i := range names {
		out.Rows = append(out.Rows, []any{names[i], labels[i], group[i], lib[i] / 1000000, factors[i], places[i][0], places[i][1]})
	}
	must(bl.WriteCsv(out, "samples.csv"))
	types := biolang.Table{Columns: []string{"gbkey", "genes"}}
	for _, k := range kinds {
		types.Rows = append(types.Rows, []any{k, tally[k]})
	}
	must(bl.WriteCsv(types, "gene_types.csv"))
	fmt.Println("saved samples.csv, gene_types.csv and the plots")
}
