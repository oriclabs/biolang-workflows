// Are the samples what they say they are? Samples of one group should be alike,
// and the groups should be the largest difference between them.
// Counts of study GSE50499: three control samples, two with MOV10 knocked down
// and three that make too much of it.
package main

import (
	"fmt"
	"log"
	"math"
	"os"
	"sort"

	biolang "github.com/oriclabs/biolang/sdk/go"
)

// must gives the value, or stops the program on an error.
func must[T any](value T, err error) T {
	if err != nil {
		log.Fatal(err)
	}
	return value
}

// variance is the sample variance of xs.
func variance(xs []float64) float64 {
	mean := 0.0
	for _, x := range xs {
		mean += x
	}
	mean /= float64(len(xs))
	sum := 0.0
	for _, x := range xs {
		sum += (x - mean) * (x - mean)
	}
	return sum / float64(len(xs)-1)
}

func main() {
	// The BioLang C library: see Setup.
	library := must(biolang.Open(os.Getenv("BIOLANG_LIBRARY")))
	bl := must(library.Session())
	defer bl.Close()

	counts := must(bl.ReadTsv("data/GSE50499_GEO_Ceman_counts.txt.gz"))
	samples := biolang.Table{Columns: []string{"sample", "group"}, Rows: [][]any{
		{"KD.2", "knockdown"}, {"KD.3", "knockdown"},
		{"OE.1", "overexpression"}, {"OE.2", "overexpression"}, {"OE.3", "overexpression"},
		{"IR.1", "control"}, {"IR.2", "control"}, {"IR.3", "control"},
	}}
	fmt.Printf("genes %d samples %d\n", len(counts.Rows), len(samples.Rows))

	// Put the counts on a scale where a gene's spread does not grow with its level.
	level := must(bl.Vst(counts))
	genes := must(bl.ToTable(level))
	values := make([][]float64, len(genes.Rows))
	for i, r := range genes.Rows {
		for _, x := range r[1:] {
			values[i] = append(values[i], x.(float64))
		}
	}

	// The principal components of the 500 genes that vary the most.
	order := make([]int, len(values))
	spread := make([]float64, len(values))
	for i := range values {
		order[i], spread[i] = i, variance(values[i])
	}
	sort.SliceStable(order, func(a, b int) bool { return spread[order[a]] > spread[order[b]] })
	rows := make([][]float64, len(samples.Rows))
	for j := range rows {
		for _, i := range order[:500] {
			rows[j] = append(rows[j], values[i][j])
		}
	}
	p := must(bl.Pca(rows, 2))
	share := p["explained_variance_ratio"].([]any)
	fmt.Printf("PC1 %.1f%% PC2 %.1f%%\n", share[0].(float64)*100, share[1].(float64)*100)
	scores := p["scores"].([]any)
	at := func(i, c int) float64 { return scores[i].([]any)[c].(float64) }
	// The sign of a component means nothing: turn each so that OE.1 is positive.
	turn := []float64{1, 1}
	for c := range turn {
		if at(2, c) < 0 {
			turn[c] = -1
		}
	}
	places := biolang.Table{Columns: []string{"sample", "group", "PC1", "PC2"}}
	for i, s := range samples.Rows {
		places.Rows = append(places.Rows, []any{s[0], s[1], at(i, 0) * turn[0], at(i, 1) * turn[1]})
		fmt.Printf("%s %s %.2f %.2f\n", s[0], s[1], at(i, 0)*turn[0], at(i, 1)*turn[1])
	}
	must(bl.SaveSvg(must(bl.PcaPlot(places, map[string]any{
		"precomputed": true, "color": "group", "title": "Samples", "theme": "ggplot", "palette": "ggplot",
		"pc1_variance_percent": share[0].(float64) * 100, "pc2_variance_percent": share[1].(float64) * 100,
	})), "pca.svg"))

	// The third and fourth components, over all genes.
	// A difference smaller than the groups can still show on later components.
	all := make([][]float64, len(samples.Rows))
	for j := range all {
		for _, r := range values {
			all[j] = append(all[j], r[j])
		}
	}
	q := must(bl.Pca(all, 4))
	more := q["explained_variance_ratio"].([]any)
	fmt.Printf("PC3 %.1f%% PC4 %.1f%%\n", more[2].(float64)*100, more[3].(float64)*100)
	later := q["scores"].([]any)
	at34 := func(i, c int) float64 { return later[i].([]any)[c].(float64) }
	turn34 := []float64{1, 1}
	for k, c := range []int{2, 3} {
		if at34(2, c) < 0 {
			turn34[k] = -1
		}
	}
	further := biolang.Table{Columns: []string{"sample", "group", "PC3", "PC4"}}
	for i, s := range samples.Rows {
		further.Rows = append(further.Rows, []any{s[0], s[1], at34(i, 2) * turn34[0], at34(i, 3) * turn34[1]})
	}
	must(bl.SaveSvg(must(bl.PcaPlot(further, map[string]any{
		"precomputed": true, "pc1_col": "PC3", "pc2_col": "PC4", "x_label": "PC3", "y_label": "PC4",
		"color": "group", "title": "", "theme": "ggplot", "palette": "ggplot",
	})), "pca34.svg"))

	// How alike is every pair of samples, over all genes?
	alike := must(bl.CorMatrix(level))
	pairs := must(bl.ToTable(alike))
	least := math.Inf(1)
	for i, a := range samples.Rows {
		for j, b := range samples.Rows {
			if i != j && a[1] == b[1] {
				least = math.Min(least, pairs.Rows[i][j+1].(float64))
			}
		}
	}
	fmt.Printf("least alike in a group: %.4f\n", least)
	// Each sample's group above its column, in pheatmap's colours and order.
	groups := []any{}
	for _, s := range samples.Rows {
		groups = append(groups, s[1])
	}
	look := func(colours, border any) map[string]any {
		return map[string]any{
			"order": "hierarchical", "title": "Correlation of the samples", "theme": "ggplot",
			"row_labels_side": "right", "column_label_angle": 90, "width": 600, "height": 600,
			"column_annotations": map[string]any{"group": groups}, "palette": "ggplot",
			"annotation_colors": map[string]any{"group": map[string]any{
				"control": "#00d65c", "knockdown": "#ff9289", "overexpression": "#82b7ff"}},
			"colors": colours, "border": border,
		}
	}
	must(bl.SaveSvg(must(bl.ClusteredHeatmap(alike, look("rdylbu", "#999999"))), "heatmap.svg"))
	// The same in six blues without borders: the colours change how alike the samples look.
	blues := []string{"#eff3ff", "#c6dbef", "#9ecae1", "#6baed6", "#3182bd", "#08519c"}
	must(bl.SaveSvg(must(bl.ClusteredHeatmap(alike, look(blues, false))), "heatmap_blues.svg"))

	// Save the results.
	must(bl.WriteCsv(places, "pca.csv"))
	must(bl.WriteCsv(further, "pca34.csv"))
	must(bl.WriteCsv(must(bl.Rename(pairs, "name", "sample")), "correlation.csv"))
	must(bl.WriteCsv(must(bl.Rename(genes, "name", "gene")), "vst.csv"))
	fmt.Println("saved pca.csv pca34.csv correlation.csv vst.csv pca.svg pca34.svg heatmap.svg heatmap_blues.svg")
}
