// How deeply was each sample sequenced, and how much does each gene vary
// between samples of one group? The model of the first lesson needs both.
// Counts of study GSE50499: three control samples, two with MOV10 knocked down
// and three that make too much of it.
package main

import (
	"fmt"
	"log"
	"os"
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

// number is a count or a measure as a float64, whether it came as a whole number or not.
func number(v any) float64 {
	switch x := v.(type) {
	case int64:
		return float64(x)
	case int:
		return float64(x)
	}
	return v.(float64)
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

	// Correct for how deeply each sample was sequenced.
	factors := must(bl.SizeFactors(counts))
	text := []string{}
	for _, f := range factors {
		text = append(text, fmt.Sprintf("%.4f", f))
	}
	fmt.Println("size factors " + strings.Join(text, " "))
	normalized := biolang.Table{Columns: append([]string{"gene"}, counts.Columns[1:]...)}
	reads, scaled := make([]float64, len(factors)), make([]float64, len(factors))
	for _, r := range counts.Rows {
		row := []any{r[0]}
		for i, f := range factors {
			x := number(r[i+1])
			reads[i] += x
			scaled[i] += x / f.(float64)
			row = append(row, x/f.(float64))
		}
		normalized.Rows = append(normalized.Rows, row)
	}
	millions := func(sums []float64) string {
		out := []string{}
		for _, s := range sums {
			out = append(out, fmt.Sprintf("%.2f", s/1000000))
		}
		return strings.Join(out, " ")
	}
	fmt.Println("reads in millions " + millions(reads))
	fmt.Println("normalized in millions " + millions(scaled))

	// Estimate how much each gene varies.
	design := must(bl.ModelMatrix(samples, "~ group",
		map[string]any{"rows": "sample", "reference": map[string]any{"group": "control"}}))
	fit := must(bl.NbFit(counts, design))
	genes := fit["genes"].(biolang.Table)
	tested := []map[string]any{}
	for _, g := range genes.Records() {
		if g["gene_dispersion"] != nil {
			tested = append(tested, g)
		}
	}
	fmt.Printf("genes with reads: %d\n", len(tested))
	kept, dispersions := 0, []float64{}
	for _, g := range tested {
		if g["dispersion_outlier"].(bool) {
			kept++
		}
		dispersions = append(dispersions, g["dispersion"].(float64))
	}
	fmt.Printf("kept their own value: %d genes\n", kept)
	sort.Float64s(dispersions)
	m := len(dispersions) / 2
	median := dispersions[m]
	if len(dispersions)%2 == 0 {
		median = (dispersions[m-1] + dispersions[m]) / 2
	}
	fmt.Printf("typical dispersion: %.4f\n", median)

	// Plot the dispersions.
	points := biolang.Table{Columns: []string{"gene", "mean", "dispersion", "estimate"}}
	for _, g := range tested {
		points.Rows = append(points.Rows,
			[]any{g["gene"], g["base_mean"], g["gene_dispersion"], "gene's own"},
			[]any{g["gene"], g["base_mean"], g["trend_dispersion"], "curve"},
			[]any{g["gene"], g["base_mean"], g["dispersion"], "final"})
	}
	plot := must(bl.LayeredPlot(points, map[string]any{
		"x": "mean", "y": "dispersion", "color_by": "estimate", "x_scale": "log10", "y_scale": "log10",
		"layers": []any{map[string]any{"geom": "point", "alpha": 0.3}}, "title": "Dispersion of each gene",
	}))
	must(bl.SavePng(plot, "dispersions.png"))

	// Save the results.
	must(bl.WriteCsv(normalized, "normalized.csv"))
	must(bl.WriteCsv(must(bl.Select(genes, []string{"gene", "base_mean", "gene_dispersion", "trend_dispersion", "dispersion"})), "dispersions.csv"))
	fmt.Println("saved normalized.csv dispersions.csv and the plot")
}
