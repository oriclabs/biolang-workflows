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

// medianOf is the middle value, or the mean of the two middle ones.
func medianOf(values []float64) float64 {
	sorted := append([]float64(nil), values...)
	sort.Float64s(sorted)
	m := len(sorted) / 2
	if len(sorted)%2 == 0 {
		return (sorted[m-1] + sorted[m]) / 2
	}
	return sorted[m]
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

	// Look at how the counts are spread.
	// Most genes have few reads and a few very many. Between samples of one group,
	// a count would vary as much as its mean if it were Poisson: the red line.
	column := func(name string) int {
		for i, c := range counts.Columns {
			if c == name {
				return i
			}
		}
		log.Fatalf("no column %s", name)
		return -1
	}
	oe1 := []float64{}
	for _, r := range counts.Rows {
		oe1 = append(oe1, number(r[column("OE.1")]))
	}
	must(bl.SaveSvg(must(bl.Histogram(oe1, map[string]any{
		"bins": 200, "theme": "ggplot", "title": "", "xlabel": "Raw expression counts",
		"ylabel": "Number of genes", "width": 600, "height": 400,
	})), "counts.svg"))
	controls := []int{column("IR.1"), column("IR.2"), column("IR.3")}
	spread := biolang.Table{Columns: []string{"gene", "mean_counts", "variance_counts"}}
	ratios := []float64{}
	for _, r := range counts.Rows {
		mean, variance := 0.0, 0.0
		for _, c := range controls {
			mean += number(r[c])
		}
		mean /= float64(len(controls))
		for _, c := range controls {
			variance += (number(r[c]) - mean) * (number(r[c]) - mean)
		}
		variance /= float64(len(controls) - 1)
		spread.Rows = append(spread.Rows, []any{r[0], mean, variance})
		if mean > 0 {
			ratios = append(ratios, variance/mean)
		}
	}
	fmt.Printf("variance over mean, median of %d genes: %.2f\n", len(ratios), medianOf(ratios))
	must(bl.SavePng(must(bl.LayeredPlot(spread, map[string]any{
		"x": "mean_counts", "y": "variance_counts", "x_scale": "log10", "y_scale": "log10",
		"x_limits": []float64{1, 1e9}, "y_limits": []float64{1, 1e9}, "expand": 0.05,
		"x_breaks": []float64{100, 100000, 100000000}, "y_breaks": []float64{100, 100000, 100000000},
		"theme": "grey", "width": 600, "height": 400, "names": false,
		"layers": []any{
			map[string]any{"geom": "point"},
			map[string]any{"geom": "abline", "intercept": 0, "slope": 1, "color": "red", "linewidth": 1.5},
		},
	})), "mean_variance.png"))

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
	fmt.Printf("typical dispersion: %.4f\n", medianOf(dispersions))

	// Plot the dispersions.
	// As DESeq2's plotDispEsts draws them: each gene's own estimate in black, the
	// curve in red, the final values in blue, those that kept their own circled.
	must(bl.SavePng(must(bl.DispersionPlot(fit)), "dispersions.png"))

	// Save the results.
	must(bl.WriteCsv(spread, "spread.csv"))
	must(bl.WriteCsv(normalized, "normalized.csv"))
	must(bl.WriteCsv(must(bl.Select(genes, []string{"gene", "base_mean", "gene_dispersion", "trend_dispersion", "dispersion"})), "dispersions.csv"))
	fmt.Println("saved spread.csv normalized.csv dispersions.csv and the plots")
}
