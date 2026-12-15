// How large is each change, and how sure is it? A gene with few reads can
// show a large change by chance; shrinking says how large it surely is.
// Counts of study GSE50499: three control samples, two with MOV10 knocked down
// and three that make too much of it.
package main

import (
	"fmt"
	"log"
	"math"
	"os"

	biolang "github.com/oriclabs/biolang/sdk/go"
)

// must gives the value, or stops the program on an error.
func must[T any](value T, err error) T {
	if err != nil {
		log.Fatal(err)
	}
	return value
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

	// Test the overexpression against the control.
	design := must(bl.ModelMatrix(samples, "~ group",
		map[string]any{"rows": "sample", "reference": map[string]any{"group": "control"}}))
	fit := must(bl.NbFit(counts, design))
	test := must(bl.NbTest(fit, "groupoverexpression", map[string]any{"alpha": 0.05}))
	s := test["summary"].(map[string]any)
	fmt.Printf("no reads: %v genes\n", s["no_counts"])
	fmt.Printf("an outlying count: %v genes\n", s["outliers"])
	fmt.Printf("too few reads to count: %v genes\n", s["low_mean"])
	fmt.Printf("change: %v genes, %v up and %v down\n", s["significant"], s["up"], s["down"])

	// Shrink the changes where the evidence is weak.
	shrunk := must(bl.NbShrink(fit, "groupoverexpression"))["results"].(biolang.Table).Records()
	// Both tables have a row for each gene, in the same order.
	results := test["results"].(biolang.Table)
	genes := results.Records()
	for i, g := range genes {
		g["shrunk"], g["shrunk_sd"] = shrunk[i]["log2fc"], shrunk[i]["posterior_sd"]
	}
	doubled := func(column string) int {
		n := 0
		for _, g := range genes {
			if g["padj"] != nil && math.Abs(g[column].(float64)) > 1 {
				n++
			}
		}
		return n
	}
	fmt.Printf("more than doubled or halved: %d genes, %d after shrinking\n", doubled("log2fc"), doubled("shrunk"))

	// Draw the changes against the mean level.
	// As DESeq2's plotMA draws them: genes with padj below 0.05 in blue,
	// and changes beyond 2 as triangles at the edge.
	columns := append(append([]string{}, results.Columns...), "shrunk", "shrunk_sd")
	table := biolang.Table{Columns: columns}
	for _, g := range genes {
		row := []any{}
		for _, c := range columns {
			row = append(row, g[c])
		}
		table.Rows = append(table.Rows, row)
	}
	ma := func(column, title string) any {
		return must(bl.MaPlot(table, map[string]any{
			"a": "base_mean", "m": column, "alpha": 0.05, "y_limits": []any{-2, 2}, "x_scale": "log10",
			"xlabel": "mean of normalized counts", "ylabel": "log2 fold change", "title": title,
		}))
	}
	must(bl.SavePng(ma("log2fc", "Overexpression against control"), "ma.png"))
	must(bl.SavePng(ma("shrunk", "The same changes, shrunk"), "ma_shrunk.png"))

	// Save the results.
	saved := []string{"gene", "base_mean", "log2fc", "se", "pvalue", "padj", "shrunk", "shrunk_sd"}
	chosen := biolang.Table{Columns: saved}
	for _, g := range genes {
		row := []any{}
		for _, c := range saved {
			row = append(row, g[c])
		}
		chosen.Rows = append(chosen.Rows, row)
	}
	must(bl.WriteCsv(chosen, "overexpression.csv"))
	fmt.Println("saved overexpression.csv and the plots")
}
