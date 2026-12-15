// Which genes change when cells make more, or less, of the protein MOV10?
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

	// Compare every group with the control.
	design := must(bl.ModelMatrix(samples, "~ group",
		map[string]any{"rows": "sample", "reference": map[string]any{"group": "control"}}))
	fit := must(bl.NbFit(counts, design))
	fmt.Print("size factors")
	for _, f := range fit["size_factors"].([]any) {
		fmt.Printf(" %.4f", f)
	}
	fmt.Println()

	// How many genes change in each group?
	tables := map[string]biolang.Table{}
	results := map[string][]map[string]any{}
	for _, group := range []string{"overexpression", "knockdown"} {
		test := must(bl.NbTest(fit, "group"+group, map[string]any{"alpha": 0.05}))
		found, up := 0, 0
		tables[group] = test["results"].(biolang.Table)
		for _, g := range tables[group].Records() {
			padj, tested := g["padj"].(float64)
			if !tested {
				continue
			}
			results[group] = append(results[group], g)
			if padj < 0.05 {
				found++
				if g["log2fc"].(float64) > 0 {
					up++
				}
			}
		}
		fmt.Printf("%s: %d genes change, %d up and %d down\n", group, found, up, found-up)
	}

	// Genes that differ between any of the three groups.
	same := must(bl.ModelMatrix(samples, "~ 1", map[string]any{"rows": "sample"}))
	anyGroup := must(bl.NbTest(fit, map[string]any{"reduced": same}, map[string]any{"alpha": 0.05}))
	fmt.Printf("any difference: %v genes\n", anyGroup["summary"].(map[string]any)["significant"])

	// The surest changes of the overexpression.
	fmt.Println("gene log2fc stat")
	surest := results["overexpression"]
	size := func(i int) float64 { return math.Abs(surest[i]["stat"].(float64)) }
	sort.Slice(surest, func(i, j int) bool { return size(i) > size(j) })
	for _, g := range surest[:5] {
		fmt.Printf("%s %.3f %.1f\n", g["gene"], g["log2fc"], g["stat"])
	}

	// Save every gene.
	tables["any"] = anyGroup["results"].(biolang.Table)
	for name, table := range tables {
		must(bl.WriteCsv(table, name+".csv"))
	}
	fmt.Println("saved overexpression.csv knockdown.csv any.csv")
}
