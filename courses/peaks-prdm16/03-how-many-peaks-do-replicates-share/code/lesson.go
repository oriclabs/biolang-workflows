// How many peaks do the replicates share? Peaks found in every replicate are the
// ones to trust; the others may be noise of one sample.
// ChIP-seq of H3K27ac in mouse cortex: the three normal (WT) replicates.
package main

import (
	"fmt"
	"log"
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

func main() {
	// The BioLang C library: see Setup.
	library := must(biolang.Open(os.Getenv("BIOLANG_LIBRARY")))
	bl := must(library.Session())
	defer bl.Close()

	// Read the peaks of each replicate.
	// Only where each peak is matters here: chromosome, start and end.
	reps := []string{"WT_H3K27ac_ChIPseq_REP1", "WT_H3K27ac_ChIPseq_REP2", "WT_H3K27ac_ChIPseq_REP3"}
	wt := map[string]any{}
	for _, r := range reps {
		t := must(bl.ReadTsv("data/"+r+"_peaks.narrowPeak.gz", map[string]any{"header": false}))
		for _, names := range [][2]string{{"col1", "chrom"}, {"col2", "start"}, {"col3", "end"}} {
			t = must(bl.Rename(t, names[0], names[1]))
		}
		t = must(bl.Select(t, []string{"chrom", "start", "end"}))
		wt[r] = t
		fmt.Printf("%s %d peaks\n", r, len(t.Rows))
	}

	// Merge the peaks into regions and see which replicates have each.
	// Peaks that overlap by a base or more join into one region, as ChIPpeakAnno's findOverlapsOfPeaks merges them.
	m := must(bl.IntervalMembership(wt))
	fmt.Printf("regions %d\n", len(m.Rows))
	at := make([]int, len(reps))
	for k, r := range reps {
		at[k] = slices.Index(m.Columns, r)
	}
	chrom, start, end, sets := slices.Index(m.Columns, "chrom"), slices.Index(m.Columns, "start"),
		slices.Index(m.Columns, "end"), slices.Index(m.Columns, "n_sets")
	tally := map[string]int{}
	var seen []string
	for _, row := range m.Rows {
		var inside []string
		for k, r := range reps {
			if row[at[k]] == true {
				inside = append(inside, strings.TrimPrefix(r, "WT_H3K27ac_ChIPseq_"))
			}
		}
		group := strings.Join(inside, "&")
		if _, ok := tally[group]; !ok {
			seen = append(seen, group)
		}
		tally[group]++
	}
	sort.SliceStable(seen, func(a, b int) bool { return tally[seen[a]] > tally[seen[b]] })
	for _, g := range seen {
		fmt.Printf("%s %d\n", g, tally[g])
	}
	everywhere := 0
	for _, row := range m.Rows {
		if row[sets].(int64) == 3 {
			everywhere++
		}
	}
	fmt.Printf("in all three: %d of %d regions\n", everywhere, len(m.Rows))

	// Draw the overlaps as a Venn diagram.
	// In the colours of the course, one circle for each replicate; the circles are not drawn to scale.
	must(bl.SaveSvg(must(bl.Venn(m, map[string]any{
		"sets": reps, "title": "", "width": 700, "height": 700,
		"fill": []string{"#CC79A7", "#56B4E9", "#F0E442"}, "border": []string{"#D55E00", "#0072B2", "#E69F00"},
		"name_colors": []string{"#D55E00", "#0072B2", "#E69F00"}, "opacity": 0.5, "line_width": 1.5,
		"name_size": 18, "count_size": 16,
	})), "venn.svg"))

	// Draw them as an UpSet plot.
	// One column for each combination of replicates, the largest first, as UpSetR orders them by frequency.
	must(bl.SaveSvg(must(bl.UpsetPlot(m, map[string]any{
		"sets": reps, "order_by": "freq", "text_scale": 1.5, "width": 700, "height": 500,
	})), "upset.svg"))

	// Save the results.
	// The regions with a peak in at least two replicates are the course's merged peaks.
	shared := biolang.Table{Columns: []string{"region", "chrom", "start", "end", "replicates"}}
	for _, r := range m.Rows {
		if r[sets].(int64) > 1 {
			shared.Rows = append(shared.Rows, []any{fmt.Sprintf("%v:%v-%v", r[chrom], r[start], r[end]), r[chrom], r[start], r[end], r[sets]})
		}
	}
	counts := biolang.Table{Columns: []string{"group", "count"}}
	for _, g := range seen {
		counts.Rows = append(counts.Rows, []any{g, tally[g]})
	}
	must(bl.WriteCsv(counts, "counts.csv"))
	must(bl.WriteCsv(shared, "shared.csv"))
	fmt.Printf("saved counts.csv shared.csv (%d regions) venn.svg upset.svg\n", len(shared.Rows))
}
