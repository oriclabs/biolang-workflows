// How alike are the samples? Reads across the whole genome first, then the
// strength of each sample's peaks.
// ChIP-seq of H3K27ac in mouse cortex: three normal (WT) samples and three without PRDM16 (cKO).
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

func median(xs []float64) float64 {
	s := slices.Clone(xs)
	slices.Sort(s)
	h := len(s) / 2
	if len(s)%2 == 1 {
		return s[h]
	}
	return (s[h-1] + s[h]) / 2
}

// ranksDown ranks the values, largest first; values that tie share the mean of their ranks, as R's rank() gives them.
func ranksDown(xs []float64) []float64 {
	order := make([]int, len(xs))
	for i := range order {
		order[i] = i
	}
	sort.SliceStable(order, func(a, b int) bool { return xs[order[a]] > xs[order[b]] })
	ranks := make([]float64, len(xs))
	for i := 0; i < len(order); {
		j := i
		for j+1 < len(order) && xs[order[j+1]] == xs[order[i]] {
			j++
		}
		for k := i; k <= j; k++ {
			ranks[order[k]] = float64(i+j)/2 + 1
		}
		i = j + 1
	}
	return ranks
}

func main() {
	// The BioLang C library: see Setup.
	library := must(biolang.Open(os.Getenv("BIOLANG_LIBRARY")))
	bl := must(library.Session())
	defer bl.Close()

	// Read the reads in bins of the genome.
	// deepTools multiBamSummary counted each sample's reads in 10 kb bins; its names keep their quotes.
	raw := must(bl.ReadTsv("data/multiBAMsummary_noinput.tab.gz"))
	names := []string{"cKO_1", "cKO_2", "cKO_3", "WT_1", "WT_2", "WT_3"}
	at := make([]int, len(names))
	for k, n := range names {
		at[k] = slices.Index(raw.Columns, "'"+n+"'")
	}
	start := slices.Index(raw.Columns, "'start'")
	counts := biolang.Table{Columns: append([]string{"bin"}, names...)}
	for _, r := range raw.Rows {
		row := []any{fmt.Sprintf("%v:%v", r[0], r[start])}
		for _, j := range at {
			row = append(row, r[j])
		}
		counts.Rows = append(counts.Rows, row)
	}
	genotype := make([]any, len(names))
	for i, n := range names {
		genotype[i] = strings.Split(n, "_")[0]
	}
	fmt.Printf("bins %d samples %d\n", len(counts.Rows), len(names))

	// Where does each sample sit on the principal components?
	// The counts on a scale where a bin's spread does not grow with its level, as DESeq2's vst() makes it.
	level := must(bl.Vst(counts, map[string]any{"nsub": 1000}))
	bins := must(bl.ToTable(level))
	rows := make([][]float64, len(names))
	for _, r := range bins.Rows {
		for j := range names {
			rows[j] = append(rows[j], num(r[j+1]))
		}
	}
	p := must(bl.Pca(rows, 2))
	share := p["explained_variance_ratio"].([]any)
	fmt.Printf("PC1 %.1f%% PC2 %.1f%%\n", share[0].(float64)*100, share[1].(float64)*100)
	scores := p["scores"].([]any)
	score := func(i, c int) float64 { return scores[i].([]any)[c].(float64) }
	// The sign of a component means nothing: turn PC1 so that WT_3 is positive, and PC2 so that WT_1 is.
	turn := []float64{1, 1}
	if score(5, 0) < 0 {
		turn[0] = -1
	}
	if score(3, 1) < 0 {
		turn[1] = -1
	}
	places := biolang.Table{Columns: []string{"sample", "genotype", "PC1", "PC2"}}
	for i, n := range names {
		places.Rows = append(places.Rows, []any{n, genotype[i], score(i, 0) * turn[0], score(i, 1) * turn[1]})
		fmt.Printf("%s %.2f %.2f\n", n, score(i, 0)*turn[0], score(i, 1)*turn[1])
	}
	must(bl.SaveSvg(must(bl.LayeredPlot(places, map[string]any{
		"x": "PC1", "y": "PC2", "color_by": "genotype", "theme": "bw", "width": 700, "height": 500,
		"xlabel":   fmt.Sprintf("PC1 (%d%% of variance)", int(math.Round(share[0].(float64)*100))),
		"ylabel":   fmt.Sprintf("PC2 (%d%% of variance)", int(math.Round(share[1].(float64)*100))),
		"x_expand": []float64{0.3, 0.3}, "axis_size": 22.9, "tick_size": 19.1,
		"layers": []any{map[string]any{"geom": "point"}, map[string]any{"geom": "text", "label": "sample", "repel": true}},
	})), "pca.svg"))

	// How alike is every pair of samples?
	// The correlation of the transformed counts over all bins, clustered, with each genotype above its column.
	alike := must(bl.CorMatrix(level))
	pairs := must(bl.ToTable(alike))
	least := math.Inf(1)
	for i := range names {
		for j := range names {
			if i != j && genotype[i] == genotype[j] {
				least = math.Min(least, num(pairs.Rows[i][j+1]))
			}
		}
	}
	fmt.Printf("least alike in a group: %.4f\n", least)
	must(bl.SaveSvg(must(bl.ClusteredHeatmap(alike, map[string]any{
		"order": "hierarchical", "title": "", "theme": "ggplot",
		"colors": []string{"#FFFFB2", "#FED976", "#FEB24C", "#FD8D3C", "#F03B20", "#BD0026"}, "border": "#999999",
		"column_annotations": map[string]any{"genotype": genotype}, "palette": "ggplot", "legend_title": "",
		"annotation_colors": map[string]any{"genotype": map[string]any{"cKO": "#00DAE0", "WT": "#FF9289"}},
		"row_labels_side":   "right", "column_label_angle": 90, "width": 700, "height": 600,
	})), "heatmap.svg"))

	// How strong are each sample's peaks?
	// Each sample's peaks, strongest first: the signal column of the narrowPeak file against its rank.
	var samples []string
	for _, g := range []string{"cKO", "WT"} {
		for r := 1; r <= 3; r++ {
			samples = append(samples, fmt.Sprintf("%s_H3K27ac_ChIPseq_REP%d", g, r))
		}
	}
	enrichments := make([][]float64, len(samples))
	every := biolang.Table{Columns: []string{"reps", "peak_enrichment", "peak_rank", "genotype"}}
	for i, s := range samples {
		peaks := must(bl.ReadTsv("data/"+s+"_peaks.narrowPeak.gz", map[string]any{"header": false}))
		column, _ := peaks.Column("col7")
		for _, x := range column {
			enrichments[i] = append(enrichments[i], num(x))
		}
		for k, rank := range ranksDown(enrichments[i]) {
			every.Rows = append(every.Rows, []any{s, enrichments[i][k], rank, strings.Split(s, "_")[0]})
		}
	}
	rankPlot := func(prefix, title string) any {
		chosen := biolang.Table{Columns: every.Columns[:3]}
		for _, r := range every.Rows {
			if strings.HasPrefix(r[0].(string), prefix) {
				chosen.Rows = append(chosen.Rows, r[:3])
			}
		}
		return must(bl.LayeredPlot(chosen, map[string]any{
			"x": "peak_rank", "y": "peak_enrichment", "color_by": "reps", "theme": "bw", "width": 700, "height": 500,
			"title": title, "title_align": "center", "xlabel": "Peak rank", "ylabel": "Peak enrichment", "legend_title": "",
			"vertical_grid": false, "horizontal_grid": false,
			"layers": []any{map[string]any{"geom": "line"},
				map[string]any{"geom": "hline", "yintercept": 4, "linetype": "dashed", "color": "red"}},
		}))
	}
	must(bl.SaveSvg(rankPlot("WT", "WT samples"), "wt_rank.svg"))
	must(bl.SaveSvg(rankPlot("cKO", "cKO samples"), "cko_rank.svg"))
	strength := biolang.Table{Columns: []string{"sample", "genotype", "peaks", "median_enrichment", "above_4"}}
	for i, s := range samples {
		above := 0
		for _, x := range enrichments[i] {
			if x >= 4 {
				above++
			}
		}
		strength.Rows = append(strength.Rows, []any{s, strings.Split(s, "_")[0], len(enrichments[i]), median(enrichments[i]), above})
		fmt.Printf("%s peaks %d median %.2f at least 4: %d\n", s, len(enrichments[i]), median(enrichments[i]), above)
	}

	// How are the enrichments spread in each genotype?
	// The course's dashed black line is the median of the last file it read, WT replicate 3.
	middle := median(enrichments[5])
	fmt.Printf("median line at %.4f\n", middle)
	must(bl.SaveSvg(must(bl.LayeredPlot(every, map[string]any{
		"x": "peak_enrichment", "fill_by": "genotype", "theme": "bw", "width": 700, "height": 500,
		"title": "Histogram of peak enrichment values", "title_align": "center", "xlabel": "Peak enrichment",
		"legend_title": "", "vertical_grid": false, "horizontal_grid": false,
		"layers": []any{map[string]any{"geom": "histogram"},
			map[string]any{"geom": "vline", "xintercept": middle, "linetype": "dashed"},
			map[string]any{"geom": "vline", "xintercept": 4, "linetype": "dashed", "color": "red"}},
	})), "histogram.svg"))

	// Save the results.
	must(bl.WriteCsv(places, "pca.csv"))
	must(bl.WriteCsv(must(bl.Rename(pairs, "name", "sample")), "correlation.csv"))
	must(bl.WriteCsv(strength, "enrichment.csv"))
	must(bl.WriteCsv(must(bl.Rename(bins, "name", "bin")), "vst.csv"))
	fmt.Println("saved pca.csv correlation.csv enrichment.csv vst.csv pca.svg heatmap.svg wt_rank.svg cko_rank.svg histogram.svg")
}
