// How do depth and quality vary along the genome? One table of variant calls,
// drawn layer by layer as ggplot2 draws it.
// Three E. coli samples of one population, after 5,000, 15,000 and 50,000
// generations. One row per variant of a sample.
package main

import (
	"fmt"
	"log"
	"maps"
	"os"
	"slices"

	biolang "github.com/oriclabs/biolang/sdk/go"
)

// must gives the value, or stops the program on an error.
func must[T any](value T, err error) T {
	if err != nil {
		log.Fatal(err)
	}
	return value
}

// Record is one row of a table, or a set of options, by name.
type Record = map[string]any

// num is a whole number or a fraction, as a float64.
func num(value any) float64 {
	if whole, ok := value.(int64); ok {
		return float64(whole)
	}
	return value.(float64)
}

// with is a copy of the options with more of them.
func with(options Record, more Record) Record {
	all := maps.Clone(options)
	maps.Copy(all, more)
	return all
}

// layer is a list of one layer.
func layer(geom string, more Record) []any {
	return []any{with(Record{"geom": geom}, more)}
}

func main() {
	// The BioLang C library: see Setup.
	library := must(biolang.Open(os.Getenv("BIOLANG_LIBRARY")))
	bl := must(library.Session())
	defer bl.Close()

	table := must(bl.ToTable(must(bl.ReadCsv("data/combined_tidy_vcf.csv"))))
	variants := table.Records()
	fmt.Printf("variants %d\n", len(variants))
	plot := func(options Record, file string) {
		must(bl.SaveSvg(must(bl.LayeredPlot(table, with(options, Record{"width": 700, "height": 500}))), file))
	}

	// Plot the read depth along the genome.
	// Each variant is a point: its position (POS) across, its read depth (DP) up.
	depth := Record{"x": "POS", "y": "DP"}
	plot(with(depth, Record{"layers": layer("point", nil)}), "depth.svg")
	// Points half see-through show where they pile up, and a colour can be set for all.
	plot(with(depth, Record{"layers": layer("point", Record{"alpha": 0.5})}), "depth_alpha.svg")
	plot(with(depth, Record{"layers": layer("point", Record{"alpha": 0.5, "color": "blue"})}), "depth_blue.svg")
	deepest := variants[0]
	for _, v := range variants {
		if num(v["DP"]) > num(deepest["DP"]) {
			deepest = v
		}
	}
	fmt.Printf("deepest %.0f at %.0f\n", num(deepest["DP"]), num(deepest["POS"]))

	// Colour the points by sample.
	// A column mapped to colour gives each sample its own, and a legend.
	bySample := with(depth, Record{"color_by": "sample_id"})
	plot(with(bySample, Record{"layers": layer("point", Record{"alpha": 0.5})}), "depth_samples.svg")
	// Lines join each sample's variants in order of position.
	plot(with(bySample, Record{"layers": layer("line", Record{"alpha": 0.5})}), "depth_lines.svg")

	// Name the axes and give the plot a title.
	labelled := with(bySample, Record{"xlabel": "Base Pair Position", "ylabel": "Read Depth (DP)", "layers": layer("point", Record{"alpha": 0.5})})
	plot(labelled, "depth_labels.svg")
	plot(with(labelled, Record{"title": "Read Depth vs. Position"}), "depth_title.svg")
	// The same for mapping quality (MQ), and the first plot again in another typeface.
	quality := Record{"x": "POS", "y": "MQ", "color_by": "sample_id", "xlabel": "Base Pair Position",
		"ylabel": "Mapping Quality (MQ)", "layers": layer("point", nil)}
	plot(quality, "quality.svg")
	plot(with(labelled, Record{"title": "Read Depth vs. Position", "font_family": "Bookman"}), "depth_font.svg")

	// Split the plot into one panel for each sample.
	// Panels side by side, as facet_grid(~ sample_id), or one above another, as facet_grid(sample_id ~ .).
	plot(with(quality, Record{"facet_by": "sample_id", "facet_layout": "columns"}), "quality_columns.svg")
	plot(with(quality, Record{"facet_by": "sample_id", "facet_layout": "rows"}), "quality_rows.svg")
	// A white background without grid lines, as theme_bw() and no panel grid.
	plot(with(quality, Record{"facet_by": "sample_id", "facet_layout": "rows", "theme": "bw",
		"vertical_grid": false, "horizontal_grid": false}), "quality_white.svg")
	plot(with(quality, Record{"y": "QUAL", "ylabel": "PHRED-sacled Quality (QUAL)", "facet_by": "sample_id", "facet_layout": "rows"}),
		"qual_rows.svg")
	low := 0
	for _, v := range variants {
		if num(v["MQ"]) < 40 {
			low++
		}
	}
	fmt.Printf("calls with MQ below 40: %d\n", low)

	// Count the indels of each sample.
	// A bar layer counts the rows of each value of x: here false and true.
	bars := Record{"x": "INDEL", "facet_by": "sample_id", "facet_layout": "rows", "layers": layer("bar", nil)}
	plot(with(bars, Record{"fill_by": "sample_id"}), "indels.svg")
	plot(with(bars, Record{"color_by": "sample_id", "legend": false}), "indels_outline.svg")
	type sums struct{ variants, snps, indels, dp, mq, qual float64 }
	of := map[string]*sums{}
	for _, v := range variants {
		id := v["sample_id"].(string)
		if of[id] == nil {
			of[id] = &sums{}
		}
		s := of[id]
		s.variants++
		if v["INDEL"].(bool) {
			s.indels++
		} else {
			s.snps++
		}
		s.dp += num(v["DP"])
		s.mq += num(v["MQ"])
		s.qual += num(v["QUAL"])
	}
	ids := slices.Sorted(maps.Keys(of))
	indels := biolang.Table{Columns: []string{"sample_id", "snps", "indels"}}
	samples := biolang.Table{Columns: []string{"sample_id", "variants", "mean_DP", "mean_MQ", "mean_QUAL"}}
	for _, id := range ids {
		s := of[id]
		fmt.Printf("%s %.0f SNPs %.0f indels\n", id, s.snps, s.indels)
		indels.Rows = append(indels.Rows, []any{id, int(s.snps), int(s.indels)})
		samples.Rows = append(samples.Rows, []any{id, int(s.variants), s.dp / s.variants, s.mq / s.variants, s.qual / s.variants})
	}

	// How is the read depth spread?
	// A density curve is a smoothed histogram whose area is 1.
	density := Record{"x": "DP", "layers": layer("density", nil)}
	plot(density, "depth_density.svg")
	plot(Record{"x": "DP", "fill_by": "sample_id", "theme": "bw", "layers": layer("density", Record{"alpha": 0.5})},
		"depth_density_samples.svg")
	curve := must(bl.LayeredPlot(table, with(density, Record{"format": "data"}))).(map[string]any)
	first := func(v any, key string) map[string]any { return v.(map[string]any)[key].([]any)[0].(map[string]any) }
	data := first(first(first(curve, "panels"), "layers"), "curves")["data"].(biolang.Table)
	peak, top := 0.0, -1.0
	for _, p := range data.Records() {
		if num(p["density"]) > top {
			peak, top = num(p["x"]), num(p["density"])
		}
	}
	fmt.Printf("most common depth about %.1f\n", peak)

	// Save the results.
	must(bl.WriteCsv(indels, "indels.csv"))
	must(bl.WriteCsv(samples, "samples.csv"))
	fmt.Println("saved indels.csv samples.csv and 17 plots")
}
