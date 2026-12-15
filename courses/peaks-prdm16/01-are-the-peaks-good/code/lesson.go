// Are the peaks good? A peak file first, then the quality of every sample.
// ChIP-seq of H3K27ac in mouse cortex: three normal (WT) samples and three
// without PRDM16 (cKO), each with an input sample of the same chromatin.
package main

import (
	"fmt"
	"log"
	"os"
	"slices"
	"strconv"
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

// Record is one row of a table, by column name.
type Record = map[string]any

func least(rows []Record, column string) float64 {
	return slices.Min(values(rows, column))
}

func most(rows []Record, column string) float64 {
	return slices.Max(values(rows, column))
}

func values(rows []Record, column string) []float64 {
	out := make([]float64, len(rows))
	for i, r := range rows {
		out[i] = num(r[column])
	}
	return out
}

// text is a number as BioLang prints it: as short as it can be, without ".0".
func text(x float64) string {
	return strconv.FormatFloat(x, 'f', -1, 64)
}

// num is a whole number or a fraction, as a float64.
func num(value any) float64 {
	if whole, ok := value.(int64); ok {
		return float64(whole)
	}
	return value.(float64)
}

func main() {
	// The BioLang C library: see Setup.
	library := must(biolang.Open(os.Getenv("BIOLANG_LIBRARY")))
	bl := must(library.Session())
	defer bl.Close()

	metrics := must(bl.ToTable(must(bl.ReadCsv("data/metrics.csv")))).Records()
	fmt.Printf("samples %d\n", len(metrics))

	// Read a peak file and see what each peak holds.
	// A narrowPeak file is BED with four more columns; it has no header line.
	peaks := must(bl.ReadTsv("data/WT_H3K27ac_ChIPseq_REP1_peaks.narrowPeak.gz", map[string]any{"header": false})).Records()
	widths := make([]float64, len(peaks))
	top := peaks[0]
	for i, p := range peaks {
		widths[i] = num(p["col3"]) - num(p["col2"])
		if num(p["col7"]) > num(top["col7"]) {
			top = p
		}
	}
	slices.Sort(widths)
	half := len(widths) / 2
	median := widths[half]
	if len(widths)%2 == 0 {
		median = (widths[half-1] + widths[half]) / 2
	}
	fmt.Printf("peaks %d\n", len(peaks))
	fmt.Printf("median width %.0f\n", median)
	fmt.Printf("widest %.0f\n", widths[len(widths)-1])
	fmt.Printf("strongest %s:%.0f\n", top["col1"], num(top["col2"])+num(top["col10"]))

	// Did every sample get enough reads, and did they map?
	// Samples in R's order (letters before case), last first, as the course's plots show them.
	bars := func(rows []Record, y, title, axis string, more []any, legend bool) any {
		var order []string
		for _, r := range rows {
			order = append(order, r["sample"].(string))
		}
		slices.SortFunc(order, func(a, b string) int { return strings.Compare(strings.ToLower(b), strings.ToLower(a)) })
		return must(bl.LayeredPlot(must(bl.Table(rows)), map[string]any{
			"x": "sample", "y": y, "flip": true, "x_levels": order,
			"theme": "bw", "minor_grid": true, "width": 700, "height": 450,
			"title": title, "title_align": "center", "xlabel": "", "ylabel": axis,
			"legend": legend, "legend_title": "Antibody", "legend_title_align": "center",
			"layers": append([]any{map[string]any{"geom": "col", "fill_by": "antibody"}}, more...),
		}))
	}
	dashed := func(at float64, colour string) any {
		return map[string]any{"geom": "hline", "yintercept": at, "color": colour, "linetype": "dashed", "linewidth": 1.5}
	}
	qc := make([]Record, len(metrics))
	under := 0
	for i, r := range metrics {
		qc[i] = Record{}
		for k, v := range r {
			qc[i][k] = v
		}
		qc[i]["millions"] = num(r["total_reads"]) / 1e6
		if num(qc[i]["millions"]) < 20 {
			under++
		}
	}
	must(bl.SaveSvg(bars(qc, "millions", "Total reads", "Millions of reads", []any{dashed(20, "black")}, true), "total_reads.svg"))
	must(bl.SaveSvg(bars(qc, "mapped_reads_pct", "Mapping Rate", "Percent of Reads Mapped", []any{dashed(70, "black")}, true), "mapping_rate.svg"))
	fmt.Printf("under 20 million reads: %d\n", under)
	fmt.Printf("lowest mapping rate %s%%\n", text(least(qc, "mapped_reads_pct")))

	// Is there more signal than noise?
	// Strand cross-correlation and the reads in peaks exist only for the ChIP samples.
	var chip []Record
	for _, r := range qc {
		if r["antibody"] != "input" {
			chip = append(chip, r)
		}
	}
	must(bl.SaveSvg(bars(chip, "nsc", "Normalized Strand Cross-Correlation", "NSC coefficient", nil, false), "nsc.svg"))
	must(bl.SaveSvg(bars(chip, "rsc", "Relative Strand Cross-Correlation", "RSC Coefficient", nil, false), "rsc.svg"))
	must(bl.SaveSvg(bars(chip, "frip", "Fraction of Reads in Peaks", "FRiP", nil, false), "frip.svg"))
	fmt.Printf("lowest NSC %s lowest RSC %s\n", text(least(chip, "nsc")), text(least(chip, "rsc")))
	fmt.Printf("FRiP from %s to %s\n", text(least(chip, "frip")), text(most(chip, "frip")))

	// Is each library complex enough, and are the peak counts alike?
	must(bl.SaveSvg(bars(qc, "nrf", "Non-Redundant Fraction", "Non-Redundant Fraction",
		[]any{dashed(0.9, "#00ff00"), dashed(0.8, "orange"), dashed(0.5, "red")}, true), "nrf.svg"))
	must(bl.SaveSvg(bars(chip, "peak_count", "Number of Peaks", "Number of Peaks", nil, false), "peaks.svg"))
	fmt.Printf("lowest NRF %.3f\n", least(qc, "nrf"))
	fmt.Printf("peaks from %.0f to %.0f\n", least(chip, "peak_count"), most(chip, "peak_count"))

	// Save the results.
	// One row per sample, with ENCODE's guidelines for reads, mapping and library complexity.
	keep := []string{"sample", "antibody", "genotype", "millions", "mapped_reads_pct", "nsc", "rsc", "frip", "nrf", "peak_count"}
	checked := biolang.Table{Columns: append(slices.Clone(keep), "enough_reads", "mapped", "library")}
	for _, r := range qc {
		var row []any
		for _, c := range keep {
			row = append(row, r[c])
		}
		nrf := num(r["nrf"])
		level := "concerning"
		switch {
		case nrf > 0.9:
			level = "ideal"
		case nrf >= 0.8:
			level = "compliant"
		case nrf >= 0.5:
			level = "acceptable"
		}
		row = append(row, num(r["millions"]) >= 20, num(r["mapped_reads_pct"]) >= 70, level)
		checked.Rows = append(checked.Rows, row)
	}
	must(bl.WriteCsv(checked, "quality.csv"))
	fmt.Println("saved quality.csv total_reads.svg mapping_rate.svg nsc.svg rsc.svg frip.svg nrf.svg peaks.svg")
}
