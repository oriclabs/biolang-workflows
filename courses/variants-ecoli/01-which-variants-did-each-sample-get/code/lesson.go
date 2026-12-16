// Which variants did each sample get? A table of variant calls, the bases
// the SNPs change to, and the counts that sum up each sample.
// Three E. coli samples from a long-term evolution experiment, each called
// against the ancestor's genome. One row per variant of a sample.
package main

import (
	"fmt"
	"log"
	"math"
	"os"
	"slices"
	"strconv"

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

// num is a whole number or a fraction, as a float64.
func num(value any) float64 {
	if whole, ok := value.(int64); ok {
		return float64(whole)
	}
	return value.(float64)
}

// text is a number as BioLang prints it: as short as it can be, without ".0".
func text(x float64) string {
	return strconv.FormatFloat(x, 'f', -1, 64)
}

func median(xs []float64) float64 {
	s := slices.Clone(xs)
	slices.Sort(s)
	half := len(s) / 2
	if len(s)%2 == 1 {
		return s[half]
	}
	return (s[half-1] + s[half]) / 2
}

func main() {
	// The BioLang C library: see Setup.
	library := must(biolang.Open(os.Getenv("BIOLANG_LIBRARY")))
	bl := must(library.Session())
	defer bl.Close()

	variants := must(bl.ToTable(must(bl.ReadCsv("data/combined_tidy_vcf.csv"))))
	rows := variants.Records()
	fmt.Printf("variants %d columns %d\n", len(rows), len(variants.Columns))

	// Which bases do the SNPs change to?
	// A SNP's ALT is one base; an indel's is longer. Bars as R's plot() of a factor draws them.
	var snps []Record
	counts := map[string]int{}
	for _, v := range rows {
		if alt, ok := v["ALT"].(string); ok && slices.Contains([]string{"A", "C", "G", "T"}, alt) {
			snps = append(snps, Record{"ALT": alt})
			counts[alt]++
		}
	}
	var letters []string
	for b := range counts {
		letters = append(letters, b)
	}
	slices.Sort(letters)
	for _, b := range letters {
		fmt.Printf("%s %d\n", b, counts[b])
	}
	bars := func(levels []string) any {
		return must(bl.LayeredPlot(must(bl.Table(snps)), map[string]any{
			"x": "ALT", "x_levels": levels, "theme": "base", "width": 504, "height": 504,
			"xlabel": "", "ylabel": "", "legend": false, "layers": []any{map[string]any{"geom": "bar"}},
		}))
	}
	must(bl.SaveSvg(bars(letters), "snps.svg"))
	// The same bars from the rarest base to the commonest.
	rising := slices.Clone(letters)
	slices.SortStableFunc(rising, func(a, b string) int { return counts[a] - counts[b] })
	must(bl.SaveSvg(bars(rising), "snps_ordered.svg"))
	fmt.Printf("rarest %s commonest %s\n", rising[0], rising[3])

	// Which calls pass a filter?
	// Each filter keeps the rows for which its test is true.
	first, good, either, window := 0, 0, 0, 0
	for _, v := range rows {
		qual, mq, pos := num(v["QUAL"]), num(v["MQ"]), num(v["POS"])
		if v["sample_id"] == "SRR2584863" {
			first++
			if qual >= 100 {
				good++
			}
			if mq >= 50 || qual >= 100 {
				either++
			}
		}
		if pos >= 1e6 && pos <= 2e6 && qual > 200 && !v["INDEL"].(bool) {
			window++
		}
	}
	fmt.Printf("SRR2584863 %d\n", first)
	fmt.Printf("SRR2584863 with QUAL >= 100: %d\n", good)
	fmt.Printf("SRR2584863 with MQ >= 50 or QUAL >= 100: %d\n", either)
	fmt.Printf("SNPs between 1 and 2 Mb with QUAL > 200: %d\n", window)

	// How sure is each call?
	// QUAL is PHRED-scaled: the chance that the site does not vary is 10^(-QUAL/10).
	least, lowest := 0, math.Inf(1)
	for i, v := range rows {
		if p := 1 - math.Pow(10, -num(v["QUAL"])/10); p < lowest {
			least, lowest = i, p
		}
	}
	fmt.Printf("least sure: QUAL %s POLPROB %.4f\n", text(num(rows[least]["QUAL"])), lowest)

	// How many variants does each sample have, and how deep are they?
	// DP is the number of reads that cover the site.
	depths, indels := map[string][]float64{}, map[string]int{}
	var ids []string
	total := 0
	for _, v := range rows {
		id := v["sample_id"].(string)
		if _, seen := depths[id]; !seen {
			ids = append(ids, id)
		}
		depths[id] = append(depths[id], num(v["DP"]))
		if v["INDEL"].(bool) {
			indels[id]++
			total++
		}
	}
	slices.Sort(ids)
	samples := biolang.Table{Columns: []string{"sample_id", "variants", "indels", "mean_DP", "median_DP", "min_DP", "max_DP"}}
	for _, id := range ids {
		dp := depths[id]
		sum := 0.0
		for _, d := range dp {
			sum += d
		}
		mean := sum / float64(len(dp))
		samples.Rows = append(samples.Rows, []any{id, len(dp), indels[id], mean, median(dp), slices.Min(dp), slices.Max(dp)})
		fmt.Printf("%s %d variants, %d indels, mean DP %.2f\n", id, len(dp), indels[id], mean)
	}
	fmt.Printf("indels %d\n", total)

	// Save the results.
	bases := biolang.Table{Columns: []string{"base", "count"}}
	for _, b := range letters {
		bases.Rows = append(bases.Rows, []any{b, counts[b]})
	}
	must(bl.WriteCsv(bases, "alt_bases.csv"))
	must(bl.WriteCsv(samples, "samples.csv"))
	fmt.Println("saved alt_bases.csv samples.csv snps.svg snps_ordered.svg")
}
