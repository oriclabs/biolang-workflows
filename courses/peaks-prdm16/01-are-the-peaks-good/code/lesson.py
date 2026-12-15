"""Are the peaks good? A peak file first, then the quality of every sample.

ChIP-seq of H3K27ac in mouse cortex: three normal (WT) samples and three
without PRDM16 (cKO), each with an input sample of the same chromatin.
"""
import biolang as bl
import pandas as pd

metrics = pd.read_csv("data/metrics.csv")
print(f"samples {len(metrics)}")

# Read a peak file and see what each peak holds.
# A narrowPeak file is BED with four more columns; it has no header line.
peaks = pd.read_csv("data/WT_H3K27ac_ChIPseq_REP1_peaks.narrowPeak.gz", sep="\t", header=None,
                    names=["chrom", "start", "end", "name", "score", "strand", "signal", "p", "q", "summit"])
peaks["width"] = peaks["end"] - peaks["start"]
print(f"peaks {len(peaks)}")
print(f"median width {peaks['width'].median():.0f}")
print(f"widest {peaks['width'].max()}")
top = peaks.sort_values("signal", ascending=False, kind="stable").iloc[0]
print(f"strongest {top.chrom}:{top.start + top.summit}")

# Did every sample get enough reads, and did they map?
# Samples in R's order (letters before case), last first, as the course's plots show them.
def bars(table, y, title, axis, more, legend):
    order = sorted(table["sample"], key=lambda s: s.lower(), reverse=True)
    return bl.layered_plot(table, {
        "x": "sample", "y": y, "flip": True, "x_levels": order,
        "theme": "bw", "minor_grid": True, "width": 700, "height": 450,
        "title": title, "title_align": "center", "xlabel": "", "ylabel": axis,
        "legend": legend, "legend_title": "Antibody", "legend_title_align": "center",
        "layers": [{"geom": "col", "fill_by": "antibody"}, *more],
    })

def dashed(at, colour):
    return {"geom": "hline", "yintercept": at, "color": colour, "linetype": "dashed", "linewidth": 1.5}

qc = metrics.assign(millions=metrics["total_reads"] / 1e6)
bl.save_svg(bars(qc, "millions", "Total reads", "Millions of reads", [dashed(20, "black")], True), "total_reads.svg")
bl.save_svg(bars(qc, "mapped_reads_pct", "Mapping Rate", "Percent of Reads Mapped", [dashed(70, "black")], True), "mapping_rate.svg")
print(f"under 20 million reads: {(qc['millions'] < 20).sum()}")
print(f"lowest mapping rate {qc['mapped_reads_pct'].min():g}%")

# Is there more signal than noise?
# Strand cross-correlation and the reads in peaks exist only for the ChIP samples.
chip = qc[qc["antibody"] != "input"].reset_index(drop=True)
bl.save_svg(bars(chip, "nsc", "Normalized Strand Cross-Correlation", "NSC coefficient", [], False), "nsc.svg")
bl.save_svg(bars(chip, "rsc", "Relative Strand Cross-Correlation", "RSC Coefficient", [], False), "rsc.svg")
bl.save_svg(bars(chip, "frip", "Fraction of Reads in Peaks", "FRiP", [], False), "frip.svg")
print(f"lowest NSC {chip['nsc'].min()} lowest RSC {chip['rsc'].min()}")
print(f"FRiP from {chip['frip'].min()} to {chip['frip'].max()}")

# Is each library complex enough, and are the peak counts alike?
bl.save_svg(bars(qc, "nrf", "Non-Redundant Fraction", "Non-Redundant Fraction",
                 [dashed(0.9, "#00ff00"), dashed(0.8, "orange"), dashed(0.5, "red")], True), "nrf.svg")
bl.save_svg(bars(chip, "peak_count", "Number of Peaks", "Number of Peaks", [], False), "peaks.svg")
print(f"lowest NRF {qc['nrf'].min():.3f}")
print(f"peaks from {int(chip['peak_count'].min())} to {int(chip['peak_count'].max())}")

# Save the results.
# One row per sample, with ENCODE's guidelines for reads, mapping and library complexity.
level = lambda n: "ideal" if n > 0.9 else "compliant" if n >= 0.8 else "acceptable" if n >= 0.5 else "concerning"
checked = qc.assign(enough_reads=qc["millions"] >= 20, mapped=qc["mapped_reads_pct"] >= 70, library=qc["nrf"].map(level))
checked = checked[["sample", "antibody", "genotype", "millions", "mapped_reads_pct", "nsc", "rsc", "frip", "nrf", "peak_count",
                   "enough_reads", "mapped", "library"]]
checked.to_csv("quality.csv", index=False)
print("saved quality.csv total_reads.svg mapping_rate.svg nsc.svg rsc.svg frip.svg nrf.svg peaks.svg")
