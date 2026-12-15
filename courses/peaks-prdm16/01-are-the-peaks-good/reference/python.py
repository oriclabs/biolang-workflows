"""The lesson with pandas and matplotlib, each plot drawn the way the course's ggplot draws it."""
import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import pandas as pd

plt.rcParams.update({"svg.hashsalt": "lesson", "svg.fonttype": "none", "font.family": "Arial", "font.size": 11})
metrics = pd.read_csv("data/metrics.csv")
print("samples", len(metrics))

# Read a peak file and see what each peak holds.
peaks = pd.read_csv("data/WT_H3K27ac_ChIPseq_REP1_peaks.narrowPeak.gz", sep="\t", header=None,
                    names=["chrom", "start", "end", "name", "score", "strand", "signal", "p", "q", "summit"])
peaks["width"] = peaks["end"] - peaks["start"]
print("peaks", len(peaks))
print(f"median width {peaks['width'].median():.0f}")
print("widest", peaks["width"].max())
top = peaks.sort_values("signal", ascending=False, kind="stable").iloc[0]
print(f"strongest {top.chrom}:{top.start + top.summit}")

# ggplot's colours for two groups, and its theme_bw.
COLOURS = {"H3K27ac": "#F8766D", "input": "#00BFC4"}


def bars(table, column, title, axis, lines=(), legend=True, file=None):
    # Samples in R's order (letters before case), the first at the top.
    order = sorted(table["sample"], key=lambda s: (s.lower(), s.swapcase()))
    t = table.set_index("sample").loc[order]
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.barh(range(len(t)), t[column], color=[COLOURS[a] for a in t["antibody"]], height=0.9, zorder=2)
    ax.set_yticks(range(len(t)), t.index, fontsize=8.8, color="#4D4D4D")
    ax.invert_yaxis()
    ax.set_xlabel(axis)
    ax.set_title(title, loc="center")
    for at, colour in lines:
        ax.axvline(at, color=colour, linestyle="--", linewidth=1.07, zorder=3)
    ax.grid(True, which="both", color="#EBEBEB", zorder=0)
    ax.minorticks_on()
    ax.tick_params(axis="y", which="minor", left=False)
    for side in ax.spines.values():
        side.set_color("#333333")
    if legend:
        handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in COLOURS.values()]
        ax.legend(handles, COLOURS.keys(), title="Antibody", frameon=False, loc="center left", bbox_to_anchor=(1.01, 0.5))
    fig.tight_layout()
    fig.savefig(file)
    plt.close(fig)


# Did every sample get enough reads, and did they map?
qc = metrics.assign(millions=metrics["total_reads"] / 1e6)
bars(qc, "millions", "Total reads", "Millions of reads", [(20, "black")], file="total_reads.svg")
bars(qc, "mapped_reads_pct", "Mapping Rate", "Percent of Reads Mapped", [(70, "black")], file="mapping_rate.svg")
print("under 20 million reads:", int((qc["millions"] < 20).sum()))
print(f"lowest mapping rate {qc['mapped_reads_pct'].min():g}%")

# Is there more signal than noise?
chip = qc[qc["antibody"] != "input"]
bars(chip, "nsc", "Normalized Strand Cross-Correlation", "NSC coefficient", legend=False, file="nsc.svg")
bars(chip, "rsc", "Relative Strand Cross-Correlation", "RSC Coefficient", legend=False, file="rsc.svg")
bars(chip, "frip", "Fraction of Reads in Peaks", "FRiP", legend=False, file="frip.svg")
print(f"lowest NSC {chip['nsc'].min():g} lowest RSC {chip['rsc'].min():g}")
print(f"FRiP from {chip['frip'].min():g} to {chip['frip'].max():g}")

# Is each library complex enough, and are the peak counts alike?
bars(qc, "nrf", "Non-Redundant Fraction", "Non-Redundant Fraction",
     [(0.9, "#00ff00"), (0.8, "orange"), (0.5, "red")], file="nrf.svg")
bars(chip, "peak_count", "Number of Peaks", "Number of Peaks", legend=False, file="peaks.svg")
print(f"lowest NRF {qc['nrf'].min():.3f}")
print(f"peaks from {int(chip['peak_count'].min())} to {int(chip['peak_count'].max())}")

# Save the results.
level = lambda n: "ideal" if n > 0.9 else "compliant" if n >= 0.8 else "acceptable" if n >= 0.5 else "concerning"
checked = qc.assign(enough_reads=qc["millions"] >= 20, mapped=qc["mapped_reads_pct"] >= 70, library=qc["nrf"].map(level))
checked = checked[["sample", "antibody", "genotype", "millions", "mapped_reads_pct", "nsc", "rsc", "frip", "nrf", "peak_count",
                   "enough_reads", "mapped", "library"]]
checked.to_csv("quality.csv", index=False)
print("saved quality.csv")
