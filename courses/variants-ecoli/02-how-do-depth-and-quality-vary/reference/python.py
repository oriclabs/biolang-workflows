"""The lesson in pandas and matplotlib, written by us, drawn in ggplot2's look:
a grey panel with white grid lines, ggplot's three colours for the samples,
panels per sample as facet_grid lays them out. The density curves are Gaussian
kernel estimates with R's bw.nrd0 bandwidth, at 512 points over the range of
the depths, as ggplot's stat_density computes them. Run from the lesson's
folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams["svg.hashsalt"] = "learn"
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]

variants = pd.read_csv("data/combined_tidy_vcf.csv")
print(f"variants {len(variants)}")
SAMPLES = sorted(variants["sample_id"].unique())
COLOURS = dict(zip(SAMPLES, ["#F8766D", "#00BA38", "#619CFF"]))


def style(ax, white=False, grid=True):
    """ggplot's panel: grey with white grid lines (theme_grey), or white with a frame (theme_bw)."""
    ax.set_facecolor("white" if white else "#EBEBEB")
    for side in ax.spines.values():
        side.set_visible(white)
        side.set_color("#333333")
    if grid:
        ax.grid(True, color="#EBEBEB" if white else "white", linewidth=1)
        ax.set_axisbelow(True)
    ax.tick_params(colors="#4D4D4D", labelsize=9)


def legend(fig, kind, alpha=1.0):
    handles = [
        plt.Line2D([], [], marker="o", linestyle="", color=COLOURS[s], alpha=alpha) if kind == "point"
        else plt.Line2D([], [], color=COLOURS[s], alpha=alpha) if kind == "line"
        else plt.Rectangle((0, 0), 1, 1, facecolor=COLOURS[s], edgecolor="black", alpha=alpha)
        for s in SAMPLES]
    fig.legend(handles, SAMPLES, title="sample_id", loc="center right", frameon=False, alignment="left")


def figure(rows=1, columns=1, keyed=False):
    fig, axes = plt.subplots(rows, columns, figsize=(7, 5), squeeze=False, sharex=True, sharey=True)
    # Panels in rows carry their strips at the right, between the panels and the legend.
    right = (0.72 if rows > 1 else 0.78) if keyed else (0.92 if rows > 1 else 0.97)
    fig.subplots_adjust(left=0.1, right=right, bottom=0.12, top=0.92, hspace=0.05, wspace=0.05)
    return fig, axes


def scatter(file, y, colour=False, alpha=1.0, single=None, line=False, labels=None, title=None, font=None):
    fig, axes = figure(keyed=colour)
    ax = axes[0][0]
    style(ax)
    if font:
        for text in [ax.xaxis.label, ax.yaxis.label, ax.title]:
            text.set_family(font)
    if colour:
        for s in SAMPLES:
            rows = variants[variants["sample_id"] == s].sort_values("POS", kind="stable")
            if line:
                ax.plot(rows["POS"], rows[y], color=COLOURS[s], alpha=alpha, linewidth=0.75)
            else:
                ax.scatter(rows["POS"], rows[y], s=10, color=COLOURS[s], alpha=alpha, linewidths=0)
        legend(fig, "line" if line else "point", alpha)
    else:
        ax.scatter(variants["POS"], variants[y], s=10, color=single or "black", alpha=alpha, linewidths=0)
    ax.set_xlabel(labels[0] if labels else "POS")
    ax.set_ylabel(labels[1] if labels else y)
    if title:
        ax.set_title(title, loc="left")
    fig.savefig(file)
    plt.close(fig)


def panels(file, y, label, rows=True, white=False):
    fig, axes = figure(3 if rows else 1, 1 if rows else 3, keyed=True)
    for k, s in enumerate(SAMPLES):
        ax = axes[k][0] if rows else axes[0][k]
        style(ax, white=white, grid=not white)
        part = variants[variants["sample_id"] == s]
        ax.scatter(part["POS"], part[y], s=10, color=COLOURS[s], linewidths=0)
        if rows:
            ax.text(1.02, 0.5, s, transform=ax.transAxes, rotation=-90, va="center", fontsize=9,
                    bbox={"facecolor": "#D9D9D9", "edgecolor": "#333333" if white else "none"})
        else:
            ax.set_title(s, fontsize=9, backgroundcolor="#D9D9D9")
    fig.supxlabel("Base Pair Position")
    fig.supylabel(label)
    legend(fig, "point")
    fig.savefig(file)
    plt.close(fig)


# Plot the read depth along the genome.
scatter("depth.svg", "DP")
scatter("depth_alpha.svg", "DP", alpha=0.5)
scatter("depth_blue.svg", "DP", alpha=0.5, single="blue")
deepest = variants.loc[variants["DP"].idxmax()]
print(f"deepest {deepest['DP']} at {deepest['POS']}")

# Colour the points by sample.
scatter("depth_samples.svg", "DP", colour=True, alpha=0.5)
scatter("depth_lines.svg", "DP", colour=True, alpha=0.5, line=True)

# Name the axes and give the plot a title.
named = ("Base Pair Position", "Read Depth (DP)")
scatter("depth_labels.svg", "DP", colour=True, alpha=0.5, labels=named)
scatter("depth_title.svg", "DP", colour=True, alpha=0.5, labels=named, title="Read Depth vs. Position")
scatter("quality.svg", "MQ", colour=True, labels=("Base Pair Position", "Mapping Quality (MQ)"))
scatter("depth_font.svg", "DP", colour=True, alpha=0.5, labels=named, title="Read Depth vs. Position", font="Bookman")

# Split the plot into one panel for each sample.
panels("quality_columns.svg", "MQ", "Mapping Quality (MQ)", rows=False)
panels("quality_rows.svg", "MQ", "Mapping Quality (MQ)")
panels("quality_white.svg", "MQ", "Mapping Quality (MQ)", white=True)
panels("qual_rows.svg", "QUAL", "PHRED-sacled Quality (QUAL)")
print(f"calls with MQ below 40: {(variants['MQ'] < 40).sum()}")

# Count the indels of each sample.
for file, filled in [("indels.svg", True), ("indels_outline.svg", False)]:
    fig, axes = figure(3, 1, keyed=filled)
    for k, s in enumerate(SAMPLES):
        ax = axes[k][0]
        style(ax)
        counts = variants[variants["sample_id"] == s]["INDEL"].value_counts()
        heights = [counts.get(False, 0), counts.get(True, 0)]
        ax.bar([0, 1], heights, width=0.9, color=COLOURS[s] if filled else "#595959",
               edgecolor="none" if filled else COLOURS[s])
        ax.set_xticks([0, 1], ["FALSE", "TRUE"])
        ax.text(1.02, 0.5, s, transform=ax.transAxes, rotation=-90, va="center", fontsize=9,
                bbox={"facecolor": "#D9D9D9", "edgecolor": "none"})
    fig.supxlabel("INDEL")
    fig.supylabel("count")
    if filled:
        legend(fig, "bar")
    fig.savefig(file)
    plt.close(fig)
indels = variants.groupby("sample_id").agg(snps=("INDEL", lambda x: int((~x).sum())), indels=("INDEL", "sum")).reset_index()
for s in indels.itertuples():
    print(f"{s.sample_id} {s.snps} SNPs {s.indels} indels")


# How is the read depth spread?
def bandwidth(x):
    """R's bw.nrd0: 0.9 times the smaller of the standard deviation and IQR/1.34, times n^-1/5."""
    spread = min(np.std(x, ddof=1), (np.quantile(x, 0.75) - np.quantile(x, 0.25)) / 1.34)
    return 0.9 * spread * len(x) ** -0.2


grid = np.linspace(variants["DP"].min(), variants["DP"].max(), 512)


def density(x):
    x = np.asarray(x, dtype=float)
    bw = bandwidth(x)
    return np.exp(-0.5 * ((grid[:, None] - x[None, :]) / bw) ** 2).sum(axis=1) / (len(x) * bw * np.sqrt(2 * np.pi))


fig, axes = figure()
style(axes[0][0])
whole = density(variants["DP"])
axes[0][0].plot(grid, whole, color="black", linewidth=0.75)
axes[0][0].set_xlabel("DP")
axes[0][0].set_ylabel("density")
fig.savefig("depth_density.svg")
plt.close(fig)
fig, axes = figure(keyed=True)
style(axes[0][0], white=True)
for s in SAMPLES:
    curve = density(variants[variants["sample_id"] == s]["DP"])
    axes[0][0].fill_between(grid, curve, color=COLOURS[s], alpha=0.5, linewidth=0)
    axes[0][0].plot(grid, curve, color="black", linewidth=0.75)
axes[0][0].set_xlabel("DP")
axes[0][0].set_ylabel("density")
legend(fig, "bar", 0.5)
fig.savefig("depth_density_samples.svg")
plt.close(fig)
print(f"most common depth about {grid[np.argmax(whole)]:.1f}")

# Save the results.
samples = variants.groupby("sample_id").agg(
    variants=("DP", "size"), mean_DP=("DP", "mean"), mean_MQ=("MQ", "mean"), mean_QUAL=("QUAL", "mean")).reset_index()
indels.to_csv("indels.csv", index=False)
samples.to_csv("samples.csv", index=False)
print("saved indels.csv samples.csv and 17 plots")
