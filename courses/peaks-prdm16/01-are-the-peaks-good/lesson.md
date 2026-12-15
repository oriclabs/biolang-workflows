# Are the peaks good?

**The question.** A peak caller has marked, in each sample, the places where the ChIP found
more DNA than chance would give. Before asking where the peaks differ between groups, ask
whether each sample's peaks can be trusted at all.

**Why it matters.** A sample with too few reads, a library copied too often or an
antibody that caught little will still give a file of peaks. Later steps cannot tell those
peaks from good ones; only the numbers about each sample can.

**The goal.** Know what a peak file holds, and judge each sample against the guidelines of
the ENCODE project: enough reads, well mapped, more signal than noise, and a library of
many different fragments.

## What you will learn

- Read a narrowPeak file, and why its starts count from 0.
- What each quality number measures: total reads, mapping rate, NSC, RSC, FRiP, NRF.
- The thresholds ENCODE gives for them, and how to read a sample that misses one.

## Data

The study (Baizabal and others, Neuron 2018) asked how the enzyme PRDM16 shapes which
genes the developing mouse cortex turns on. Here it is the histone mark **H3K27ac**, which
sits at active promoters and enhancers, measured by ChIP-seq in the cortex of embryos at day
15.5: three normal (WT) and three without PRDM16 in the cortex (cKO). Each ChIP has an
**input**: the same chromatin sequenced without the antibody, the background against which
peaks are called.

The course ran the reads through the nf-core/chipseq pipeline, which aligned them, called
peaks with MACS2 and measured each sample. Two of its files are used here:

| File | What it holds |
|---|---|
| `metrics.csv` | one row per sample: reads, mapping, cross-correlation, FRiP, NRF and peak count |
| `WT_H3K27ac_ChIPseq_REP1_peaks.narrowPeak.gz` | the peaks of the first WT sample, as MACS2 wrote them |

## Step: Read a peak file and see what each peak holds.

A **narrowPeak** file is a BED file with four more columns, and no header line:

| Column | Meaning |
|---|---|
| chrom, start, end | where the peak is |
| name, score, strand | a name, a score for browsers, and no strand (`.`) |
| signal | how many times more reads than the background, at the summit |
| p, q | the peak's p-value and q-value, as -log10 |
| summit | where the most reads are, counted from the start |

BED counts positions from **0**, and the end is not part of the peak, so a peak's width is
`end - start` with nothing added. The first WT sample has 100,570 peaks, typically 400
bases wide; the widest spans 47 kb, a long stretch of acetylation called as one peak.

## Step: Did every sample get enough reads, and did they map?

ENCODE asks for at least **20 million reads** per sample (the dashed line). Four samples fall
just short, at 19.2 to 19.6 million, and two WT inputs have more than 120 million. The ChIP
samples are close to one another, which is what matters most for comparing them.

The **mapping rate** is the share of reads placed at one place in the genome. Above 70% is
good; every sample here maps 94% or more.

## Step: Is there more signal than noise?

On a peak, reads from the plus strand pile up a little before the binding site and reads
from the minus strand a little after it. Shift one strand against the other by the length of
a fragment and the two pile-ups line up: their **cross-correlation** peaks.

- **NSC** is that peak over the lowest correlation at any shift. 1 means no enrichment;
  below 1.1 is weak. Here 1.39 to 1.58.
- **RSC** compares it with the smaller peak at the length of a read, which comes from how
  reads map rather than from the ChIP. Above 1 is high enrichment, below 0.8 weak. Here
  1.65 to 1.78.
- **FRiP**, the fraction of reads in peaks, is the share of reads that fall in the called
  peaks. ENCODE asks for more than 1% for most marks; a histone mark with many peaks has far
  more. Here 41% to 50%.

These are measured on the ChIP samples only: an input has no peaks to speak of.

## Step: Is each library complex enough, and are the peak counts alike?

A library made from too little DNA holds few different fragments, which are then read many
times. The **non-redundant fraction** (NRF) is the share of reads that are the only ones at
their position. ENCODE calls above 0.9 ideal, 0.8 compliant and 0.5 acceptable. The inputs
are ideal or compliant; the ChIP samples hover at 0.76 to 0.80, acceptable, which is usual
for ChIP, where the antibody catches only part of the DNA.

The **number of peaks** should be alike within a group. They range from 81,030 to 111,978,
with no sample far from the others.

## Step: Save the results.

One row per sample, with whether it has enough reads and maps well, and the level ENCODE
gives its library. This is the table to keep beside the data: a reviewer will ask for it.

## Common mistakes

- **Adding 1 to the start.** A BED start is 0-based. Reading it as 1-based shifts every peak
  by one base, and a width of `end - start + 1` is one too many.
- **Judging inputs by FRiP or peak count.** An input should have no enrichment; those
  numbers are for the ChIP samples.
- **Treating a guideline as a cut-off.** A sample just under 20 million reads, or with an
  NRF of 0.76, is not a failed sample. A sample far from the others of its group is the
  one to look into.

## Your own data

1. nf-core/chipseq writes these numbers in its MultiQC report; tools such as Picard,
   phantompeakqualtools and bedtools give them one by one.
2. Put them in a table with one row per sample and a column for each number, as
   `metrics.csv` is.
3. Read your peak files the same way: MACS2 writes narrowPeak for sharp marks and
   broadPeak, without the summit column, for broad ones.

## Exercises

1. How many peaks of the first WT sample are wider than 2,000 bases?
2. Which ChIP sample has the lowest FRiP?
