# How alike are the samples?

**The question.** Replicates of one group should look alike, and the two groups should
differ. Do these six samples behave that way, both in where their reads fall and in how
strong their peaks are?

**Why it matters.** A replicate that sits apart from its group can come from a failed
experiment, a mislabelled tube or a real difference in the tissue. Whatever the cause, it
would weigh on every later comparison between the groups, so it is better found now.

**The goal.** Compare the samples twice: by the reads in bins across the whole genome, with
principal components and a correlation heatmap, and by the enrichment of each sample's
peaks, ranked and as a histogram.

## What you will learn

- Why read counts are transformed before they are compared, and with what.
- How to read a PCA plot and a clustered correlation heatmap of samples.
- What a plot of enrichment against peak rank shows, and how to choose a threshold from it.

## Data

The same study as the first lesson: H3K27ac in the cortex of mouse embryos, three normal (WT)
samples and three without PRDM16 (cKO).

| File | What it holds |
|---|---|
| `multiBAMsummary_noinput.tab.gz` | the reads of each ChIP sample in 10 kb bins of the genome, from deepTools multiBamSummary |
| `<sample>_peaks.narrowPeak.gz` | the peaks MACS2 called in each of the six samples |

## Step: Read the reads in bins of the genome.

deepTools' multiBamSummary cut the genome into 273,121 bins of 10,000 bases and counted each
sample's reads in every bin. Its file names the columns with quotes, `'cKO_1'`, which the
program takes off; each bin is named by its chromosome and start.

## Step: Where does each sample sit on the principal components?

A bin with many reads also varies more between samples, so on raw counts the busiest bins
would decide every comparison. The **variance-stabilising transformation** (vst) of DESeq2
puts the counts on a log-like scale where a bin's spread no longer grows with its level.
DESeq2's `vst()` fits the curve it needs to 1000 bins chosen across the range of means;
`vst(counts, {nsub: 1000})` does the same.

**Principal component analysis** then finds the directions in which the samples differ most.
The first component holds 33% of the variance and the second 22%. Along the first, the
samples run from cKO_1 to WT_3, cKO on one side and WT on the other; the second sets WT_1
apart from cKO_2 and cKO_3. The groups separate, but not cleanly: a third of the variance is
far from all of it.

## Step: How alike is every pair of samples?

The correlation of the transformed counts over all bins, for every pair of samples. Every
pair is above 0.97, as expected when most of the genome is the same in all samples; the
clustering at the sides still puts each genotype together, and the coloured bar above the
columns shows it.

## Step: How strong are each sample's peaks?

Column 7 of a narrowPeak file is the peak's **enrichment**: how many times more reads than
the background. Ranked from the strongest peak down, each replicate draws a curve; replicates
whose curves follow each other agree on how strong their peaks are. The dashed red line is a
threshold of 4. Between 84% and 90% of each sample's peaks reach it, and the curves fall
below it only at their very end, so the course does not filter on enrichment.

| Sample | Peaks | Median enrichment | Enrichment of 4 or more |
|---|---|---|---|
| cKO replicate 1 | 86,148 | 6.69 | 77,545 |
| cKO replicate 2 | 83,089 | 6.37 | 72,790 |
| cKO replicate 3 | 91,053 | 6.32 | 78,302 |
| WT replicate 1 | 100,570 | 6.04 | 87,657 |
| WT replicate 2 | 111,978 | 5.86 | 93,603 |
| WT replicate 3 | 81,030 | 6.54 | 71,667 |

## Step: How are the enrichments spread in each genotype?

All peaks in one histogram, stacked by genotype. More than half the peaks have an enrichment between 4
and 10, with a long tail of strong ones up to 76. The cKO samples have fewer peaks but slightly higher
median enrichment. The dashed black line is drawn where the course draws it: at the median
of the last file its code read, WT replicate 3 (6.54), not of all the peaks.

## Step: Save the results.

The place of each sample on the components, the correlations, the strength of each sample's
peaks and the transformed counts.

## Common mistakes

- **Comparing raw counts.** Without the transformation, a few bins with many reads decide
  the PCA and the correlations.
- **Reading meaning into a component's sign.** A component and its mirror image are the same
  component; tools may draw it either way. Every program here turns the first component so
  that WT_3 is positive and the second so that WT_1 is.
- **Taking the black line for the median of all peaks.** In the course's code it is the
  median of whichever file was read last.

## Your own data

1. Count the reads of each sample in bins, for example with deepTools:
   `multiBamSummary bins --bamfiles *.bam --labels ... --outRawCounts counts.tab`.
2. Read the table, name the bins and the samples, and transform it with `vst`.
3. Read each sample's narrowPeak file and rank its peaks by column 7.

## Exercises

1. Which two samples are the most alike, by the correlation of their transformed counts?
2. How many peaks of WT replicate 2 have an enrichment of 10 or more?
