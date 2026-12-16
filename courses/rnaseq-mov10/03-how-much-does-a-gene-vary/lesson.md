# How much does a gene vary?

**The question.** The first lesson's model compared groups in two steps that it did not
show: it put the samples on one scale, and it estimated how much each gene varies between
samples of the same group. What are those numbers, and are they sound?

**Why it matters.** A sample sequenced twice as deeply has twice the reads of every gene;
without a correction that looks like a change. And a change counts only against how much
a gene varies anyway: estimate that too low and noise looks like a result.

**The goal.** Normalized counts you can compare between samples, and a plot of the
dispersions that tells you whether the data fit the model.

## What you will learn

- How counts are spread, and why they vary more than counting noise.
- Why raw counts cannot be compared between samples, and what a size factor does.
- What a dispersion is, and why each gene's own estimate is pulled toward a curve.
- Read a dispersion plot.

## Data

The counts of the first lesson: each row a gene, each column a sample, each number the
reads counted for that gene.

| Group | Samples | Meaning |
|---|---|---|
| control | IR.1, IR.2, IR.3 | treated with an irrelevant siRNA |
| knockdown | KD.2, KD.3 | makes less MOV10 |
| overexpression | OE.1, OE.2, OE.3 | makes more MOV10 |

## Step: Look at how the counts are spread.

Before any model, look at the counts. The histogram of one sample, OE.1, has a tall bar at
the left: most genes have few reads, and a few have tens of thousands. Counts are not spread
like heights or weights, so methods made for those do not fit them.

Then take the three controls. If a count were Poisson, its variance would equal its mean:
the red line. Almost every gene lies above it, more so the more reads it has; for half of
the genes with reads the variance is at least 13 times the mean. The samples differ in
more than counting noise, and the model has to say by how much: the dispersion, below.

## Step: Correct for how deeply each sample was sequenced.

KD.2 has 33 million reads and OE.3 13 million. Dividing by the total would be wrong: a few
genes with very many reads, or one that changes a lot, would move every other gene.

The **median of ratios** is sturdier. For each gene, take its reads in a sample over its
average over all samples; the median of those ratios is the sample's **size factor**. Most
genes do not change, so the median follows the depth. Divide a sample's counts by its
size factor and the samples can be compared: here every sample then holds about 20
million reads.

Normalized counts are for looking at and for plots. The model takes the raw counts and the
size factors, as in the first lesson.

## Step: Estimate how much each gene varies.

Counts vary more than their mean would suggest. The **dispersion** says by how much: the
square root of a dispersion of 0.04 is 0.2, so the gene's level varies by about 20% between
samples of one group, on top of the counting noise.

From two or three samples a gene's own estimate is rough. The model fits a **curve** of the
dispersion against the mean level over all genes, and pulls each gene's estimate toward it:
far when the gene says little, less when it says more. A gene far above the curve keeps its
own value; it may not follow the model, and treating it as ordinary would make it look
surer than it is.

## Step: Plot the dispersions.

`dispersion_plot` draws it as DESeq2's `plotDispEsts` does: each gene's own estimate in
black, the curve in red, the final values in blue, and circled those that kept their own.
Each point is a gene. The plot looks right when:

- dispersion falls as the mean level rises, and levels off for genes with many reads;
- the genes' own estimates scatter around the curve;
- the final values lie between the two, close to the curve.

That is what this study shows. The pull toward the curve is strong, because the knockdown
has only two samples. Along the bottom lie the genes whose own estimate is at the floor,
0.00000001: about half of them, 10,403 of 19,748. Their reads vary no more than counting
noise alone would make them, which happens often with so few samples, so they say nothing
about the curve and are left out of its fit.

With 59,000 points the plot is saved as PNG: as SVG it would be 5.5 MB. The JavaScript
package saves SVG, because it also runs in a browser, which has no PNG writer.

A cloud with no trend, or dispersions that rise again for genes with many reads, would be a
reason to look for an outlier sample or a contamination.

## Step: Save the results.

The normalized counts serve the plots of the next lessons.

## Common mistakes

- **Testing normalized counts.** The model needs the raw counts; it applies the size factors
  itself.
- **Normalizing by the total number of reads.** One gene with very many reads, or a large
  change in a few genes, then moves all the others.
- **Reading a low dispersion as a good gene.** With few samples, a gene can look steady by
  chance. That is why the estimate is pulled toward the curve.

## Your own data

1. Run the steps on your counts and look at the plot before you test anything.
2. With more samples per group, the pull toward the curve weakens and more genes keep their
   own estimate: that is expected.

## Exercises

1. How many times larger is the largest size factor than the smallest?
2. How many genes have a final dispersion above 0.1, so that their level varies by more than
   about 30% between samples of one group?
