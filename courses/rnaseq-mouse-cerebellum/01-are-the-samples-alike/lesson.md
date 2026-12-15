# Are the samples alike?

**The question.** Twenty-two mice: female and male, before influenza infection and 4 and 8
days after it. The reads of each mouse's cerebellum were counted gene by gene. Before any
test, do the samples look as they should: similar sequencing depths, samples of a group close
together, and the infection showing up?

**Why it matters.** A sample swap, a failed library or a batch effect is far cheaper to find
before the testing than after it. Looking at the counts first also shows what the later steps
have to deal with: samples of different depths, and genes whose spread grows with their mean.

**The goal.** Count the genes and samples, compare the library sizes and size factors, see how
the spread grows with the mean and how the variance stabilising transformation evens it out,
and draw the distances between the samples and their principal components: all nine plots of
the course's quality-control episode.

## What you will learn

- What library sizes and DESeq2's size factors are, and why the two differ a little.
- Why counts are transformed before distances and PCA, and what the transformation does.
- How to read a sample distance heatmap and a PCA plot.

## Data

Study GSE96870 (Blackmore and others, 2017), as the course's repository holds it.

| File | What it holds |
|---|---|
| `GSE96870_counts_cerebellum.csv.gz` | reads of each of 41,786 genes (rows) in each of the 22 samples (columns) |
| `GSE96870_coldata_cerebellum.csv` | one row per sample: its GEO accession, `sex`, `time` (Day0, Day4 or Day8), `infection`, `mouse` and more |
| `GSE96870_rowranges.tsv.gz` | one row per gene: its place on the genome, `ENTREZID`, `product` and `gbkey`, the kind of gene (mRNA, ncRNA and so on) |

## Step: Put the samples in order and name them.

The sample table and the count table name the samples by their GEO accessions, and every
sample in one has a column in the other. The course names each sample by sex, day and mouse,
`Female_Day0_9` for instance, and orders them by group: female before male, day 0 to day 8.
Every later plot keeps this order.

## Step: Leave out genes with too few reads.

A gene needs more than 5 reads over all 22 samples to say anything: 27,430 of the 41,786
genes have that. With more than 10 reads 25,736 would stay, with more than 20, 23,860. Of the
genes kept, 16,859 are mRNAs and 6,789 non-coding RNAs; the rest are mostly exons, misc RNAs
and precursor RNAs.

## Step: Compare the library sizes.

The library size of a sample is the number of its reads that were counted to genes. Here it
runs from 31.6 to 43.4 million. A gene with 100 reads in the smallest library and 137 in the
largest may not differ at all, so counts are never compared raw between samples. The bars are
coloured by group; no group is much deeper than the others.

## Step: Work out the size factors.

DESeq2 divides each sample's counts by a size factor. Its median of ratios compares every
gene in a sample with that gene's geometric mean over all samples and takes the median: a few
genes with very many reads then cannot pull a sample's factor, as they pull its library size.
The factors run from 0.86 to 1.22 and follow the library sizes closely, as the plot shows; the
points that lie off the line are samples whose reads are spread over the genes a little
differently.

## Step: See how the spread grows with the mean.

`meanSdPlot` of the vsn package draws each gene's standard deviation over the 22 samples
against its mean, the genes counted in hexagons, with the running median in red. For raw
counts the standard deviation climbs steeply with the mean: a few highly expressed genes would
then decide every distance between samples. DESeq2's variance stabilising transformation
(`vst()`) turns the counts into values on a log 2 scale whose spread is about the same at
every level; after it the red line is nearly flat. As DESeq2's `vst()` does, the curve it
uses is fitted to 1000 genes spread over the range of means.

## Step: Measure how far apart the samples are.

The distance between two samples is the Euclidean distance between their transformed levels
over all genes. The heatmap shows all of them, ordered by a hierarchical clustering of the
same distances, with each sample's sex and day below. The day 8 samples form their own
branch; within days 0 and 4 the samples part by sex rather than by day. For 14 of the 22
samples the nearest one is of its own group.

## Step: Find the main directions of variation.

A principal component analysis of the 500 genes whose levels vary most, as DESeq2's `plotPCA`
does, finds the directions in which the samples differ most. The first, 37% of the variance,
parts the sexes; the second, 26%, parts day 8 from days 0 and 4. A component's sign means
nothing, so each program turns its components to put `Female_Day0_9` below and to the left,
as in the course.

The course's exercise then pretends the six groups are six donors, `sampleA` to `sampleF`,
each measured at shuffled days. If the samples of one donor lie together, as they do here, the
donor would explain much of the variation, and a test for the day would have to allow for it.
The course shuffles the days anew each time (`sample()`); here one shuffle is fixed so every
program draws the same plot.

## Step: Colour the samples by library size.

On the transformed levels the library size does not line up with either component: the
transformation used the size factors. On the raw counts the first component, 40% of the
variance, runs from the smallest libraries to the largest. Without the size factors, depth
would look like biology.

## Step: Save the results.

Each sample's label, group, library size, size factor and place on the first two components,
and the number of genes of each kind that were kept.

## Common mistakes

- Comparing raw counts between samples. Divide by the size factors first, or let the model do
  it.
- Running PCA or clustering on raw counts. The most expressed genes then decide everything;
  transform first.
- Reading meaning into the sign of a principal component. Only the distances between samples
  along it matter.
