# How many peaks do the replicates share?

**The question.** Three replicates of normal (WT) cortex each gave a list of peaks. How many
places in the genome have a peak in all three, and how many in only one?

**Why it matters.** A peak found in every replicate is unlikely to be noise of one sample.
These shared peaks, the **consensus peaks**, are the ones later lessons build on. How many
there are also says again how well the replicates agree.

**The goal.** Merge the peaks of the three replicates into regions, count the regions of
each combination of replicates, and draw the counts as a Venn diagram and an UpSet plot.

## What you will learn

- How overlapping peaks of several samples are merged into regions.
- What a Venn diagram and an UpSet plot show, and when to prefer the second.
- How to keep the regions shared by more than one replicate.

## Data

The same study as the first two lessons: H3K27ac in the cortex of mouse embryos. This lesson
uses the peaks of the three WT replicates; the exercises use the three cKO ones.

| File | What it holds |
|---|---|
| `<sample>_peaks.narrowPeak.gz` | the peaks MACS2 called in each sample: chromosome, start, end and seven more columns |

## Step: Read the peaks of each replicate.

A narrowPeak file has no header; its first three columns are where the peak is. The program
names them `chrom`, `start` and `end` and keeps only those. The replicates have 100,570,
111,978 and 81,030 peaks.

## Step: Merge the peaks into regions and see which replicates have each.

Peaks of different replicates rarely start and end at the same base, so they are not matched
one to one. Instead every peak of the three files is laid on the genome, and peaks that
overlap by at least one base join into one **region**, however many peaks of each replicate it
holds. This is what ChIPpeakAnno's `findOverlapsOfPeaks(..., connectedPeaks = "merge")` does
in the course; `interval_membership` does the same and adds a true or false column for each
replicate, and how many replicates the region has (`n_sets`).

The 293,578 peaks make 123,585 regions:

| Replicates with a peak | Regions |
|---|---|
| all three | 55,058 |
| 2 only | 26,222 |
| 1 and 2 | 17,083 |
| 1 only | 15,927 |
| 3 only | 4,127 |
| 2 and 3 | 3,691 |
| 1 and 3 | 1,477 |

Almost half of the regions, 55,058, have a peak in all three replicates: a good-sized set of
consensus peaks, as the course says. Replicate 2, which has the most peaks, also has the most
peaks of its own, and replicate 3, with the fewest, has very few.

## Step: Draw the overlaps as a Venn diagram.

One circle for each replicate, in the course's colours, with the count of each part. The
circles are the same size whatever the counts, so the picture shows which parts exist, not
how large they are; and with more than three samples a Venn diagram becomes hard to read.
The names are cut at the edges, as they are in the course's figure.

## Step: Draw them as an UpSet plot.

The same counts as columns, largest first. The dots below each column say which replicates
it is, and the bars at the left are each replicate's number of regions. An UpSet plot stays
readable with many samples and shows sizes as lengths, which are easier to compare than
areas.

## Step: Save the results.

The count of each combination, and the 77,309 regions with a peak in at least two
replicates, with how many replicates each has.

## Common mistakes

- **Counting peaks instead of regions.** One region can hold two peaks of one replicate and
  one of another; with `merge` it counts once. Counting peaks gives other numbers for every
  part of the diagram.
- **Reading the Venn circles as sizes.** They are drawn alike. Compare the numbers, or use
  the UpSet plot.
- **Taking a replicate's bar in the UpSet plot for its peaks.** The bar counts the regions it
  has a peak in: 64,353 for replicate 3, which has 81,030 peaks.

## Your own data

1. Read each replicate's peaks, BED or narrowPeak, and name the first three columns.
2. Pass them to `interval_membership` as a record, one field for each replicate.
3. Count the combinations, draw `venn` or `upset_plot`, and keep the regions where `n_sets`
   is as large as you need.

## Exercises

1. In how many regions do all three cKO replicates have a peak?
2. How many regions have a peak of one cKO replicate only, for replicates 1, 2 and 3?
