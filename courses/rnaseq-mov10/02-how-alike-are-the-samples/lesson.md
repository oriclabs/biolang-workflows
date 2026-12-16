# How alike are the samples?

**The question.** Before asking which genes change, ask whether the samples are what their
labels say. Are the three control samples alike? Do the knockdown and overexpression
samples stand apart from them?

**Why it matters.** A swapped label, a failed library or a batch effect can be larger than
the effect you are looking for. The tests in the next lessons cannot see that: they trust
the labels. A few minutes of looking here can save a wrong list of genes.

**The goal.** A picture of how the samples relate, and the knowledge to read it: what
separates the samples most, and whether any sample is out of place.

## What you will learn

- Why counts are transformed before they are compared, and how.
- Read a PCA plot: what each axis means and what its share of the variance says.
- Read a correlation heatmap with the samples clustered.

## Data

The counts of the first lesson: each row a gene, each column a sample, each number the
reads counted for that gene. Raw counts again: the transformation needs them.

| Group | Samples | Meaning |
|---|---|---|
| control | IR.1, IR.2, IR.3 | treated with an irrelevant siRNA |
| knockdown | KD.2, KD.3 | makes less MOV10 |
| overexpression | OE.1, OE.2, OE.3 | makes more MOV10 |

## Step: Put the counts on a scale where a gene's spread does not grow with its level.

A gene with 10,000 reads differs between samples by hundreds of reads; one with 10 reads by
a few. Compared as they are, the most abundant genes would decide everything. A plain log
turns that around: among genes with few reads, chance makes the largest relative
differences.

The **variance-stabilising transformation** (`vst`) is a log for genes with many reads and
pulls genes with few reads together, so that a gene's spread no longer depends on its level.
It uses the same curve of how much genes vary as the model of the first lesson. It ignores
the groups (`blind`), so that the check does not assume what it is checking.

The course uses `rlog`, which does the same more slowly. DESeq2's authors suggest `vst` for
the same purpose, and with more than about 20 samples `rlog` takes long.

## Step: The principal components of the 500 genes that vary the most.

**PCA** looks for the direction in which the samples differ most: the first component
(PC1). The second (PC2) is the largest difference left, at a right angle to the first. Each
comes with its share of all the variance.

Here PC1 holds 72% and separates the overexpression from the other samples. PC2 holds 24%
and separates the knockdown from the control. Each group sits together, so the labels and
the data agree. The groups are the largest difference, as they should be.

Only the 500 genes that vary most are used, as DESeq2's `plotPCA` does: genes that do not
vary add only noise. The sign of a component means nothing, so each is turned to point the
same way in every tool.

## Step: The third and fourth components, over all genes.

`plotPCA` shows only the first two components. A difference smaller than the groups, such
as a batch, can still show on a later one, so look at the next two as well. This takes all
genes, as the course's note does with `prcomp`.

PC3 holds 8% and PC4 4%. Neither separates the groups: PC3 sets OE.3 apart from OE.2, and
PC4 sets IR.3 apart from the other two controls. They show how samples of one group differ,
which is what is left once the groups are accounted for. Had a known factor, such as the day
the samples were made, lined up with one of them, it would belong in the model.

## Step: How alike is every pair of samples, over all genes?

The **correlation** of two samples is 1 if their genes rise and fall together exactly. All
pairs here are above 0.99, which is usual: most genes are at much the same level in every
sample. What matters is which pairs are the closest.

The heatmap orders the samples so that the most alike stand together, and the tree beside it
shows how they join. The bar above the columns gives each sample's group, in pheatmap's
colours. Each group forms its own branch. Two samples of one group are never less alike
than 0.9977.

The colours change what you see. The course's note draws the same correlations in six
blues, each for a sixth of the range, and without borders. The closest pairs, whose
correlations differ only in the fourth decimal, then all take the one darkest blue, and the
heatmap no longer shows which of them are closer.

## Step: Save the results.

Save the transformed counts too: the next lessons draw heatmaps of genes from them.

## Common mistakes

- **Testing genes on transformed counts.** The transformation is for looking. The tests of
  the first lesson need the raw counts.
- **Reading the axes as equal.** PC1 here is three times PC2. A plot with square axes makes
  them look equally important.
- **Removing a sample because it is a bit apart.** Look for a reason first: a note from the
  lab, a low read count, a known batch. Without one, keep it.

## Your own data

1. Put the counts in a file with one column of gene names and one column for each sample.
2. Write the samples table with the group of each sample, as in the first lesson.
3. Colour the plot by anything else you know about the samples, such as batch or sex: if the
   samples separate by it, add it to the design of the model.

## Exercises

1. What share of the variance does the first component hold if it is made from the 2000 genes
   that vary most, not 500?
2. Which gene varies the most between the samples?
