# Which genes change?

**The question.** Cells were given too much of the protein MOV10, or too little of it.
Their RNA was sequenced and the reads were counted for each gene. Which genes respond?

**Why it matters.** The same comparison is made for a drug against no drug, or a tumour
against healthy tissue. It tells you which genes to look at next, out of 23,000.

**The goal.** A list of genes that change, with how much and how sure, that you can defend.

## What you will learn

- Compare groups of samples with a count model.
- Read a fold change, a test statistic and an adjusted p-value.
- Test three groups at once.

## Data

Each row is a gene, each column a sample, and each number the reads counted for that
gene. These are raw counts: whole numbers, not normalized. The model needs them that way.

| Group | Samples | Meaning |
|---|---|---|
| control | IR.1, IR.2, IR.3 | treated with an irrelevant siRNA |
| knockdown | KD.2, KD.3 | makes less MOV10 |
| overexpression | OE.1, OE.2, OE.3 | makes more MOV10 |

## Step: Compare every group with the control.

A sample sequenced more deeply has more reads for every gene. The **size factors** correct
for this: 1.56 means about one and a half times the usual depth.

The model then estimates, for each gene, its level in the control and how far each group
is from that. It also estimates how much the gene varies between samples of the same
group. With two or three samples that is hard to see from one gene, so genes with a
similar level help each other.

## Step: How many genes change in each group?

`padj` is the p-value corrected for testing thousands of genes. Below 0.05 means: of the
genes on this list, we expect about 5 in 100 to be there by chance. With only two or three
samples in a group, the real share can be higher.

`log2fc` is the change on a log2 scale: 1 is twice as much, -1 is half, 0 is no change.

Some genes have no `padj`. They have too few reads to say anything, and leaving them out
makes the test stronger for the others.

## Step: Genes that differ between any of the three groups.

The tests above compare one group with the control. A **likelihood ratio test** asks one
question of all groups: does the gene fit a model with groups better than a model without?
Use it when there are three groups or more, or a time course. It has no fold change,
because it compares more than two groups.

## Step: The surest changes of the overexpression.

MOV10 itself comes first, with a `log2fc` of 5.1: about 34 times its normal level. That is
what the experiment did to the cells, so it is a good check that the samples are labelled
correctly.

## Step: Save every gene.

Save all genes, not only those on the list. A later step, such as looking for pathways,
needs to know which genes were tested and did not change.

## Common mistakes

- **Normalized counts as input.** The model needs raw counts. CPM or TPM values give wrong
  p-values without any error message.
- **The wrong reference group.** Without `reference`, the first name in the alphabet is the
  reference. Here that is `control` by luck; with `treated` and `untreated` it would be
  `treated`, and every fold change would have the wrong sign.
- **Reading a p-value as a size.** A tiny change can be very sure. Look at `log2fc` too.

## Your own data

1. Put the counts in a file with one column of gene names and one column for each sample.
2. Write the samples table: the name of each column, and its group.
3. Change `control` to the name of your reference group.

Sequenced in batches? Add the batch to the table and use `~ batch + group`.

## Exercises

1. How many genes change at least twofold in the overexpression, with `padj` below 0.05?
2. How many genes change in both the knockdown and the overexpression?
