# How large is each change?

**The question.** The first lesson found which genes change when cells make too much MOV10.
How large is each change, and how far can a single number be trusted?

**Why it matters.** A gene with five reads that goes from 2 to 8 has quadrupled, on paper.
Ranked by fold change, such genes come first, though the next experiment would likely
show something else. A list for the lab, or a plot for a paper, needs changes that are
sure as well as large.

**The goal.** For every gene, the change, how sure it is, and a shrunken change that can be
ranked; an MA plot before and after shrinking; and the numbers up and down.

## What you will learn

- Why some genes get no p-value, and the three reasons.
- What shrinking a fold change does, and when it matters.
- Read an MA plot.

## Data

The counts of the first lesson: each row a gene, each column a sample, each number the
reads counted for that gene.

| Group | Samples | Meaning |
|---|---|---|
| control | IR.1, IR.2, IR.3 | treated with an irrelevant siRNA |
| knockdown | KD.2, KD.3 | makes less MOV10 |
| overexpression | OE.1, OE.2, OE.3 | makes more MOV10 |

## Step: Test the overexpression against the control.

The same test as in the first lesson. Not every gene gets a p-value, for one of three reasons:

- **No reads** in any sample: there is nothing to test.
- **An outlying count**: one sample far from the others of its group, which the test would
  trust too much. With two or three samples a group none is flagged here.
- **Too few reads to count**: genes with a low mean are left out of the adjustment for
  testing many genes, because they could not reach significance anyway, and leaving them
  out lets more of the others through.

6,468 genes change at an adjusted p-value below 0.05, about half up and half down.

## Step: Shrink the changes where the evidence is weak.

The change of a gene with few reads is rough: its standard error is large. **Shrinking**
pulls each change toward zero by as much as its evidence is weak. A gene with many reads
keeps its change; one with few loses most of it.

The pull comes from a prior over all genes: most changes are small, and a few are large.
This is the method of the course's `lfcShrink(type = "apeglm")`. Shrinking changes neither
the p-values nor which genes change; it changes the sizes, for ranking and plotting.

Here 509 tested genes more than double or halve; after shrinking, 214 still do.

The shrunken changes are found by a search for the top of each gene's posterior. Where
BioLang's differ from apeglm's, BioLang's are higher on that same posterior: checked one by
one for 1,286 genes, BioLang was higher for 969, the same for 207, and never lower by more
than two millionths. apeglm stops a little short. For genes with a handful of reads the
posterior can have two tops, one near zero and one near the unshrunk change, and the two
searches may end on different ones.

## Step: Draw the changes against the mean level.

An **MA plot** puts each gene's change (M) against its mean level (A). `ma_plot` draws it as
DESeq2's `plotMA` does: genes that change at an adjusted p-value below 0.05 in blue, the
rest in grey, and changes beyond 2 as triangles at the edge.

Before shrinking, genes with few reads, on the left, spread widely. After, they lie close to
zero, while genes with many reads keep their changes. Blue genes at a low level and far
from zero are those whose evidence is strong despite few reads.

## Step: Save the results.

The table has both changes for every gene, and the next lessons draw from it.

## Common mistakes

- **Ranking by the raw fold change.** Genes with a handful of reads come first. Rank by the
  shrunken change, or by the p-value.
- **Taking a missing p-value for "no change".** It means the gene could not be tested; the
  three reasons above say why.
- **Filtering by the shrunken change and then by the p-value, and calling it one test.** A
  threshold on the size belongs in the test itself (`threshold` in `nb_test`).

## Your own data

1. Look at the reasons for missing p-values: many outliers point at a sample to check.
2. Use the shrunken change for ranking and plots, and the test for which genes change.

## Exercises

1. Test the knockdown against the control. How many genes go up, and how many down, at an
   adjusted p-value below 0.05?
2. How many genes of the overexpression change at an adjusted p-value below 0.05 and by at
   least half, a shrunken log2 fold change beyond 0.58?
