# Which genes change?

**The question.** The same 22 mice as in the last lesson: female and male, before influenza
infection and 4 and 8 days after it. Which genes are read more or less often in the
cerebellum 8 days after infection than before it, in both sexes?

**Why it matters.** Thousands of genes are tested at once, each with only a few samples a
group. A gene's own spread is then hard to know, and among thousands of tests many small
p-values come by chance. DESeq2's model deals with both: it borrows the spread from genes with
similar counts, and it adjusts the p-values for the number of tests.

**The goal.** Fit DESeq2's negative binomial model with the design `~ sex + time`, draw the
dispersions, test day 8 against day 0 and male against female, see what independent
filtering and shrunken fold changes do, and draw the ten genes that change most surely: all
four plots of the course's differential expression episode.

## What you will learn

- What a design formula with two factors means, and which coefficients it gives.
- What a gene's dispersion is, and why DESeq2 shrinks it towards a trend.
- How to read a test summary, an MA plot and a heatmap of the top genes.
- What independent filtering and fold-change shrinkage do.

## Data

Study GSE96870 (Blackmore and others, 2017), as the course's repository holds it: the same
three files as in the last lesson.

| File | What it holds |
|---|---|
| `GSE96870_counts_cerebellum.csv.gz` | reads of each of 41,786 genes (rows) in each of the 22 samples (columns) |
| `GSE96870_coldata_cerebellum.csv` | one row per sample: its GEO accession, `sex`, `time` (Day0, Day4 or Day8), `mouse` and more |
| `GSE96870_rowranges.tsv.gz` | one row per gene: its place on the genome, `ENTREZID`, `product` and `gbkey` |

## Step: Put the samples in order and leave out genes with too few reads.

As in the last lesson: the samples grouped by sex and day, and the 27,430 genes with more than
5 reads over all 22 samples. The model does not need this filter, since it filters again
later, but the fit is faster and the plots are less crowded.

## Step: Fit the model.

The design `~ sex + time` gives four coefficients: an intercept for female mice at day 0,
`sexMale` for male against female, and `timeDay4` and `timeDay8` for each day against day 0.
Each gene's counts are modelled as negative binomial, whose variance is `mean + dispersion ×
mean²`: the dispersion is the spread beyond what counting alone gives. With three or four
mice a group, one gene's own dispersion is a rough guess. DESeq2 fits a trend of dispersion
against mean over all genes and pulls each gene's estimate towards it, less so when the gene's
own estimate lies far above.

The plot shows the genes' own estimates in black, the trend in red and the final estimates in
blue. The dispersion falls as the mean rises: genes with few reads vary more, relative to
their mean, than genes with many. The blue points lie between the black ones and the red line,
except for the genes far above it, which keep their own estimates.

## Step: Test day 8 against day 0.

A Wald test of the `timeDay8` coefficient. Because the design holds sex, the change found is
the one both sexes share. With an adjusted p-value below 0.1, 4,472 genes are higher at day 8
and 4,282 lower: almost a third of the genes kept. Ten genes have a count so far from the fit
(by Cook's distance) that they get no p-value, and 3,723 genes with a low mean are left out
of the adjustment (see below). These are the course's numbers exactly.

The genes with the smallest p-values include *Asl*, *Apod* and *Cyp2d22*, higher at day 8, and
*Klk6* and *Fcrls*, lower. The p-values agree with DESeq2's in the first two digits: the
search for each gene's dispersion stops at a slightly different point in each program.

## Step: Test male against female.

The same fit answers a second question: only the coefficient changes, to `sexMale`. Male and
female cerebella differ in far fewer genes: 51 higher in males and 69 lower (DESeq2 finds 70).
Here 8,504 genes are left out of the adjustment: with so few genes found, leaving out more of
the weak ones finds the most.

## Step: Leave out no genes before the adjustment.

The adjustment of the p-values (Benjamini and Hochberg) grows with the number of genes tested.
Genes with very few reads almost never reach a small p-value, so testing them only costs
power. DESeq2 therefore leaves out the genes below a mean that it chooses to find the most
genes; here that left out 3,723. Without it, 4,322 genes are higher and 4,129 lower: fewer,
though the genes left out had no chance of being found.

## Step: Draw the changes against the mean.

DESeq2's `plotMA` draws each gene's log 2 fold change against its mean, the genes found in
blue. Genes with a low mean have the widest spread of changes: a few reads more or less make
a large fold change. Shrinking the fold changes (`lfcShrink` with its default, apeglm) pulls
the changes of genes that carry little information towards 0 and leaves the well measured
ones; the second plot is much narrower at the left. Shrunken changes are for ranking and
drawing; the test stays as it was. Each plot's y axis reaches 1.1 times the 99th percentile
of the sizes of its changes, as `plotMA` sets it.

## Step: Draw the ten genes that change most surely.

The ten genes with the smallest p-values, their variance-stabilised levels each scaled to mean
0 and standard deviation 1, so every row uses the whole colour range. The genes are clustered;
the samples keep their order, with day and sex above. Most of the ten change steadily from day
0 through day 4 to day 8; the day 8 samples stand out in every row.

The course lets ComplexHeatmap choose the colours of the day and sex annotations at random;
here they are fixed so every program draws the same plot. ComplexHeatmap also turns the
branches of the gene tree by the genes' mean levels, and after scaling those means are all 0
but for rounding error: which way a branch turns then follows that error. Here the genes keep
the order of the clustering, so the rows can appear in another order than in the course while
the tree is the same.

## Step: Save the results.

Every gene's test with its place on the genome, its kind and product: the course's
`Day8vsDay0.csv`, with the shrunken change as one more column. And the ten genes of the
heatmap.

## Common mistakes

- Reading the fold change of a gene with few reads as a large effect. Look at its mean, or at
  the shrunken change.
- Counting genes by their raw p-values. With 27,430 tests, 0.1 of them would be below 0.1 by
  chance; use the adjusted p-values.
- Fitting one model per question. One fit with `~ sex + time` answers every comparison of its
  coefficients.
