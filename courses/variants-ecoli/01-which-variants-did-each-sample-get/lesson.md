# Which variants did each sample get?

**The question.** Three samples of one E. coli population (Ara-3 of the long-term evolution
experiment), taken after 5,000, 15,000 and 50,000 generations, were sequenced and compared
with their ancestor's genome. Every difference
found is a **variant**. Which kinds of change are they, and how many did each sample get?

**Why it matters.** A table of variant calls is where most work on mutations starts. Before
asking what a variant does, you count them, check how sure each call is, and see whether one
sample stands out.

**The goal.** Read the table of calls, count the bases the single-base changes turn into,
filter the calls by quality, and sum up each sample.

## What you will learn

- What the columns of a variant table say: position, reference and alternative base, quality, depth.
- How to count the rows of each category and draw the counts as bars.
- How to keep the rows that pass a test, and sum up groups of rows.

## Data

The course's table of variant calls: 801 rows, one for each variant of a sample, with 29
columns taken from the VCF file of each sample.

| File | What it holds |
|---|---|
| `combined_tidy_vcf.csv` | `sample_id`, the position (`POS`), the reference and alternative bases (`REF`, `ALT`), the call's quality (`QUAL`), whether it is an insertion or deletion (`INDEL`), the read depth (`DP`), the mapping quality (`MQ`) and more |

## Step: Which bases do the SNPs change to?

A **SNP** changes one base, so its `ALT` is one letter; an insertion or deletion has a longer
one. Of the 801 calls, 707 are SNPs: 211 to A, 139 to C, 154 to G and 203 to T. In the course
these are a factor, and `plot()` of a factor draws one bar for each level, in alphabetical
order: here a bar layer that counts the rows of each base, in the plain look of R's base
graphics (`theme: "base"`).

The second plot puts the bars from the rarest base to the commonest, as the course does by
giving the factor its levels in order of their counts: C, G, T, A.

## Step: Which calls pass a filter?

A filter keeps the rows for which a test is true. Sample SRR2584863 has 25 calls; 19 of them
have a quality (`QUAL`) of at least 100, and 23 have a mapping quality (`MQ`) of at least 50
or a quality of at least 100. Tests can be joined: 77 SNPs lie between 1 and 2 million bases
and have a quality above 200.

## Step: How sure is each call?

`QUAL` is **PHRED-scaled**: a quality of Q means that the chance that the site does not vary
after all is 10 to the power -Q/10. A quality of 30 is one in a thousand. The course turns it
into the probability that the variant is real, `POLPROB`. The least sure call has a quality of
4.38, a probability of only 0.64.

## Step: How many variants does each sample have, and how deep are they?

Grouping the rows by sample and summing up each group: SRR2584866 has 766 of the 801 calls,
SRR2584863 25 and SRR2589044 10. SRR2584866 is the sample from 50,000 generations, and by then
the population had become a **mutator**, with a raised mutation rate (the course's metadata
says so); SRR2584863 is from 15,000 generations and SRR2589044 from 5,000. Each sample's calls are covered by
about 10 reads on average (`DP`), from 2 to 79. 101 of the calls are insertions or deletions.

## Step: Save the results.

The count of each base the SNPs change to, and for each sample its variants, indels and read
depths.

## Common mistakes

- **Counting all the calls as SNPs.** An indel's `ALT` is several letters; keep the
  one-letter ones, or the rows where `INDEL` is false.
- **Reading QUAL as a probability.** It is a PHRED score: 20 is one in a hundred, 30 one in a
  thousand.
- **Comparing samples by their counts alone.** SRR2584866 has many more calls because it is
  later and its population mutates faster, not because its calls are deeper: its depths are
  like the others'.

## Your own data

1. Turn a VCF file into a table with one row per variant, as the course's file is.
2. Filter it on `QUAL`, `DP` or `MQ` as your data needs.
3. Group by sample, or by chromosome, and count or average what you need.

## Exercises

1. How many variants of SRR2584866 have a read depth (DP) of at least 10?
2. What is the mean mapping quality (MQ) of each sample, to one decimal, in the order of their names?
