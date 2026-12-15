# How do depth and quality vary along the genome?

**The question.** The same 801 variant calls as the first lesson. Along the genome, how many
reads cover each one, and how well do the reads map there? Do the three samples differ?

**Why it matters.** A plot shows in a moment what a table hides: a call with far more reads
than its neighbours, a stretch of the genome where reads map badly, a sample that does not
look like the others. Building a plot one layer at a time is also how ggplot2, the course's
tool, is taught.

**The goal.** Draw the read depth and the mapping quality along the genome, colour them by
sample, split them into panels, count the indels and draw the spread of the depth: all 17 plots
of the course's episode.

## What you will learn

- How a plot is built from data, a mapping of columns to x, y and colour, and layers.
- How to split a plot into panels, one for each sample.
- What a bar layer counts and what a density curve shows.

## Data

The course's table of variant calls, as in the first lesson.

| File | What it holds |
|---|---|
| `combined_tidy_vcf.csv` | one row per variant of a sample: `sample_id`, the position (`POS`), the read depth (`DP`), the mapping quality (`MQ`), the call's quality (`QUAL`), whether it is an indel (`INDEL`) and more |

## Step: Plot the read depth along the genome.

Each variant is a point, its position across and its depth up: `x: "POS", y: "DP"` with a
point layer, as `ggplot(variants, aes(x = POS, y = DP)) + geom_point()`. Most calls have about
10 reads; one at position 627,610 has 79. Points that are half see-through (`alpha: 0.5`)
show where many lie on top of one another, and `color` sets one colour for all of them.

## Step: Colour the points by sample.

Mapping the `sample_id` column to colour gives each sample its own colour and adds a legend.
Nearly all the points are green: 766 of the calls are SRR2584866's. A line layer joins each
sample's calls in order of position; for scattered calls like these the points read better.

## Step: Name the axes and give the plot a title.

`xlabel`, `ylabel` and `title` replace the column names, as `labs()` does. The course then
asks for the mapping quality in the same way: 34 calls have an MQ below 40, where reads also
map elsewhere in the genome. `font_family` sets the typeface, as `theme(text =
element_text(family = "Bookman"))`; if the computer lacks the font, another one is shown.

## Step: Split the plot into one panel for each sample.

`facet_by: "sample_id"` draws one panel for each sample. `facet_layout: "columns"` puts them
side by side, as `facet_grid(~ sample_id)`; `"rows"` one above another, as
`facet_grid(sample_id ~ .)`, with the names at the right. The panels share their axes, so they
can be compared. `theme: "bw"` and no grid lines give a plain white panel. Split by sample, 31
of the 34 low mapping qualities are SRR2584866's, about as many as its share of the calls. The quality of each call
(`QUAL`) is drawn the same way; the course's axis title has its spelling slip, "sacled",
which is kept here.

## Step: Count the indels of each sample.

A bar layer with only an x counts the rows of each value: `INDEL` is false or true, so two bars
in each panel, as `geom_bar()`. SRR2584866 has 675 SNPs and 91 indels; the other two samples
have so few calls that their bars barely show on the shared axis. With `color_by` instead of
`fill_by` the bars keep their grey and get a coloured outline, and `legend: false` drops the
legend, as `show.legend = F`.

## Step: How is the read depth spread?

A density curve is a smoothed histogram whose area is 1, as `geom_density()`. Each call adds a
small bell curve at its depth, and the curves are summed; how wide each bell is comes from the
data (R's bw.nrd0 rule). The depths are most common at about 9.4 reads and trail off to 79. One
curve for each sample, filled and half see-through, shows that their spreads are alike:
SRR2584866 has many more calls, but they are no deeper on the whole.

## Step: Save the results.

The SNPs and indels of each sample, and its mean depth, mapping quality and call quality.

## Common mistakes

- **Setting a colour where a mapping is meant.** `color: "blue"` colours every point blue;
  `color_by: "sample_id"` colours by a column.
- **Comparing panels that do not share an axis.** Here they do, so SRR2584863's few bars look
  tiny next to SRR2584866's; that is the point of sharing.
- **Reading a density curve as counts.** Its height is a density: the area under it is 1
  whatever the number of calls, so a sample with 10 calls has as much area as one with 766.

## Your own data

1. Read your table, one row per observation.
2. Choose the columns for x, y and colour, and the layers: points, lines, bars or densities.
3. Split by a column with `facet_by` when one plot holds too much.

## Exercises

1. How many variants of SRR2584866 have a mapping quality (MQ) below 30?
2. At what depth, to one decimal, is the density of SRR2589044's read depth highest?
