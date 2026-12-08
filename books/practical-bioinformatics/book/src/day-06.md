# Day 6: Reading Sequencing Data

## The Problem

Your sequencing facility sends you a 50 GB FASTQ file. It contains millions of short DNA reads, each with a quality score for every base. Some reads are garbage --- adapter contamination, low quality, too short. Before any analysis, you must separate the good reads from the bad. This is quality control, and it is the first step of every sequencing project.

Today is the first day we work with real bioinformatics data formats. Everything before this was foundations. From here on, the biology gets real.

---

## What Is a FASTQ File?

FASTQ is the universal format for sequencing data. Every sequencing platform --- Illumina, PacBio, Oxford Nanopore --- outputs FASTQ files. Each record in a FASTQ file has exactly four lines:

```
@SRR123456.1 length=150        <- Read name (starts with @)
ATCGATCGATCGATCGATCG...         <- DNA sequence
+                               <- Separator (always a single +)
IIIIIIIHHHHHGGGFFF...           <- Quality scores (ASCII-encoded)
```

The first line is the read identifier --- it starts with `@` and usually contains a unique ID, sometimes with metadata like instrument name, flowcell, and tile coordinates.

The second line is the DNA sequence itself --- the bases called by the sequencer.

The third line is a separator. It is always `+`, sometimes followed by the read name again.

The fourth line is the quality string. Every character encodes the confidence the sequencer has in the corresponding base call. This is where the real information lives.

### Phred Quality Scores

Quality scores use the Phred scale, named after the original base-calling program from the Human Genome Project. The formula is:

```
Q = -10 * log10(P_error)
```

A higher Q means lower error probability. The score is encoded as an ASCII character by adding 33 to the numeric value (this is the Sanger/Illumina 1.8+ encoding used by all modern sequencers):

| Phred Score | Error Rate | Accuracy | ASCII Character |
|-------------|------------|----------|-----------------|
| 10 | 1 in 10 | 90% | `+` |
| 20 | 1 in 100 | 99% | `5` |
| 30 | 1 in 1,000 | 99.9% | `?` |
| 40 | 1 in 10,000 | 99.99% | `I` |

Most Illumina sequencers produce reads with average quality between Q28 and Q35. A Q30 average is generally considered good. Reads below Q20 are usually discarded.

To decode: take the ASCII value of the character and subtract 33. The character `I` has ASCII value 73, so its Phred score is 73 - 33 = 40.

---

## Reading FASTQ Files in BioLang

BioLang provides two ways to read FASTQ files: eager loading and streaming.

### Eager Loading

> **Requires CLI:** This example uses file I/O not available in the browser. Run with `bl run`.

```bio
# Read a FASTQ file (eager --- loads all into memory)
let reads = read_fastq("examples/sample.fastq")
println(f"Total reads: {len(reads)}")
let r = first(reads)
println(f"First read: {r.id} ({r.length} bp)")
```

```
Total reads: 100
First read: ecoli_lacZ_001 (150 bp)
```

Each read is a record with five fields:
- `id` --- the read identifier (without the `@`, up to the first space)
- `description` --- the rest of the header line, if any
- `seq` --- the DNA sequence
- `length` --- the number of bases
- `quality` --- the quality string (same length as `seq`)

### Streaming

For large files, loading everything into memory is impractical. A 50 GB FASTQ file might contain 300 million reads. Use streaming instead:

> **Requires CLI:** This example uses file I/O not available in the browser. Run with `bl run`.

```bio
# Streaming --- process one at a time, constant memory
let stream = fastq("data/large_sample.fastq")
let count = stream |> count()
println(f"Read count: {count}")
```

```
Read count: 300000000
```

| Function | Memory | Use Case |
|----------|--------|----------|
| `read_fastq()` | Loads all reads | Small files (< 1 GB), random access needed |
| `fastq()` | Constant (one read at a time) | Large files, sequential processing |

The rule of thumb: if the file fits comfortably in RAM, use `read_fastq()`. Otherwise, use `fastq()`. For this chapter, we use `read_fastq()` because our sample data is small.

---

## Exploring Read Quality

Before filtering, you need to know what you are working with. BioLang's `read_stats()` gives you a summary in one call:

> **Requires CLI:** This example uses file I/O not available in the browser. Run with `bl run`.

```bio
# Quality statistics for a FASTQ file
let stats = read_stats("examples/sample.fastq")
println(f"Total reads: {stats.total_reads}")
println(f"Total bases: {stats.total_bases}")
println(f"Mean length: {round(stats.length.mean, 1)}")
println(f"Mean quality: {round(stats.quality.mean, 1)}")
println(f"GC content: {round(stats.gc_content * 100, 1)}%")
```

```
Total reads: 100
Total bases: 14637
Mean length: 146.4
Mean quality: 37.1
GC content: 55.5%
```

Length and quality come back as sub-records: `stats.length` holds `min`, `max`, `mean`, `median` and `n50`, and `stats.quality` holds `mean`, `q20_pct`, `q30_pct` and `per_position`. Here the mean quality is taken over every base in the file.

For deeper analysis, you can compute per-read quality scores using pipes:

> **Requires CLI:** This example uses file I/O not available in the browser. Run with `bl run`.

```bio
# Per-read quality analysis
let reads = read_fastq("examples/sample.fastq")
let qualities = reads |> map(|r| mean_phred(r.quality))
println(f"Quality range: {round(min(qualities), 1)} - {round(max(qualities), 1)}")
println(f"Mean quality: {round(mean(qualities), 1)}")
```

```
Quality range: 25.8 - 39.6
Mean quality: 37.1
```

The `mean_phred()` function takes a quality string and returns the average Phred score across all bases. This is the single most useful number for judging a read.

### Quality Visualization

> **Requires CLI:** This example uses file I/O not available in the browser. Run with `bl run`.

```bio
# Quality distribution: count reads in each band of mean quality
let reads = read_fastq("examples/sample.fastq")
let qualities = reads |> map(|r| mean_phred(r.quality))
bar_chart({
    "Q20-25": qualities |> filter(|q| q >= 20 and q < 25) |> len(),
    "Q25-30": qualities |> filter(|q| q >= 25 and q < 30) |> len(),
    "Q30-35": qualities |> filter(|q| q >= 30 and q < 35) |> len(),
    "Q35-40": qualities |> filter(|q| q >= 35 and q < 40) |> len(),
})
```

```
  Q20-25 | 0
  Q25-30 |███ 8
  Q30-35 | 0
  Q35-40 |████████████████████████████████████████ 92
```

This immediately tells you the shape of your quality distribution. A good library will be skewed toward the right (higher quality), as this one is: the only reads below Q30 are the eight low-quality dnaA reads. If most reads pile up below Q20, something went wrong with sequencing.

`quality_plot()` shows the other classic view: quality along the read. Give it one list of Phred scores per read (`parse_qual()` decodes a quality string) and it draws the median quality at each position:

```bio
reads
    |> map(|r| parse_qual(r.quality))
    |> quality_plot()
```

```
  Per-position median quality (100 reads, 150 positions)
  ██████████████████████████████████████████████████████████████████████████████████████████████████████████████████████████████████████████████████████
  █ ≥30 (good)  ▄ 20-29 (ok)  ▁ <20 (poor)
```

---

## Filtering Reads

Not every read deserves to continue to analysis. Filtering removes reads that would introduce noise or artifacts. A typical filtering pipeline applies three checks:

![FASTQ read filtering decision tree](images/day06-fastq-filtering.svg)

### Built-in Filtering

BioLang provides `filter_reads()` for the most common quality filters. It works file to file: it reads one FASTQ, writes the reads that pass to another, and returns a record that counts what happened:

> **Requires CLI:** This example uses file I/O not available in the browser. Run with `bl run`.

```bio
# Filter reads by length and mean quality
let result = filter_reads("examples/sample.fastq", "results/filtered.fastq",
    {min_len: 50, min_quality: 20})
println(f"Before: {result.total} reads")
println(f"After:  {result.passed} reads")
println(f"Kept:   {round(result.passed * 100.0 / result.total, 1)}%")
println(f"Too short: {result.too_short}, low quality: {result.low_quality}")

let clean = read_fastq("results/filtered.fastq")
```

```
Before: 100 reads
After:  97 reads
Kept:   97.0%
Too short: 3, low quality: 0
```

Only the three 29 bp reads fail: even the low-quality dnaA reads average Q25.8, above the Q20 cutoff. Besides `min_len` and `min_quality`, the options record takes `max_len` (default 500), `max_n` (most N bases allowed, default 5) and `complexity` (minimum dinucleotide entropy, default 0.3); the result also counts `too_long`, `too_many_n` and `low_complexity` reads.

### Custom Filtering with Pipes

For more specific criteria, compose your own filters using `filter()`:

> **Requires CLI:** This example uses file I/O not available in the browser. Run with `bl run`.

```bio
# Custom filtering with pipes
let reads = read_fastq("examples/sample.fastq")

let clean = reads
    |> filter(|r| len(r.seq) >= 50)
    |> filter(|r| mean_phred(r.quality) >= 20)
    |> filter(|r| gc_content(r.seq) > 0.2 and gc_content(r.seq) < 0.8)
    |> collect()

println(f"Clean reads: {len(clean)}")
```

```
Clean reads: 90
```

Each `filter()` call removes reads that fail the predicate. The pipe chain reads like a checklist: keep reads that are long enough, high enough quality, and have reasonable GC content. The GC filter catches what `filter_reads()` let through: the four GC-rich and three AT-rich contaminant reads.

Why filter on GC content? Extreme GC values (below 20% or above 80%) often indicate contamination --- adapter dimers, primer artifacts, or DNA from a different organism. A typical mammalian genome has ~40% GC content.

---

## Trimming Low-Quality Bases

Sometimes a read has good bases at the start but degrades toward the end. This is normal --- Illumina quality drops along the read. Rather than throwing away the entire read, you can trim off the bad bases:

> **Requires CLI:** This example uses file I/O not available in the browser. Run with `bl run`.

```bio
# Quality trimming --- remove low-quality bases from the 3' end
let result = trim_quality("examples/sample.fastq", "results/trimmed.fastq", 20)
println(f"Bases trimmed: {result.bases_trimmed}")

let reads = read_fastq("examples/sample.fastq")
let trimmed = read_fastq("results/trimmed.fastq")

# Check how trimming affected lengths
let original_lengths = reads |> map(|r| len(r.seq))
let trimmed_lengths = trimmed |> map(|r| len(r.seq))

println(f"Mean length before: {round(mean(original_lengths), 1)}")
println(f"Mean length after:  {round(mean(trimmed_lengths), 1)}")
```

```
Bases trimmed: 256
Mean length before: 146.4
Mean length after:  143.8
```

Like `filter_reads()`, `trim_quality()` works file to file and returns a summary record (`total_reads`, `passed_reads`, `bases_trimmed`, `output`). It walks in from the 3' end of each read and removes bases until it reaches one whose quality meets the threshold; a read with no such base is dropped. Here only the eight dnaA reads end below Q20, and each loses its last 32 bases. Trimmomatic's SLIDINGWINDOW mode is a gentler variant that averages over a window of bases instead of stopping at the first good one.

After trimming, you typically filter again to remove reads that became too short:

```bio
let trimmed_and_filtered = trimmed
    |> filter(|r| len(r.seq) >= 50)
    |> collect()
println(f"Reads after trim + length filter: {len(trimmed_and_filtered)}")
```

---

## Adapter Detection and Removal

Sequencing adapters are synthetic DNA sequences ligated to your library fragments. If the insert is shorter than the read length, the sequencer reads through into the adapter. These adapter sequences must be removed because they are not part of the genome.

> **Requires CLI:** This example uses file I/O not available in the browser. Run with `bl run`.

```bio
# Detect adapters in reads
let adapters = detect_adapters("examples/sample.fastq")
println(f"Adapters detected: {len(adapters)}")
for a in adapters {
    println(f"  {a.name} ({a.adapter}): {a.count} reads")
}
```

```
Adapters detected: 1
  Illumina Universal (AGATCGGAAGAG): 2 reads
```

> **Requires CLI:** This example uses file I/O not available in the browser. Run with `bl run`.

```bio
# Trim adapters
let result = trim_adapters("examples/sample.fastq", "results/adapter-trimmed.fastq", ["AGATCGGAAGAGC"])
println(f"Reads trimmed: {result.trimmed_reads}")
println(f"Reads written: {result.written_reads}")
```

```
Reads trimmed: 2
Reads written: 97
```

`detect_adapters()` checks every read for the known Illumina Universal, Nextera and small-RNA adapters and returns one record per adapter it finds, with its `adapter` sequence, `name`, `count` and `rate`. `trim_adapters()` cuts each read where the adapter starts and drops reads left shorter than 36 bases, which is why the three 29 bp reads are not written.

Common adapters include:
- **Illumina TruSeq**: `AGATCGGAAGAGC`
- **Nextera**: `CTGTCTCTTATACACATCT`
- **Small RNA**: `TGGAATTCTCGG`

---

## K-mer Analysis for Quality Assessment

K-mers are subsequences of length k. Counting k-mer frequencies across your reads can reveal contamination, library bias, or technical artifacts. In a clean library, k-mer frequencies should follow a roughly normal distribution. Spikes at specific k-mers suggest adapter contamination or PCR duplicates.

> **Requires CLI:** This example uses file I/O not available in the browser. Run with `bl run`.

```bio
# K-mer frequency analysis
let reads = read_fastq("examples/sample.fastq")

# Count k-mers in the first read
let first_seq = first(reads).seq
let kmer_freq = kmer_count(first_seq, 5)
println(f"Distinct 5-mers: {nrow(kmer_freq)}")
println(kmer_freq |> arrange("-count", "kmer") |> head(10))
```

```
Distinct 5-mers: 124
Table: 10 rows x 2 cols
 kmer  | count
 <str> | <int>
 ------+------
 CAGGG | 3
 AAGCT | 2
 ACCAT | 2
 ATCAT | 2
 ATCGA | 2
 ATGGC | 2
 ATTCA | 2
 CACCA | 2
 CATGA | 2
 CATTC | 2
```

A 150 bp read has 146 overlapping 5-mers. `kmer_count()` counts *canonical* k-mers: a k-mer and its reverse complement are the same piece of double-stranded DNA, so they share one row, listed under whichever comes first alphabetically. That is why `CAGGG` scores 3: the read contains `CCCTG` twice and `CAGGG` once. The table comes back sorted by count; `arrange("-count", "kmer")` also puts ties in alphabetical order.

If you see a single 5-mer appearing hundreds of times, that is a red flag --- it likely corresponds to adapter sequence or a PCR artifact.

---

## Writing Clean Reads

After filtering and trimming, save the clean reads to a new FASTQ file:

> **Requires CLI:** This example uses file I/O not available in the browser. Run with `bl run`.

```bio
# Save filtered reads to a new file
let reads = read_fastq("examples/sample.fastq")
let clean = reads
    |> filter(|r| len(r.seq) >= 50 and mean_phred(r.quality) >= 20)
    |> collect()
write_fastq(clean, "results/clean_reads.fastq")
println(f"Wrote {len(clean)} clean reads")
```

```
Wrote 97 clean reads
```

`filter_reads()` and `trim_quality()` write their own output files; `write_fastq()` is for reads you filtered in memory. The output FASTQ preserves the read IDs, sequences (potentially trimmed), and quality scores. Downstream tools like aligners (BWA, Bowtie2) expect standard FASTQ input, so this step ensures compatibility.

---

## Complete QC Pipeline

Here is a complete quality control pipeline that combines everything from this chapter. This is the kind of script you would run on every new sequencing dataset:

> **Requires CLI:** This example uses file I/O not available in the browser. Run with `bl run`.

```bio
# Complete FASTQ QC Pipeline

println("=== FASTQ Quality Control Pipeline ===")

# Step 1: Read stats
let stats = read_stats("examples/sample.fastq")
println(f"\n1. Raw data summary:")
println(f"   Reads: {stats.total_reads}")
println(f"   Bases: {stats.total_bases}")
println(f"   Mean quality: {round(stats.quality.mean, 1)}")

# Step 2: Load and filter
let reads = read_fastq("examples/sample.fastq")
let clean = reads
    |> filter(|r| len(r.seq) >= 50)
    |> filter(|r| mean_phred(r.quality) >= 20)
    |> collect()

let pass_rate = round(len(clean) * 100.0 / len(reads), 1)
println(f"\n2. Filtering results:")
println(f"   Input:  {len(reads)} reads")
println(f"   Passed: {len(clean)} reads ({pass_rate}%)")

# Step 3: Quality summary of clean reads
let clean_quals = clean |> map(|r| mean_phred(r.quality))
println(f"\n3. Clean read quality:")
println(f"   Mean: {round(mean(clean_quals), 1)}")
println(f"   Min:  {round(min(clean_quals), 1)}")

# Step 4: GC content check
let gc_values = clean |> map(|r| gc_content(r.seq))
println(f"\n4. GC content:")
println(f"   Mean GC: {round(mean(gc_values) * 100, 1)}%")

# Step 5: Write output
write_fastq(clean, "results/qc_passed.fastq")
println(f"\n5. Output written to results/qc_passed.fastq")
println("=== Pipeline complete ===")
```

```
=== FASTQ Quality Control Pipeline ===

1. Raw data summary:
   Reads: 100
   Bases: 14637
   Mean quality: 37.1

2. Filtering results:
   Input:  100 reads
   Passed: 97 reads (97.0%)

3. Clean read quality:
   Mean: 37.0
   Min:  25.8

4. GC content:
   Mean GC: 55.5%

5. Output written to results/qc_passed.fastq
=== Pipeline complete ===
```

This pipeline runs in well under a second on the 100-read sample file. On a real 50 GB FASTQ with 300 million reads, you would switch to streaming with `fastq()` and it would take a few minutes.

---

## Exercises

1. **Top 10 longest reads.** Write a script that reads a FASTQ file and prints the 10 longest reads by sequence length. Hint: use `sort()` on a mapped list of lengths, or `arrange()` on a table.

2. **Q30 percentage.** Calculate what percentage of reads have a mean quality score >= Q30. This is a standard QC metric reported by sequencing facilities.

3. **Strict base filter.** Build a custom filter that keeps only reads where *every* base has quality >= Q15. Use `min_phred()` instead of `mean_phred()`. How many reads survive compared to the mean-based filter?

4. **GC shift analysis.** Compare GC content distributions before and after quality filtering. Does removing low-quality reads change the GC distribution? Calculate mean GC for raw reads and for filtered reads.

---

## Key Takeaways

- **FASTQ = sequence + quality** for every base. Four lines per record, always.
- **Phred scores**: Q20 = 99% accurate, Q30 = 99.9%, Q40 = 99.99%. Higher is better.
- **Always QC before analysis** --- garbage in, garbage out. This is not optional.
- Use `fastq()` streaming for large files, `read_fastq()` for small ones.
- `filter_reads()` handles standard filtering file to file; custom `filter()` chains handle special cases in memory.
- `trim_quality()` removes low-quality bases from read ends --- better than discarding entire reads.
- K-mer analysis can reveal contamination and artifacts before they corrupt your results.

---

## What's Next

Tomorrow we tackle the rest of the bioinformatics file format zoo: FASTA for reference genomes, VCF for variants, BED for genomic regions, GFF for gene annotations, and BAM for alignments. You will learn when to use each format and how to convert between them.
