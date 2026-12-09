#!/usr/bin/env python3
"""Day 18: Genomic Coordinates and Intervals (Python version)

Uses pyranges for overlap and nearest queries; files are read with pandas so
rows keep their file order (pyranges sorts by chromosome).
"""

import pandas as pd
import pyranges as pr


def ranges(chrom, starts, ends):
    """A PyRanges of half-open, 0-based intervals."""
    return pr.PyRanges(pd.DataFrame({"Chromosome": [chrom] * len(starts),
                                     "Start": starts, "End": ends}))


def show_interval(chrom, start, end, strand="."):
    """An interval written the way BioLang prints one: chrom:start-end(strand)."""
    return f"{chrom}:{start}-{end}({strand})"


def count_overlaps(tree, chrom, start, end):
    return len(tree.overlap(ranges(chrom, [start], [end])))


def print_table(df):
    """Print a DataFrame the way BioLang prints a table (text and integer columns)."""
    columns = list(df.columns)
    types = ["<int>" if pd.api.types.is_integer_dtype(df[c]) else "<str>" for c in columns]
    rows = [[str(v) for v in row] for row in df.itertuples(index=False)]
    widths = [max(len(h), len(t), *(len(r[i]) for r in rows))
              for i, (h, t) in enumerate(zip(columns, types))]

    def line(cells):
        return "|".join(f" {c:<{w}} " for c, w in zip(cells, widths)).rstrip()

    print(f"Table: {len(rows)} rows x {len(columns)} cols")
    print(line(columns))
    print(line(types))
    print(" " + "+".join("-" * (w + 2) for w in widths)[1:-1])
    for row in rows:
        print(line(row))
    print()


def read_bed(path):
    return pd.read_csv(path, sep="\t", header=None, comment="#",
                       names=["chrom", "start", "end", "name", "score", "strand"])


def read_vcf(path):
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            info = dict(kv.split("=", 1) for kv in parts[7].split(";") if "=" in kv)
            rows.append({"chrom": parts[0], "pos": int(parts[1]), "id": parts[2],
                         "ref": parts[3], "alt": parts[4], "clnsig": info.get("CLNSIG")})
    return pd.DataFrame(rows)


def coverage(starts, ends, chrom):
    """Depth segments: a new segment wherever a read starts or ends; gaps left out."""
    edges = sorted(set(starts) | set(ends))
    segments = []
    for lo, hi in zip(edges, edges[1:]):
        depth = sum(1 for s, e in zip(starts, ends) if s < hi and e > lo)
        if depth > 0:
            segments.append({"chrom": chrom, "start": lo, "end": hi, "depth": depth})
    return pd.DataFrame(segments)


def main():
    # ── 1. Creating intervals ─────────────────────────────────────────

    print("=== Creating Intervals ===\n")

    brca1 = ("chr17", 43044295, 43125483)
    tp53 = ("chr17", 7668402, 7687550)
    print(f"BRCA1: {show_interval(*brca1)}")
    print(f"  Chromosome: {brca1[0]}")
    print(f"  Start: {brca1[1]}")
    print(f"  End: {brca1[2]}")
    print(f"  Length: {brca1[2] - brca1[1]} bp")
    print(f"\nTP53: {show_interval(*tp53)}")
    print(f"  Length: {tp53[2] - tp53[1]} bp")
    gene = pr.PyRanges(pd.DataFrame({"Chromosome": ["chr17"], "Start": [43044295],
                                     "End": [43125483], "Strand": ["-"]}))
    print(f"Strand: {gene.df['Strand'].iloc[0]}")

    # ── 2. Reading BED files ──────────────────────────────────────────

    print("\n=== Reading BED Files ===\n")

    exons = read_bed("data/exons.bed")
    print(f"Exon regions: {len(exons)}")
    print(f"Total exonic bases: {(exons['end'] - exons['start']).sum()}")

    print("\nFirst 5 exons:")
    for _, e in exons.head(5).iterrows():
        print(f"  {e['name']}: {e['chrom']}:{e['start']}-{e['end']} ({e['end'] - e['start']} bp)")

    # ── 3. Interval trees and overlap queries ─────────────────────────

    print("\n=== Interval Trees ===\n")

    regions = ranges("chr17", [43044295, 43060000, 43080000, 43100000],
                     [43050000, 43070000, 43090000, 43125483])
    query = ("chr17", 43065000, 43085000)
    hits = regions.overlap(ranges(query[0], [query[1]], [query[2]]))
    print(f"Query: {show_interval(*query)}")
    print(f"Overlapping regions: {len(hits)}")
    print(f"Number of overlaps: {count_overlaps(regions, *query)}")

    print("\nBulk overlap queries:")
    queries = [("chr17", 43045000, 43046000), ("chr17", 43065000, 43066000),
               ("chr17", 43095000, 43096000)]
    counts = [count_overlaps(regions, *q) for q in queries]
    for i, n in enumerate(counts):
        print(f"  Query {i}: {n} overlaps")
    print(f"  Total (bulk_overlaps): {sum(counts)}")

    lonely = ("chr17", 43055000, 43056000)
    middle = (lonely[1] + lonely[2]) // 2
    # The region closest to the query's midpoint. (PyRanges.nearest() does the
    # same, but its sorted_nearest backend fails on Windows' 32-bit C long.)
    rows = regions.df
    gap = (rows["Start"] - middle).clip(lower=0) + (middle - rows["End"] + 1).clip(lower=0)
    nearest = rows.loc[gap.idxmin()]
    print(f"\nNearest to {show_interval(*lonely)}: "
          f"{nearest['Chromosome']}:{nearest['Start']}-{nearest['End']}")

    # ── 4. Variant-in-region filtering ────────────────────────────────

    print("\n=== Variant-in-Region Filtering ===\n")

    variants = read_vcf("data/variants.vcf")
    exon_tree = pr.PyRanges(exons.rename(columns={"chrom": "Chromosome", "start": "Start",
                                                  "end": "End"})[["Chromosome", "Start", "End"]])
    # VCF positions are 1-based; the base at POS is [POS-1, POS) in 0-based BED terms
    exonic = [count_overlaps(exon_tree, v.chrom, v.pos - 1, v.pos) > 0
              for v in variants.itertuples()]
    print(f"Total variants: {len(variants)}")
    print(f"Exonic variants: {sum(exonic)}")
    print(f"Intronic/intergenic: {len(variants) - sum(exonic)}")

    # ── 5. Coverage analysis ──────────────────────────────────────────

    print("\n=== Coverage Analysis ===\n")

    reads = [(100, 250), (150, 300), (200, 350), (400, 550), (420, 600)]
    cov = coverage([s for s, _ in reads], [e for _, e in reads], "chr1")
    print(f"Coverage segments: {len(cov)}")
    print_table(cov)
    print(f"Maximum depth: {cov['depth'].max()}")

    # ── 6. Coordinate conversion ──────────────────────────────────────

    print("\n=== Coordinate Conversion ===\n")

    bed_start, bed_end = 43044294, 43044295
    vcf_pos = bed_start + 1
    print(f"BED {bed_start}-{bed_end} -> VCF pos {vcf_pos}")

    vcf_p = 43044295
    bed_s, bed_e = vcf_p - 1, vcf_p
    print(f"VCF pos {vcf_p} -> BED {bed_s}-{bed_e}")

    roundtrip = bed_s + 1
    print(f"Round-trip VCF pos: {roundtrip} (should be {vcf_p})")

    # ── 7. GFF annotations ────────────────────────────────────────────

    print("\n=== GFF Annotations ===\n")

    gff = pd.read_csv("data/annotations.gff", sep="\t", comment="#", header=None,
                      names=["seqid", "source", "type", "start", "end", "score",
                             "strand", "phase", "attributes"])
    print(f"GFF features: {len(gff)}")
    brca1_exons = gff[(gff["type"] == "exon") & gff["attributes"].str.contains("BRCA1")]
    print(f"BRCA1 exons: {len(brca1_exons)}")
    # GFF is 1-based and closed: [start, end] becomes [start - 1, end)
    exon_tree2 = pr.PyRanges(pd.DataFrame({"Chromosome": brca1_exons["seqid"],
                                           "Start": brca1_exons["start"] - 1,
                                           "End": brca1_exons["end"]}))
    print(f"Interval tree built from {len(brca1_exons)} exons")
    hit = exon_tree2.overlap(ranges("chr17", [43045684 - 1], [43045684])).df.iloc[0]
    print(f"chr17:43045684 falls in the exon at {hit['Start']}-{hit['End']} (0-based)")

    # ── 8. Writing BED files ──────────────────────────────────────────

    print("\n=== Writing BED Files ===\n")

    high_cov = pd.DataFrame({
        "chrom": ["chr17", "chr17"],
        "start": [43044295, 43100000],
        "end": [43050000, 43125483],
    })
    high_cov.to_csv("results/high_coverage.bed", sep="\t", header=False, index=False)
    print("Wrote high-coverage regions to BED file")

    # ── 9. Exome coverage report ──────────────────────────────────────

    print("\n=== Exome Coverage Report ===\n")

    targets = read_bed("data/exons.bed")
    print(f"Target regions: {len(targets)}")
    print(f"Total target bases: {(targets['end'] - targets['start']).sum()}")

    on = [count_overlaps(exon_tree, v.chrom, v.pos - 1, v.pos) > 0 for v in variants.itertuples()]
    on_target = variants[on].reset_index(drop=True)
    off_target = len(variants) - len(on_target)
    # BioLang's round() rounds half away from zero; Python's rounds half to even
    rate = int(len(on_target) * 100.0 / len(variants) * 10 + 0.5) / 10
    print("\nVariant classification:")
    print(f"  On-target:  {len(on_target)}")
    print(f"  Off-target: {off_target}")
    print(f"  On-target rate: {rate}%")

    by_chrom = on_target.groupby("chrom").size().reset_index(name="n")
    print("\nOn-target variants per chromosome:")
    print_table(by_chrom)

    on_target.to_csv("results/on_target_variants.csv", index=False)
    print("\nResults saved")
    print("\n=== Report complete ===")


if __name__ == "__main__":
    main()
