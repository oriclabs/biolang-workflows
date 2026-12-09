#!/usr/bin/env python3
"""Day 21: Performance and Parallel Processing — Python equivalent."""

import csv
import os
import time
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import cpu_count

from Bio import SeqIO


def gc_content(seq):
    seq = str(seq).upper()
    if len(seq) == 0:
        return 0.0
    gc = sum(1 for c in seq if c in "GC")
    return gc / len(seq)


def count_kmers(args):
    seq, k = args
    seq = str(seq)
    if len(seq) < k:
        return 0
    return len([seq[i:i+k] for i in range(len(seq) - k + 1)])


def analyze_read_gc(seq):
    return gc_content(seq)


def bl_round(x, places):
    """Round half away from zero, as BioLang does (Python rounds half to even)."""
    scaled = abs(x) * 10 ** places
    whole = int(scaled + 0.5)
    return (whole if x >= 0 else -whole) / 10 ** places


def fmt(value):
    """A float the way BioLang prints it: 150.0 rather than 150."""
    return f"{value:.1f}" if value == int(value) else repr(value)


def speedup(slow, fast):
    return bl_round(slow / fast, 1) if fast > 0 else 0.0


def report(gc_values, lengths, elapsed):
    print(f"  Mean GC:    {fmt(bl_round(sum(gc_values) / len(gc_values) * 100, 1))}%")
    print(f"  High GC:    {sum(1 for g in gc_values if g > 0.5)} reads")
    print(f"  Mean len:   {fmt(bl_round(sum(lengths) / len(lengths), 1))}")
    print(f"  Length range: {min(lengths)}-{max(lengths)}")
    print(f"  Time:       {fmt(bl_round(elapsed, 3))}s")


def print_table(rows):
    """Print records the way BioLang prints a table."""
    columns = list(rows[0])
    types = ["<str>" if isinstance(rows[0][c], str) else "<dbl>" for c in columns]
    cells = [[r[c] if isinstance(r[c], str) else fmt(r[c]) for c in columns] for r in rows]
    widths = [max(len(h), len(t), *(len(r[i]) for r in cells))
              for i, (h, t) in enumerate(zip(columns, types))]

    def line(values):
        return "|".join(f" {v:<{w}} " for v, w in zip(values, widths)).rstrip()

    print(f"Table: {len(rows)} rows x {len(columns)} cols")
    print(line(columns))
    print(line(types))
    print(" " + "+".join("-" * (w + 2) for w in widths)[1:-1])
    for row in cells:
        print(line(row))
    print()


def main():
    print("=" * 60)
    print("Day 21: Performance and Parallel Processing")
    print("=" * 60)
    print()

    reads = list(SeqIO.parse("data/sample.fastq", "fastq"))
    seqs = [str(r.seq) for r in reads]
    print(f"Loaded {len(reads)} reads")

    # --- Serial GC analysis ---
    print("\n-- Serial GC Analysis --\n")
    t0 = time.time()
    gc_values = [gc_content(s) for s in seqs]
    lengths = [len(s) for s in seqs]
    serial_time = time.time() - t0
    report(gc_values, lengths, serial_time)

    # --- Parallel GC analysis (ProcessPoolExecutor) ---
    print("\n-- Parallel GC Analysis --\n")
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=cpu_count()) as pool:
        gc_values_par = list(pool.map(analyze_read_gc, seqs, chunksize=1000))
    lengths_par = [len(s) for s in seqs]
    parallel_time = time.time() - t0
    report(gc_values_par, lengths_par, parallel_time)
    print(f"  Speedup:    {fmt(speedup(serial_time, parallel_time))}x")

    # --- Streaming GC analysis ---
    print("\n-- Streaming GC Analysis --\n")
    t0 = time.time()
    stream_gc_sum = 0.0
    stream_len_sum = 0
    stream_high = 0
    stream_count = 0
    stream_min = float("inf")
    stream_max = 0

    for record in SeqIO.parse("data/sample.fastq", "fastq"):
        seq = str(record.seq)
        gc = gc_content(seq)
        l = len(seq)
        stream_gc_sum += gc
        stream_len_sum += l
        if gc > 0.5:
            stream_high += 1
        if l < stream_min:
            stream_min = l
        if l > stream_max:
            stream_max = l
        stream_count += 1

    stream_time = time.time() - t0

    print(f"  Mean GC:    {fmt(bl_round(stream_gc_sum / stream_count * 100, 1))}%")
    print(f"  High GC:    {stream_high} reads")
    print(f"  Mean len:   {fmt(bl_round(stream_len_sum / stream_count, 1))}")
    print(f"  Length range: {stream_min}-{stream_max}")
    print(f"  Time:       {fmt(bl_round(stream_time, 3))}s")
    print("  Memory:     constant (one read at a time)")

    # --- K-mer counting on FASTA ---
    print("\n-- K-mer Counting (FASTA, k=6) --\n")
    fasta_seqs = [str(r.seq) for r in SeqIO.parse("data/sequences.fasta", "fasta")]
    print(f"Loaded {len(fasta_seqs)} sequences")

    print("\nSerial k-mer counting:")
    t0 = time.time()
    kmer_counts_serial = [count_kmers((s, 6)) for s in fasta_seqs]
    kmer_serial_time = time.time() - t0
    print(f"  Time: {fmt(bl_round(kmer_serial_time, 3))}s")
    print(f"  Total k-mers: {sum(kmer_counts_serial)}")

    print("\nParallel k-mer counting:")
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=cpu_count()) as pool:
        kmer_counts_par = list(pool.map(count_kmers, [(s, 6) for s in fasta_seqs], chunksize=500))
    kmer_par_time = time.time() - t0
    print(f"  Time: {fmt(bl_round(kmer_par_time, 3))}s")
    print(f"  Total k-mers: {sum(kmer_counts_par)}")
    print(f"  Speedup: {fmt(speedup(kmer_serial_time, kmer_par_time))}x")

    # --- Summary ---
    print("\n" + "=" * 60)
    print("Summary")
    print("=" * 60)
    print()
    results = [
        {"approach": "Serial", "gc_time": bl_round(serial_time, 3),
         "kmer_time": bl_round(kmer_serial_time, 3)},
        {"approach": "Parallel", "gc_time": bl_round(parallel_time, 3),
         "kmer_time": bl_round(kmer_par_time, 3)},
        {"approach": "Streaming", "gc_time": bl_round(stream_time, 3), "kmer_time": 0.0},
    ]
    print_table(results)
    os.makedirs("results", exist_ok=True)
    with open("results/benchmark_results.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)
    print("Saved results/benchmark_results.csv")
    print()
    print("=" * 60)
    print("Day 21 complete!")
    print("=" * 60)


if __name__ == "__main__":
    main()
