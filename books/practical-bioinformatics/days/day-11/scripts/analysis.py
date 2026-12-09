# Day 11: Sequence Comparison — Python equivalent
# Uses Biopython for sequence operations
# Prints the same lines as analysis.bl, so sequences are shown as DNA(...)

from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction
from collections import Counter


def show_list(items):
    """A list written as BioLang prints it: [a, b], no quotes."""
    return "[" + ", ".join(str(i) for i in items) + "]"


def kmers(seq, k):
    return [seq[i:i + k] for i in range(len(seq) - k + 1)]


# ── Base Composition ──────────────────────────────────────────

print("=== Base Composition Analysis ===")

seqs = [
    {"name": "E. coli",  "seq": "GCGCATCGATCGATCGCG"},
    {"name": "Human",    "seq": "ATATCGATCGATATATAT"},
    {"name": "Thermus",  "seq": "GCGCGCGCGCGCGCGCGC"},
]

for s in seqs:
    seq = Seq(s["seq"])
    gc = round(gc_fraction(seq) * 100, 1)
    counts = {base: s["seq"].count(base) for base in "ATGC"}
    print(f"{s['name']}: GC={gc}%, A={counts['A']}, T={counts['T']}, G={counts['G']}, C={counts['C']}")

print()

# ── K-mer Analysis ────────────────────────────────────────────

print("=== K-mer Analysis ===")

seq_str = "ATCGATCGATCG"
k = 3
kmers_list = kmers(seq_str, k)
print(f"Sequence: DNA({seq_str})")
print(f"3-mers: {show_list(kmers_list)}")
print()

# Canonical k-mers, as BioLang's kmer_count() counts them: a k-mer and its
# reverse complement are one stretch of double-stranded DNA, counted together
# under whichever of the two sorts first
canonical = [min(km, str(Seq(km).reverse_complement())) for km in kmers_list]
freq = sorted(Counter(canonical).items(), key=lambda kv: (-kv[1], kv[0]))
print("3-mer frequencies: Table: %d rows x 2 cols" % len(freq))
print(" kmer  | count")
print(" <str> | <int>")
print(" ------+------")
for kmer, count in freq:
    print(f" {kmer:<5} | {count}")
print()
print()

# ── K-mer Similarity (Jaccard) ────────────────────────────────

print("=== K-mer Similarity (Jaccard) ===")

seq1 = "ATCGATCGATCGATCG"
seq2 = "ATCGATCGTTTTGATCG"
k = 5

k1 = set(kmers(seq1, k))
k2 = set(kmers(seq2, k))

shared = k1 & k2
total = k1 | k2
jaccard = len(shared) / len(total)

print(f"Seq1: DNA({seq1})")
print(f"Seq2: DNA({seq2})")
print(f"Shared 5-mers: {len(shared)}")
print(f"Total unique 5-mers: {len(total)}")
print(f"K-mer similarity: {round(jaccard * 100, 1)}%")
print()

# ── Motif Finding ─────────────────────────────────────────────

print("=== Motif Finding ===")


def find_motif(seq, motif):
    """0-based start of every match, overlapping ones included."""
    positions = []
    start = 0
    while True:
        pos = seq.find(motif, start)
        if pos == -1:
            return positions
        positions.append(pos)
        start = pos + 1


motif_seq = "ATGATCGATGATCGATGATCG"
print(f"Sequence: DNA({motif_seq})")
print(f"ATG positions: {find_motif(motif_seq, 'ATG')}")

re_seq = "ATCGGAATTCGATCGGGATCCATCG"
print(f"Restriction site sequence: DNA({re_seq})")
print(f"EcoRI sites: {find_motif(re_seq, 'GAATTC')}")
print(f"BamHI sites: {find_motif(re_seq, 'GGATCC')}")
print()

# ── Reverse Complement ────────────────────────────────────────

print("=== Reverse Complement ===")

forward = Seq("ATGCGATCGATCG")
revcomp = forward.reverse_complement()
print(f"Forward:  5'-DNA({forward})-3'")
print(f"RevComp:  5'-DNA({revcomp})-3'")

strand_seq = Seq("ATCGGAATTCGATCG")
motif = "GAATTC"
fwd_hits = find_motif(str(strand_seq), motif)
rev_hits = find_motif(str(strand_seq.reverse_complement()), motif)
print(f"Forward strand GAATTC hits: {fwd_hits}")
print(f"Reverse strand GAATTC hits: {rev_hits}")
print()

# ── Codon Usage ───────────────────────────────────────────────

print("=== Codon Usage ===")


def codon_usage(seq_str):
    """Codon counts, listed alphabetically as BioLang's codon_usage() lists them."""
    codons = Counter(seq_str[i:i + 3] for i in range(0, len(seq_str) - 2, 3))
    return "{" + ", ".join(f"{c}: {n}" for c, n in sorted(codons.items())) + "}"


human_gene = "ATGGCTGCTTCTGATAAATGA"
ecoli_gene = "ATGGCAGCGAGCGATAAATGA"
print(f"Human codons: {codon_usage(human_gene)}")
print(f"E. coli codons: {codon_usage(ecoli_gene)}")
print()

# ── Pairwise Similarity ───────────────────────────────────────

print("=== Pairwise Similarity Matrix ===")

sequences = [
    {"name": "seq1", "seq": "ATCGATCGATCGATCG"},
    {"name": "seq2", "seq": "ATCGATCGTTTTGATCG"},
    {"name": "seq3", "seq": "GCGCGCGCGCGCGCGC"},
]

k = 5
rows = []
for s1 in sequences:
    for s2 in sequences:
        k1 = set(kmers(s1["seq"], k))
        k2 = set(kmers(s2["seq"], k))
        shared = len(k1 & k2)
        total = len(k1 | k2)
        sim = round(shared / total, 3) if total > 0 else 0.0
        rows.append((s1["name"], s2["name"], sim))

# Printed as BioLang prints a table
print(f"Table: {len(rows)} rows x 3 cols")
print(" seq1  | seq2  | similarity")
print(" <str> | <str> | <dbl>")
print(" ------+-------+-----------")
for a, b, sim in rows:
    print(f" {a:<5} | {b:<5} | {sim}")
print()
print()

# ── Dotplot ───────────────────────────────────────────────────

print("=== Dotplot ===")


def dotplot_matches(s1, s2, window=3, threshold=3):
    """(i, j) for every window of s1 and s2 that agree in >= threshold bases."""
    return [(i, j)
            for i in range(len(s1) - window + 1)
            for j in range(len(s2) - window + 1)
            if sum(a == b for a, b in zip(s1[i:i + window], s2[j:j + window])) >= threshold]


dot_seq1 = "ATCGATCGATCG"
dot_seq2 = "ATCGTTGATCG"
window = 3
matches = dotplot_matches(dot_seq1, dot_seq2, window)

# Text dotplot: one row per window of seq2, one column per window of seq1
cols = len(dot_seq1) - window + 1
grid = [["·"] * cols for _ in range(len(dot_seq2) - window + 1)]
for i, j in matches:
    grid[j][i] = "●"
print("  Dotplot")
print(f"  seq1: {len(dot_seq1)} bp  seq2: {len(dot_seq2)} bp  window={window}")
for row in grid:
    print("  " + "".join(row))

# The same plot as SVG, one dot per match
cell = 20
svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{cols * cell}" '
       f'height="{len(grid) * cell}">']
svg += [f'<circle cx="{i * cell + cell / 2}" cy="{j * cell + cell / 2}" r="{cell / 3}"/>'
        for i, j in matches]
svg.append("</svg>")
with open("dotplot.svg", "w") as fh:
    fh.write("\n".join(svg) + "\n")
print("Dotplot also written to dotplot.svg")

print()
print("=== Analysis Complete ===")
