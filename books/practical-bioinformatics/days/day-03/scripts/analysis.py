#!/usr/bin/env python3
"""Day 3: Biology Crash Course for Developers — Python equivalent.

Uses Biopython for sequence operations.
Install: pip install biopython
"""

from Bio.Seq import Seq
from Bio.Data.CodonTable import standard_dna_table
from collections import Counter


def tf(value):
    """BioLang writes booleans as true/false."""
    return str(value).lower()

print("=" * 60)
print("Day 3: Biology Crash Course for Developers")
print("=" * 60)

# ── Section 1: DNA — The Source Code ─────────────────────────

print()
print("--- DNA: The Source Code ---")

coding = Seq("ATGCGATCG")
comp = coding.complement()
rc = coding.reverse_complement()
print(f"Coding:     5'-DNA({coding})-3'")
print(f"Complement: 3'-DNA({comp})-5'")
print(f"RevComp:    5'-DNA({rc})-3'")

# ── Section 2: The Central Dogma ─────────────────────────────

print()
print("--- The Central Dogma: DNA -> RNA -> Protein ---")

seq = Seq("ATGGCTAACTGA")
rna = seq.transcribe()
protein = seq.translate(to_stop=True)
print(f"DNA:     DNA({seq})")
print(f"RNA:     RNA({rna})")
print(f"Protein: Protein({protein})")
print("M = Methionine (start), A = Alanine, N = Asparagine")

# ── Section 3: Codon Usage ───────────────────────────────────

print()
print("--- Codon Usage ---")

gene = "ATGGCTGCTTCTGATTGA"
codons = [gene[i:i+3] for i in range(0, len(gene), 3)]
usage = Counter(codons)
print(f"Sequence: DNA({gene})")
print(f"Usage:    {{{", ".join(f"{c}: {n}" for c, n in sorted(usage.items()))}}}")

# ── Section 4: Mutations ────────────────────────────────────

print()
print("--- Mutations: Bugs in the Code ---")

normal = Seq("ATGGCTAACTGA")
mutant = Seq("ATGGCTGACTGA")  # A->G at position 7

normal_protein = normal.translate(to_stop=True)
mutant_protein = mutant.translate(to_stop=True)

print(f"Normal DNA:     DNA({normal})")
print(f"Mutant DNA:     DNA({mutant})")
print(f"Normal protein: Protein({normal_protein})")
print(f"Mutant protein: Protein({mutant_protein})")
print(f"Changed:        {tf(normal_protein != mutant_protein)}")
print("One base change (A->G) changed Asparagine (N) to Aspartate (D)")

# ── Section 5: Wobble Position Experiment ────────────────────

print()
print("--- Wobble Position Experiment ---")
print("Mutating each position of codon GCT (Alanine):")

original = Seq("ATGGCTTGA")
mut_pos1 = Seq("ATGTCTTGA")  # G->T at codon position 1
mut_pos2 = Seq("ATGGATTGA")  # C->A at codon position 2
mut_pos3 = Seq("ATGGCATGA")  # T->A at codon position 3

print(f"Original (GCT): Protein({original.translate(to_stop=True)})")
print(f"Pos1 mut (TCT): Protein({mut_pos1.translate(to_stop=True)})")
print(f"Pos2 mut (GAT): Protein({mut_pos2.translate(to_stop=True)})")
print(f"Pos3 mut (GCA): Protein({mut_pos3.translate(to_stop=True)})")
print("Position 3 (wobble) is most tolerant — GCA still encodes Alanine")

# ── Section 6: Genomic Intervals ────────────────────────────

print()
print("--- Genomic Intervals ---")

# Python has no built-in interval type; we use tuples or dataclasses
brca1 = ("chr17", 43044295, 43125483)
tp53 = ("chr17", 7668402, 7687550)

# BioLang shows an interval's strand after it; (.) means none
print(f"BRCA1: {brca1[0]}:{brca1[1]}-{brca1[2]}(.)")
print(f"TP53:  {tp53[0]}:{tp53[1]}-{tp53[2]}(.)")
print(f"Same chromosome: {tf(brca1[0] == tp53[0])}")

egfr = ("chr7", 55019017, 55211628)
braf = ("chr7", 140719327, 140924929)

same_chrom = egfr[0] == braf[0]
overlaps = same_chrom and egfr[1] < braf[2] and braf[1] < egfr[2]

print(f"EGFR: {egfr[0]}:{egfr[1]}-{egfr[2]}(.)")
print(f"BRAF: {braf[0]}:{braf[1]}-{braf[2]}(.)")
print(f"Same chromosome: {tf(same_chrom)}")
print(f"Overlap: {tf(overlaps)}")

# ── Section 7: TP53 — The Guardian ──────────────────────────

print()
print("--- TP53: The Guardian of the Genome ---")

normal_tp53 = Seq("ATGGAGGAGCCGCAGTCAGATCCTAGC")
tp53_protein = normal_tp53.translate(to_stop=True)
gc = (normal_tp53.count("G") + normal_tp53.count("C")) / len(normal_tp53)
print(f"TP53 coding start: DNA({normal_tp53})")
print(f"Protein begins:    Protein({tp53_protein})")
print(f"GC content:        {gc}")
print("TP53 is mutated in >50% of all human cancers")

# ── Section 8: Exercise 1 — Hand Translation ────────────────

print()
print("--- Exercise 1: Hand Translation ---")

ex1 = Seq("ATGAAAGCTTGA")
print(f"Sequence: DNA({ex1})")
print(f"Codons:   ATG | AAA | GCT | TGA")
print(f"Expected: M     K     A    Stop")
print(f"Result:   Protein({ex1.translate(to_stop=True)})")

print()
print("=" * 60)
print("Day 3 complete!")
print("=" * 60)
