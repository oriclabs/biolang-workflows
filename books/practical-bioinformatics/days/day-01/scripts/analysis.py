"""Day 1: What Is Bioinformatics? — Python (Biopython) equivalent.

Prints the same lines as analysis.bl, so sequences are shown the way
BioLang shows them: DNA(...), RNA(...), Protein(...).
"""

from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction
import re


def base_counts(seq):
    """Base counts, GC fraction and length, keyed like BioLang's base_counts()."""
    s = str(seq).upper()
    return {"A": s.count("A"), "C": s.count("C"), "G": s.count("G"),
            "GC": gc_fraction(seq), "N": s.count("N"), "T": s.count("T"),
            "total": len(s)}


def show(record):
    return "{" + ", ".join(f"{k}: {v}" for k, v in record.items()) + "}"


# 1. Sequence basics
seq = Seq("ATGCGATCGATCGATCG")
print(f"Sequence: DNA({seq})")
print(f"Length: {len(seq)} bases")
print("Type: DNA")  # a Biopython Seq does not record whether it is DNA, RNA or protein

# 2. Central dogma
gene = Seq("ATGAAACCCGGGTTTTAA")
print(f"DNA:     DNA({gene})")
mrna = gene.transcribe()
print(f"RNA:     RNA({mrna})")
protein = gene.translate(to_stop=True)
print(f"Protein: Protein({protein})")

# 3. Base composition
fragment = Seq("ATGCGATCGATCGAATTCGATCG")
print(f"Base composition: {show(base_counts(fragment))}")
gc = gc_fraction(fragment)
print(f"GC content: {gc}")

# 4. Motif search (restriction site); re positions are 0-based, like BioLang's
target = "ATCGATCGAATTCGATCGATCG"
motif = "GAATTC"
positions = [m.start() for m in re.finditer(f"(?={motif})", target)]
print(f"EcoRI sites: {positions}")

# 5. Complement and reverse complement
seq2 = Seq("ATGCGATCGATCG")
comp = seq2.complement()
revcomp = comp.reverse_complement()
rna = revcomp.transcribe()
print(f"Piped result: RNA({rna})")

# 6. Exercises
print(f"Ex2: Protein({Seq('ATGGATCCCTAA').translate(to_stop=True)})")
print(f"Ex3: {show(base_counts(Seq('AAAAATTTTTCCCCCGGGGG')))}")
ex4 = [m.start() for m in re.finditer("(?=ATG)", "ATGATGATGATG")]
print(f"Ex4: {ex4}")
