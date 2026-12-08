# Day 17: Protein Analysis

| | |
|---|---|
| **Difficulty** | Intermediate |
| **Biology knowledge** | Intermediate (amino acids, protein structure, domains) |
| **Coding knowledge** | Intermediate (records, pipes, lambda functions, maps) |
| **Time** | ~3 hours |
| **Prerequisites** | Days 1-16 completed, BioLang installed (see Appendix A) |
| **Data needed** | None (all examples use API calls or inline sequences) |
| **Requirements** | Internet connection for API sections (UniProt, PDB, Ensembl) |

## What You'll Learn

- How to work with protein sequences and understand amino acid properties
- How to query UniProt for protein information, features, domains, and GO terms
- How to access 3D structure data from the PDB
- How to analyze amino acid composition and k-mer profiles
- How to compare orthologs across species and assess mutation impact

---

## The Problem

You found a missense mutation in EGFR. Does it affect the protein? Is it in a critical domain? What does the structure look like? Protein analysis connects genetic variants to functional consequences. DNA tells you *what changed*; protein analysis tells you *why it matters*.

Every gene encodes a protein (or several), and the protein is what actually does the work in the cell. A single amino acid change can destroy enzyme activity, disrupt a binding interface, or destabilize the entire fold. To understand the impact of a variant, you need to know the protein: its domains, its structure, its function, and the properties of the amino acids involved.

---

## Protein Sequence Basics

Proteins are chains of amino acids. Where DNA uses a 4-letter alphabet (A, T, G, C), proteins use a 20-letter alphabet. Each amino acid has distinct chemical properties that determine how the protein folds and functions.

```
Amino Acid Properties
=====================

Hydrophobic: A, V, L, I, M, F, W, P    (pack in the protein interior)
Polar:       S, T, N, Q, Y, C          (surface, form hydrogen bonds)
Positive:    K, R, H                    (basic, often bind DNA/RNA)
Negative:    D, E                       (acidic, often in catalytic sites)
Special:     G (flexible), P (rigid)
```

Protein structure has four levels:

```
Levels of Protein Structure
============================

Primary    →  Amino acid sequence (MEEPQSD...)
Secondary  →  Local folding: alpha helices, beta sheets
Tertiary   →  Complete 3D fold of one chain
Quaternary →  Multiple chains assembled together
```

Each level builds on the previous one. The primary sequence determines everything else --- change one amino acid, and the entire fold can be disrupted.

BioLang has a native protein literal type, just like DNA and RNA:

```bio
let p53 = protein"MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPRMPEAAPPVAPAPAAPTPAAPAPAPSWPLSSSVPSQKTYPQGLNGTVNLPGRNSFEV"
println(f"Length: {len(p53)} amino acids")
println(f"Type: {type(p53)}")
```

Expected output:

```
Length: 121 amino acids
Type: Protein
```

The `protein"..."` literal validates that every character is a valid amino acid code. Just as `dna"ATCG"` ensures valid nucleotides, `protein"MEEP..."` ensures valid residues.

---

## UniProt: The Protein Knowledge Base

UniProt is the single most important protein database. It assigns each protein a stable accession number (like P04637 for human TP53) and aggregates information from hundreds of sources: sequence, function, domains, GO annotations, disease associations, post-translational modifications, and cross-references to every other major database.

### Looking Up a Protein

```bio
# requires: internet connection

# Look up a protein by accession
let entry = uniprot_entry("P04637")  # TP53
println(f"Protein: {entry.name}")
println(f"Gene: {entry.gene_names}")
println(f"Organism: {entry.organism}")
println(f"Length: {entry.sequence_length} aa")
println(f"Function: {substr(entry.function, 0, 80)}...")
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output:

```
Protein: Cellular tumor antigen p53
Gene: [TP53]
Organism: Homo sapiens
Length: 393 aa
Function: Multifunctional transcription factor that induces cell cycle arrest, DNA repair ...
```

The `uniprot_entry()` function returns a record with fields: `accession`, `name`, `organism`, `sequence_length`, `gene_names` (a list), and `function`.

### Getting the Protein Sequence

```bio
# requires: internet connection

# uniprot_fasta() returns FASTA text: a ">" header line, then the sequence
fn fasta_sequence(fasta) {
    lines(fasta) |> filter(|l| !starts_with(l, ">")) |> join("")
}

let fasta = uniprot_fasta("P04637")
let tp53_seq = fasta_sequence(fasta)
println(f"Header: {first(lines(fasta))}")
println(f"First 60 residues: {substr(tp53_seq, 0, 60)}")
println(f"Full length: {len(tp53_seq)} aa")
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output:

```
Header: >sp|P04637|P53_HUMAN Cellular tumor antigen p53 OS=Homo sapiens OX=9606 GN=TP53 PE=1 SV=4
First 60 residues: MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP
Full length: 393 aa
```

The `uniprot_fasta()` function returns the entry as FASTA text: a header line starting with `>`, then the sequence wrapped over several lines. `fasta_sequence()` drops the header and joins the rest into one string of amino acids.

### Searching UniProt

```bio
# requires: internet connection

# Search UniProt for human kinases in the reviewed (SwissProt) database
# The second argument is how many entries to return (10 if left out)
let results = uniprot_search("kinase AND organism_id:9606 AND reviewed:true", 5)
println(f"Entries returned: {len(results)}")
for e in results {
    println(f"  {e.accession}: {e.name}")
}
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output (the ranking changes as UniProt grows):

```
Entries returned: 5
  P24941: Cyclin-dependent kinase 2
  Q00535: Cyclin-dependent kinase 5
  P50613: Cyclin-dependent kinase 7
  P48730: Casein kinase I isoform delta
  Q9HBH9: MAP kinase-interacting serine/threonine-protein kinase 2
```

Each result is the same kind of record `uniprot_entry()` returns.

---

## Protein Features and Domains

Proteins are not uniform chains --- they contain distinct regions (domains) that perform specific functions. A kinase domain phosphorylates substrates. A DNA-binding domain recognizes specific sequences. A transmembrane domain anchors the protein in the membrane.

UniProt annotates these features with precise locations. The `uniprot_features()` function returns a list of records, each with `type`, `description`, and `location` fields.

```bio
# requires: internet connection

let features = uniprot_features("P04637")
println(f"Total features: {len(features)}")

# Count by type
let types = features |> map(|f| f.type) |> frequencies()
println(f"Feature types: {types}")

# Functional regions: the DNA-binding domain and the short sequence motifs
let regions = features |> filter(|f| f.type == "DNA binding" || f.type == "Motif")
println("\nFunctional regions:")
for r in regions {
    let label = if r.description == "" { r.type } else { r.description }
    println(f"  {label} ({r.location})")
}

# Binding sites are single residues; look each one up in the sequence
let tp53_seq = lines(uniprot_fasta("P04637")) |> filter(|l| !starts_with(l, ">")) |> join("")
let binding = features |> filter(|f| f.type == "Binding site")
println(f"\nBinding sites: {len(binding)}")
for b in binding {
    let pos = int(first(split(b.location, "..")))
    println(f"  {substr(tp53_seq, pos - 1, 1)}{pos}")
}
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output (UniProt's annotation grows, so the counts drift):

```
Total features: 1520
Feature types: {Alternative sequence: 6, Beta strand: 18, Binding site: 4, Chain: 1, Compositional bias: 3, Cross-link: 6, DNA binding: 1, Helix: 17, Modified residue: 30, Motif: 5, Mutagenesis: 38, Natural variant: 1363, Region: 20, Site: 1, Turn: 7}

Functional regions:
  DNA binding (102..292)
  TADI (17..25)
  TADII (48..56)
  Bipartite nuclear localization signal (305..321)
  Nuclear export signal (339..350)
  [KR]-[STA]-K motif (370..372)

Binding sites: 4
  C176
  H179
  C238
  C242
```

Most of TP53's features are natural variants, one per known sequence change. A location is a `start..end` string in 1-based protein coordinates. The four binding sites are the cysteines and histidine that hold the zinc ion the DNA-binding domain needs to fold.

### Why Features Matter for Variant Interpretation

When you find a missense mutation, the first question is: *where in the protein is it?* A mutation in a flexible loop might be tolerated. A mutation in the DNA-binding domain that disrupts a zinc-coordinating residue is almost certainly pathogenic. Features give you this context.

```bio
# requires: internet connection

# Check which annotated regions a mutation position falls in
let features = uniprot_features("P04637")
let regions = features |> filter(|f| f.type == "DNA binding" || f.type == "Motif")

# TP53 R248W is one of the most common cancer mutations
let mutation_pos = 248
println(f"Mutation at position {mutation_pos}")
for r in regions {
    let bounds = split(r.location, "..")
    let start = int(bounds[0])
    let stop = int(bounds[1])
    if mutation_pos >= start && mutation_pos <= stop {
        let label = if r.description == "" { r.type } else { r.description }
        println(f"  inside {label} ({r.location})")
    }
}
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output:

```
Mutation at position 248
  inside DNA binding (102..292)
```

Position 248 lies in the DNA-binding domain, and R248 is one of the residues that touches DNA directly: R248W is a hotspot mutation that breaks that contact.

---

## GO Terms for Protein Function

Gene Ontology (GO) terms classify what a protein does at three levels: Biological Process (what it participates in), Molecular Function (what biochemical activity it has), and Cellular Component (where in the cell it acts). You encountered GO briefly in Day 16. Here we focus on protein-level annotation.

```bio
# requires: internet connection

let go_terms = uniprot_go("P04637")
println(f"GO annotations: {len(go_terms)}")

# Group by aspect: P (biological process), F (molecular function),
# C (cellular component)
let bp = go_terms |> filter(|t| t.aspect == "P") |> len()
let mf = go_terms |> filter(|t| t.aspect == "F") |> len()
let cc = go_terms |> filter(|t| t.aspect == "C") |> len()
println(f"Biological Process: {bp}")
println(f"Molecular Function: {mf}")
println(f"Cellular Component: {cc}")

# Show some specific terms
let functions = go_terms |> filter(|t| t.aspect == "F")
println(f"\nMolecular functions:")
for f in functions |> take(5) {
    println(f"  {f.id}: {f.term}")
}
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output:

```
GO annotations: 116
Biological Process: 67
Molecular Function: 34
Cellular Component: 15

Molecular functions:
  GO:0071889: 14-3-3 protein binding
  GO:0036310: ATP-dependent DNA/DNA annealing activity
  GO:0003682: chromatin binding
  GO:0000987: cis-regulatory region sequence-specific DNA binding
  GO:0005507: copper ion binding
```

Each term is a record with `id`, `term` and `aspect`, where the aspect is the single letter UniProt uses: `P`, `F` or `C`.

GO terms tell you the functional context. If a protein has "kinase activity" (MF), participates in "signal transduction" (BP), and localizes to the "plasma membrane" (CC), you have a clear picture of a membrane-associated signaling kinase.

---

## PDB: 3D Protein Structures

The Protein Data Bank (PDB) contains experimentally determined 3D structures of proteins, solved by X-ray crystallography, cryo-EM, or NMR. Resolution matters: lower numbers mean sharper detail. A 1.5 Angstrom structure shows individual atoms; a 4.0 Angstrom structure shows overall shape but not side-chain detail.

```bio
# requires: internet connection

let structure = pdb_entry("1TUP")  # TP53 DNA-binding domain bound to DNA
println(f"Title: {structure.title}")
println(f"Resolution: {structure.resolution} angstrom")
println(f"Method: {structure.method}")
println(f"Release date: {substr(structure.release_date, 0, 10)}")
println(f"Organism: {structure.organism}")
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output:

```
Title: TUMOR SUPPRESSOR P53 COMPLEXED WITH DNA
Resolution: 2.2 angstrom
Method: X-RAY DIFFRACTION
Release date: 1995-07-11
Organism: Homo sapiens
```

`release_date` is a full timestamp (`1995-07-11T00:00:00.000+00:00`); the first ten characters are the date.

### Searching for Structures

```bio
# requires: internet connection

# Full-text search: returns the IDs of the top 25 matching entries
let p53_structures = pdb_search("TP53")
println(f"TP53 search hits returned: {len(p53_structures)}")
println(f"First 5 IDs: {p53_structures |> take(5)}")

# Look up a specific structure for more detail
let best = pdb_entry(first(p53_structures))
println(f"\nFirst hit: {best.id}")
println(f"  Title: {best.title}")
println(f"  Method: {best.method}")
println(f"  Resolution: {best.resolution}")
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output (new structures change the ranking):

```
TP53 search hits returned: 25
First 5 IDs: [9CKJ, 8SWJ, 8EOM, 8F0W, 6MXY]

First hit: 9CKJ
  Title: Co-crystal structure of 53BP1 tandem Tudor domains in complex with UNC9512
  Method: X-RAY DIFFRACTION
  Resolution: 2.25
```

`pdb_search()` returns at most 25 IDs, so it is a starting point, not a count of every TP53 structure. It is a full-text search, too: the first hit is a structure of 53BP1 (TP53-binding protein 1), not of p53 itself. Check a hit's title before you use it.

### Getting the Protein Sequence from PDB

```bio
# requires: internet connection

# 1TUP holds two DNA strands and the protein: list its entities
let entities = pdb_chains("1TUP")
for e in entities {
    println(f"Entity {e.entity_id}: {e.polymer_type}, chains {e.chains}")
}

# Take the sequence of the protein entity
let protein_entity = entities |> filter(|e| e.polymer_type == "Protein") |> first()
let seq = pdb_sequence("1TUP", protein_entity.entity_id)
println(f"Type: {type(seq)}")
println(f"Length: {len(seq)} residues")
println(f"Sequence: {substr(str(seq), 0, 50)}...")
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output:

```
Entity 1: DNA, chains [E]
Entity 2: DNA, chains [F]
Entity 3: Protein, chains [A, B, C]
Type: Protein
Length: 219 residues
Sequence: SSSVPSQKTYQGSYGFRLGFLHSGTAKSVTCTYSPALNKMFCQLAKTCPV...
```

The `pdb_sequence()` function takes a PDB ID and an entity number and returns the entity's sequence as the type it is: `Protein` for a protein chain, `DNA` for the DNA in a protein-DNA complex like this one. `pdb_chains()` lists the entities so you can pick the one you want. The 219 residues are human p53 residues 94-312, the DNA-binding domain.

---

## Amino Acid Composition Analysis

The amino acid composition of a protein tells you a lot about its character. Membrane proteins are enriched in hydrophobic residues. DNA-binding proteins are enriched in positively charged residues (K, R). Intrinsically disordered regions tend to be enriched in charged and polar residues and depleted in hydrophobic ones.

```bio
let seq = protein"MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDD"
let counts = chars(seq) |> frequencies()
println(f"Amino acid counts: {counts}")
```

Expected output:

```
Amino acid counts: {A: 1, D: 6, E: 5, F: 1, K: 1, L: 8, M: 3, N: 2, P: 8, Q: 3, S: 7, T: 1, V: 2, W: 1}
```

`chars()` splits a sequence into a list of one-letter strings, and `frequencies()` counts how often each one occurs. (`base_counts()` is meant for nucleotides: given a protein it reports A, C, G, T and N counts and a GC content, not the amino acids.)

### Classifying by Chemical Properties

```bio
let seq = protein"MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDD"

# Classify each amino acid by chemical property
fn classify_aa(aa) {
    match aa {
        "A" | "V" | "L" | "I" | "M" | "F" | "W" | "P" => "hydrophobic",
        "S" | "T" | "N" | "Q" | "Y" | "C" => "polar",
        "K" | "R" | "H" => "positive",
        "D" | "E" => "negative",
        _ => "other"
    }
}

# Count by property group
let residues = chars(seq)
let groups = residues |> map(|aa| classify_aa(aa)) |> frequencies()
println(f"Property distribution: {groups}")

# Calculate percentages
let total = len(residues)
for group in ["hydrophobic", "polar", "negative", "positive"] {
    let count = groups[group]
    let pct = round(count / total * 100, 1)
    println(f"  {group}: {count}/{total} ({pct}%)")
}
```

Expected output:

```
Property distribution: {hydrophobic: 24, negative: 11, polar: 13, positive: 1}
  hydrophobic: 24/49 (49.0%)
  polar: 13/49 (26.5%)
  negative: 11/49 (22.4%)
  positive: 1/49 (2.0%)
```

A high fraction of hydrophobic residues is expected in globular proteins (they form the core). The very low positive charge here reflects this fragment of TP53 being the transactivation domain, which is acidic (lots of D and E).

---

## K-mer Analysis of Proteins

Just as DNA k-mers reveal motifs and repeat patterns (Day 5), protein k-mers can identify sequence motifs and conserved patterns. Dipeptide and tripeptide frequencies are used in machine learning models that predict protein localization, solubility, and function.

```bio
# Protein k-mers reveal motifs and domain signatures
let seq = protein"MEEPQSDPSVEPPLSQETFSDLWKLL"
let trimers = kmers(seq, 3)
println(f"Protein 3-mers: {len(trimers)}")
println(f"First 5 trimers: {trimers |> take(5)}")

# Count dipeptides: tally the 2-mers, then sort by count
let pair_counts = kmers(seq, 2) |> frequencies()
let dipeptides = keys(pair_counts)
    |> map(|k| {dipeptide: k, count: pair_counts[k]})
    |> sort_by(|r| -r.count)
println(f"\nDistinct dipeptides: {len(dipeptides)}")
println(f"Dipeptide counts (top 5):")
println(dipeptides |> head(5) |> to_table())
```

Expected output:

```
Protein 3-mers: 24
First 5 trimers: [MEE, EEP, EPQ, PQS, QSD]

Distinct dipeptides: 23
Dipeptide counts (top 5):
Table: 5 rows x 2 cols
 dipeptide | count
 <str>     | <int>
 ----------+------
 EP        | 2
 SD        | 2
 DL        | 1
 DP        | 1
 EE        | 1
```

`kmers()` works on proteins as well as DNA. `kmer_count()` does not: it packs each k-mer into the 2-bit DNA alphabet, so it takes DNA, RNA or text made of nucleotides. For amino acids, count the k-mers with `frequencies()` as above. A 26-residue sequence has 25 dipeptides, and 23 of them are distinct: only EP and SD occur twice.

Certain dipeptides are over-represented in specific structural contexts. For example, "PP" is common in proline-rich regions that resist folding, while "LV" and "IL" clusters are typical of hydrophobic cores.

---

## Comparing Proteins Across Species

Orthologous proteins --- the same gene in different species --- reveal what evolution has preserved. Highly conserved positions are functionally critical. Variable positions are tolerant of change. Comparing orthologs is one of the most powerful ways to predict whether a mutation is damaging.

```bio
# requires: internet connection

# Compare TP53 across species
let accessions = ["P04637", "P02340", "P10360"]  # Human, Mouse, Chicken
let names = ["Human", "Mouse", "Chicken"]

let proteins = []
for i in range(0, len(accessions)) {
    let entry = uniprot_entry(accessions[i])
    proteins = proteins + [{
        species: names[i],
        accession: entry.accession,
        name: entry.name,
        organism: entry.organism,
        length: entry.sequence_length
    }]
}

let comparison = proteins |> to_table()
println("TP53 Orthologs:")
println(comparison)
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output:

```
TP53 Orthologs:
Table: 3 rows x 5 cols
 species | accession | name                       | organism      | length
 <str>   | <str>     | <str>                      | <str>         | <int>
 --------+-----------+----------------------------+---------------+-------
 Human   | P04637    | Cellular tumor antigen p53 | Homo sapiens  | 393
 Mouse   | P02340    | Cellular tumor antigen p53 | Mus musculus  | 390
 Chicken | P10360    | Cellular tumor antigen p53 | Gallus gallus | 367
```

The lengths differ slightly between species, but the core structure is conserved. The DNA-binding domain (roughly residues 100-290 in human) is the most highly conserved region, reflecting its critical function.

---

## Protein Mutation Impact

When you find a missense variant, the question is: does this amino acid change matter? The answer depends on several factors:

1. **Where** in the protein is the mutation? (domain, active site, surface?)
2. **What** property changed? (charge, size, hydrophobicity?)
3. **How conserved** is this position? (conserved = important)

### Assessing Property Changes

```bio
# Assess the impact of a point mutation
let normal = protein"MEEPQSDPSVEPPLSQE"
let mutant = protein"MEEPQSDPSVEPPLSRE"  # Q16R: glutamine → arginine

# Compare the changed residue
let normal_aa = substr(str(normal), 15, 1)
let mutant_aa = substr(str(mutant), 15, 1)
println(f"Position 16: {normal_aa} -> {mutant_aa}")

fn classify_aa(aa) {
    match aa {
        "A" | "V" | "L" | "I" | "M" | "F" | "W" | "P" => "hydrophobic",
        "S" | "T" | "N" | "Q" | "Y" | "C" => "polar",
        "K" | "R" | "H" => "positive",
        "D" | "E" => "negative",
        _ => "other"
    }
}

let normal_class = classify_aa(normal_aa)
let mutant_class = classify_aa(mutant_aa)
println(f"Property: {normal_class} -> {mutant_class}")

if normal_class != mutant_class {
    println("WARNING: Property change detected --- likely functional impact")
} else {
    println("Same property class --- may be tolerated")
}
```

Expected output:

```
Position 16: Q -> R
Property: polar -> positive
WARNING: Property change detected --- likely functional impact
```

A polar-to-positive change introduces a new charge. This is the kind of change most likely to disrupt protein function, especially if it occurs at a conserved position in a functional domain.

### Using Ensembl VEP for Variant Assessment

For real variant assessment, the Variant Effect Predictor (VEP) integrates multiple lines of evidence: conservation, structural data, and known disease associations.

```bio
# requires: internet connection

# Assess a known pathogenic EGFR mutation: L858R, written as HGVS
# on GRCh38 chromosome 7
let vep = ensembl_vep("7:g.55191822T>G") |> first()
println(f"Alleles: {vep.allele_string}")
println(f"Most severe consequence: {vep.most_severe_consequence}")

# One consequence per transcript; ENST00000275493 is the canonical EGFR one
let canonical = vep.transcript_consequences
    |> filter(|t| t.transcript_id == "ENST00000275493")
    |> first()
println(f"Gene: {canonical.gene_id}")
println(f"Consequences: {canonical.consequences}")
println(f"Impact: {canonical.impact}")
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output:

```
Alleles: T/G
Most severe consequence: missense_variant
Gene: ENSG00000146648
Consequences: [missense_variant]
Impact: MODERATE
```

`ensembl_vep()` takes one variant in HGVS notation and returns a list with one record per variant. Each record has `allele_string`, `most_severe_consequence` and `transcript_consequences`, one row per overlapping transcript with `gene_id`, `transcript_id`, `impact` and `consequences`. ENSG00000146648 is the Ensembl ID of EGFR.

---

## Complete Protein Analysis Pipeline

This pipeline brings together everything from this chapter: UniProt lookup, feature extraction, GO annotation, and PDB structure search. It produces a comprehensive report for any protein given its UniProt accession.

```bio
# Complete Protein Analysis Report
# requires: internet connection

fn fasta_sequence(fasta) {
    lines(fasta) |> filter(|l| !starts_with(l, ">")) |> join("")
}

fn classify_aa(aa) {
    match aa {
        "A" | "V" | "L" | "I" | "M" | "F" | "W" | "P" => "hydrophobic",
        "S" | "T" | "N" | "Q" | "Y" | "C" => "polar",
        "K" | "R" | "H" => "positive",
        "D" | "E" => "negative",
        _ => "other"
    }
}

fn protein_report(accession) {
    let divider = repeat("=", 50)
    println(f"\n{divider}")
    println(f"Protein Report: {accession}")
    println(f"{divider}\n")

    # Basic info
    let entry = uniprot_entry(accession)
    println(f"Name: {entry.name}")
    println(f"Gene: {entry.gene_names}")
    println(f"Organism: {entry.organism}")
    println(f"Length: {entry.sequence_length} aa")

    # Get sequence and analyze composition
    let residues = chars(fasta_sequence(uniprot_fasta(accession)))
    let total = len(residues)
    let groups = residues |> map(|aa| classify_aa(aa)) |> frequencies()
    println(f"\nComposition:")
    for group in ["hydrophobic", "polar", "negative", "positive"] {
        let count = groups[group]
        let pct = round(count / total * 100, 1)
        println(f"  {group}: {pct}%")
    }

    # Domains
    let features = uniprot_features(accession)
    let domains = features |> filter(|f| f.type == "Domain")
    println(f"\nDomains ({len(domains)}):")
    for d in domains {
        println(f"  {d.description}: {d.location}")
    }

    # GO terms
    let go = uniprot_go(accession)
    let bp = go |> filter(|t| t.aspect == "P") |> len()
    let mf = go |> filter(|t| t.aspect == "F") |> len()
    let cc = go |> filter(|t| t.aspect == "C") |> len()
    println(f"\nGO annotations: {len(go)} total")
    println(f"  Biological Process: {bp}")
    println(f"  Molecular Function: {mf}")
    println(f"  Cellular Component: {cc}")

    # PDB structures
    let structures = pdb_search(first(entry.gene_names))
    println(f"\nPDB search hits: {len(structures)}")
    if len(structures) > 0 {
        let top = pdb_entry(first(structures))
        println(f"  Top hit: {top.id} - {top.method}, {top.resolution} angstrom")
    }
}

# Generate reports for key cancer proteins
let targets = ["P04637", "P00533", "P01116"]  # TP53, EGFR, KRAS
for acc in targets {
    protein_report(acc)
}
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output:

```
==================================================
Protein Report: P04637
==================================================

Name: Cellular tumor antigen p53
Gene: [TP53]
Organism: Homo sapiens
Length: 393 aa

Composition:
  hydrophobic: 39.2%
  polar: 27.5%
  negative: 12.7%
  positive: 14.8%

Domains (0):

GO annotations: 116 total
  Biological Process: 67
  Molecular Function: 34
  Cellular Component: 15

PDB search hits: 25
  Top hit: 9CKJ - X-RAY DIFFRACTION, 2.25 angstrom

==================================================
Protein Report: P00533
==================================================

Name: Epidermal growth factor receptor
Gene: [EGFR]
Organism: Homo sapiens
Length: 1210 aa

Composition:
  hydrophobic: 38.9%
  polar: 29.7%
  negative: 11.4%
  positive: 13.0%

Domains (1):
  Protein kinase: 712..979

GO annotations: 85 total
  Biological Process: 41
  Molecular Function: 18
  Cellular Component: 26

PDB search hits: 25
  Top hit: 2XKN - X-RAY DIFFRACTION, 1.4 angstrom

==================================================
Protein Report: P01116
==================================================

Name: GTPase KRas
Gene: [KRAS]
Organism: Homo sapiens
Length: 189 aa

Composition:
  hydrophobic: 36.0%
  polar: 26.5%
  negative: 15.3%
  positive: 16.4%

Domains (0):

GO annotations: 41 total
  Biological Process: 20
  Molecular Function: 8
  Cellular Component: 13

PDB search hits: 25
  Top hit: 6N65 - X-RAY DIFFRACTION, 1.6 angstrom
```

UniProt annotates TP53's functional parts as a DNA-binding region, motifs and regions rather than as `Domain` features, so its domain count is 0. Of the three, only EGFR has a `Domain` feature, its kinase domain. The "top hit" is simply the first full-text search result, which is not always a structure of the protein itself: check its title before relying on it.

---

## Exercises

1. **Insulin deep dive.** Look up insulin (P01308) in UniProt and list its domains, features, and GO terms. How many PDB structures exist for it?

2. **Composition comparison.** Get the amino acid sequences for a membrane protein (e.g., EGFR, P00533) and a nuclear protein (e.g., TP53, P04637). Compare their hydrophobic/polar/charged ratios. Which has more hydrophobic residues, and why?

3. **Structure search.** Find all PDB structures for EGFR using `pdb_search()`. Pick the first result and look up its resolution and method. How does cryo-EM resolution compare to X-ray crystallography?

4. **K-mer motifs.** Use `kmers()` and `frequencies()` to analyze protein 3-mers in the first 100 residues of TP53 (get the sequence with `uniprot_fasta("P04637")` and `fasta_sequence()`). Are there any repeated tripeptides?

5. **Ortholog comparison.** Build a protein comparison table for BRCA1 across three species: human (P38398), mouse (P48754), and chicken (F1NLG5). Compare their lengths and domain counts.

---

## Key Takeaways

- **UniProt is the primary protein knowledge base** --- accession numbers are stable identifiers that never change, even as annotation improves.
- **Protein features map function to sequence** --- domains, binding sites, and active sites explain what each region of the protein does.
- **GO terms classify function at three levels** --- biological process, molecular function, and cellular component give complementary views.
- **PDB structures show the 3D shape** --- resolution matters; lower numbers mean more reliable atomic detail.
- **Amino acid properties determine protein behavior** --- hydrophobicity, charge, and size all affect folding, binding, and catalysis.
- **Mutations in critical domains have the highest impact** --- a change in an active site or binding interface is far more damaging than one in a flexible loop.

---

## What's Next

Tomorrow: **Day 18 --- Genomic Coordinates and Intervals.** BED operations, overlap queries, coordinate systems (0-based vs 1-based), and the interval arithmetic that underlies every genome browser and variant annotation tool.
