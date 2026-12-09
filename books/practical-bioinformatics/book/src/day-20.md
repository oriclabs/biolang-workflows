# Day 20: Multi-Species Comparison

| | |
|---|---|
| **Difficulty** | Intermediate |
| **Biology knowledge** | Intermediate (orthologs, conservation, phylogenetics, k-mers) |
| **Coding knowledge** | Intermediate (API calls, records, pipes, nested loops, try/catch) |
| **Time** | ~3 hours |
| **Prerequisites** | Days 1-19 completed, BioLang installed (see Appendix A) |
| **Data needed** | None (API-based); internet connection required |

## What You'll Learn

- How to fetch ortholog sequences across species using the Ensembl API
- How to compare sequence properties (length, GC content) across species
- How to compute alignment-free similarity using k-mer Jaccard distance
- How to create dotplots for visual sequence comparison
- How to analyze amino acid composition across orthologs
- How to build comprehensive cross-species comparison tables
- How to visualize phylogenetic relationships from Newick strings
- How to export ortholog sequences for external alignment tools

---

## The Problem

Is your gene conserved across species? If BRCA1 exists in mouse, chicken, and frog with similar sequence, it must be important. Conservation reveals function. Genes that are preserved across hundreds of millions of years of evolution are almost certainly essential --- random drift would have destroyed them otherwise.

Comparative genomics answers a simple question: which parts of a genome matter? If a sequence is the same in human, mouse, chicken, and frog --- species whose last common ancestor lived some 350 million years ago --- then natural selection has been actively preserving it. That conservation signal is one of the strongest indicators of biological function.

Today we compare genes and proteins across the tree of life using the Ensembl API, alignment-free similarity metrics, and BioLang's visualization tools. This is the last day of Week 3, and it brings together API access (Day 15), sequence analysis (Days 2-4), and visualization (Day 19) into a single comparative genomics workflow.

---

## Fetching Orthologs via Ensembl

The Ensembl database maintains curated ortholog mappings across hundreds of species. We can query it to retrieve gene and protein sequences for any gene symbol in any species.

### Setting Up Species

```bio
# requires: internet connection
let species = [
    {name: "Human", id: "homo_sapiens"},
    {name: "Mouse", id: "mus_musculus"},
    {name: "Chicken", id: "gallus_gallus"},
    {name: "Frog", id: "xenopus_tropicalis"},
]

println("Fetching BRCA1 orthologs across " + str(len(species)) + " species...")
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output:

```
Fetching BRCA1 orthologs across 4 species...
```

### Retrieving Gene and Sequence Data

For each species, we look up the gene by symbol, then fetch both the protein and CDS sequences. Not every gene exists in every species, so we wrap each lookup in `try/catch`.

```bio
# requires: internet connection
let results = []
for sp in species {
    try {
        let gene = ensembl_symbol(sp.id, "BRCA1")
        let protein = ensembl_sequence(gene.canonical_transcript, "protein")
        let cds = ensembl_sequence(gene.canonical_transcript, "cds")
        # ensembl_sequence() returns the letters as text; dna() makes them a DNA value
        let cds_seq = dna(cds.seq)
        results = results + [{
            species: sp.name,
            gene_id: gene.id,
            protein_len: len(protein.seq),
            protein_seq: protein.seq,
            cds_len: len(cds_seq),
            cds_seq: cds_seq,
            gc: round(gc_content(cds_seq) * 100, 1)
        }]
        println("  " + sp.name + ": " + gene.id + " (" + str(len(protein.seq)) + " aa)")
    } catch e {
        println("  " + sp.name + ": not found (" + str(e) + ")")
    }
}

# Leave the long sequences out of the printed table
let comparison = results |> map(|r| {
    species: r.species, gene_id: r.gene_id, protein_len: r.protein_len,
    cds_len: r.cds_len, gc: r.gc
}) |> to_table()
println(comparison)
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output:

```
  Human: ENSG00000012048 (1863 aa)
  Mouse: ENSMUSG00000017146 (1812 aa)
  Chicken: ENSGALG00010024722 (1725 aa)
  Frog: ENSXETG00000024564 (1655 aa)
Table: 4 rows x 5 cols
 species | gene_id            | protein_len | cds_len | gc
 <str>   | <str>              | <int>       | <int>   | <dbl>
 --------+--------------------+-------------+---------+------
 Human   | ENSG00000012048    | 1863        | 5592    | 41.2
 Mouse   | ENSMUSG00000017146 | 1812        | 5439    | 46.7
 Chicken | ENSGALG00010024722 | 1725        | 5178    | 41.0
 Frog    | ENSXETG00000024564 | 1655        | 4968    | 42.9
```

The `ensembl_symbol()` function takes a species identifier and gene symbol and returns a record with the Ensembl gene `id`, the species' own `symbol` and the gene's `canonical_transcript`, among other fields. The lookup ignores case, so `"BRCA1"` finds mouse `Brca1` and frog `brca1`. The `ensembl_sequence()` function takes a transcript ID and a type --- `"protein"`, `"cds"` (the coding sequence, start to stop codon) or `"cdna"` (the whole transcript, untranslated regions included) --- and returns a record whose `seq` field holds the letters as text.

Notice the protein lengths: human BRCA1 is 1863 amino acids, mouse is 1812, chicken is 1725, and frog is 1655. The gene is clearly present in all four species, and it gets shorter the further a species is from human.

Ensembl has no BRCA1 ortholog for zebrafish, a common model fish, so the frog stands in as the most distant species. That is worth checking before you plan a comparison: not every gene has an annotated ortholog in every genome.

---

## Sequence Property Comparison

With the data fetched, we can compare properties across species using bar charts.

### GC Content Comparison

GC content varies between species due to differences in codon usage bias and in the base composition of the region around each gene.

```bio
# Compare GC content across species
# bar_chart() prints a text bar chart of {label, value} records
println("BRCA1 GC Content by Species (%)")
bar_chart(results |> map(|r| {label: r.species, value: r.gc}))
```

Expected output:

```
BRCA1 GC Content by Species (%)
    Human |███████████████████████████████████ 41.20
    Mouse |████████████████████████████████████████ 46.70
  Chicken |███████████████████████████████████ 41
     Frog |█████████████████████████████████████ 42.90
```

Mouse BRCA1 has the highest GC content (46.7%); the other three sit between 41% and 43%. A single gene's GC content does not simply follow the genome-wide trend of its species: it depends on the region of the genome the gene sits in.

### Protein Length Comparison

```bio
# Compare protein lengths across species
println("BRCA1 Protein Length by Species (aa)")
bar_chart(results |> map(|r| {label: r.species, value: r.protein_len}))
```

Expected output:

```
BRCA1 Protein Length by Species (aa)
    Human |████████████████████████████████████████ 1863
    Mouse |███████████████████████████████████████ 1812
  Chicken |█████████████████████████████████████ 1725
     Frog |████████████████████████████████████ 1655
```

---

## K-mer Similarity (Alignment-Free)

Full sequence alignment is computationally expensive for large genes. K-mer Jaccard similarity provides a fast, alignment-free estimate of sequence relatedness. The idea: decompose each sequence into all overlapping subsequences of length k, treat them as sets, and compute the Jaccard index (intersection over union).

### Implementing K-mer Jaccard

```bio
fn kmer_jaccard(seq1, seq2, k) {
    let k1 = set(kmers(seq1, k))
    let k2 = set(kmers(seq2, k))
    let shared = len(intersection(k1, k2))
    let total = len(union(k1, k2))
    if total > 0 { round(shared / total, 3) } else { 0.0 }
}
```

The `kmers()` function returns all overlapping subsequences of length k from a sequence. Wrapping in `set()` removes duplicates. The `intersection()` and `union()` functions operate on sets, making the Jaccard computation straightforward.

### Pairwise Comparison

```bio
# requires: internet connection (sequences fetched above)
# Compare all pairs of CDS sequences
let sequences = results |> map(|r| {name: r.species, seq: r.cds_seq})

println("Pairwise k-mer Jaccard similarity (k=8):")
for i in range(0, len(sequences)) {
    for j in range(i + 1, len(sequences)) {
        let sim = kmer_jaccard(sequences[i].seq, sequences[j].seq, 8)
        println("  " + sequences[i].name + " vs " + sequences[j].name + ": " + str(sim))
    }
}
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output:

```
Pairwise k-mer Jaccard similarity (k=8):
  Human vs Mouse: 0.141
  Human vs Chicken: 0.095
  Human vs Frog: 0.082
  Mouse vs Chicken: 0.085
  Mouse vs Frog: 0.071
  Chicken vs Frog: 0.087
```

The results follow the expected phylogenetic pattern for human: it is most similar to mouse (both mammals), then to chicken (both amniotes), and least similar to frog. The other pairs are close together, because at this distance most 8-mers have been changed by mutation in at least one of the two species. Mouse comes out slightly further from chicken and frog than human does, which fits the faster rate of sequence change in rodents.

### Choosing k

The choice of k decides what the index can see. There are only 4^5 = 1,024 possible 5-mers, and a 5,000-base gene contains nearly all of them, so at k=5 every pair of genes looks alike. At k=8 there are 65,536 possible 8-mers, far more than one gene holds, so a shared 8-mer is evidence of shared ancestry. Very large k is too strict for divergent genes: a single mismatch breaks every k-mer that covers it.

```bio
# Compare different k values
println("\nEffect of k on Human vs Mouse similarity:")
for k in [3, 4, 5, 6, 7, 8, 10, 12] {
    let sim = kmer_jaccard(sequences[0].seq, sequences[1].seq, k)
    println("  k=" + str(k) + ": " + str(sim))
}
```

Expected output:

```
Effect of k on Human vs Mouse similarity:
  k=3: 1.0
  k=4: 0.969
  k=5: 0.869
  k=6: 0.6
  k=7: 0.295
  k=8: 0.141
  k=10: 0.053
  k=12: 0.033
```

At k=3, all 64 possible 3-mers appear in both sequences, so the index is 1.0 and tells you nothing. As k increases, the Jaccard index drops because longer k-mers are less likely to match exactly in divergent sequences. For whole genes from different vertebrates, k=8 is a reasonable middle ground.

---

## Dotplot Comparison

A dotplot places one sequence on the x-axis and another on the y-axis, marking a dot wherever a short word match occurs. A diagonal line indicates collinear similarity; breaks in the diagonal indicate insertions, deletions, or rearrangements.

```bio
# Dotplot of two short sequences to demonstrate the concept
let human_seq = dna"ATCGATCGATCGATCGATCGATCG"
let mouse_seq = dna"ATCGATCGATCGATCAATCGATCG"

# dotplot() prints a dot wherever a 5-base window of one sequence matches
# one of the other; threshold: 5 asks for all 5 bases to match
println("Human vs Mouse (Simplified)")
dotplot(human_seq, mouse_seq, {window: 5, threshold: 5})
```

Expected output:

```
Human vs Mouse (Simplified)
  Dotplot
  seq1: 24 bp  seq2: 24 bp  window=5
  ●···●···●···●···●···
  ·●···●···●···●···●··
  ··●···●···●···●···●·
  ···●···●···●···●···●
  ●···●···●···●···●···
  ·●···●···●···●···●··
  ··●···●···●···●···●·
  ···●···●···●···●···●
  ●···●···●···●···●···
  ·●···●···●···●···●··
  ··●···●···●···●···●·
  ····················
  ····················
  ····················
  ····················
  ····················
  ●···●···●···●···●···
  ·●···●···●···●···●··
  ··●···●···●···●···●·
  ···●···●···●···●···●
```

Each row is a window of the mouse sequence, each column a window of the human one. Because `ATCG` repeats, every window matches every fourth window of the other sequence: the main diagonal plus parallel diagonals four steps apart. The mouse sequence has an A where the human one has a G at position 16, and the five windows that cover that base match nothing: the band of empty rows. Without `threshold: 5` (the default is 3 of 5 bases), a single mismatch would not break the match.

For real ortholog sequences, dotplots reveal large-scale structural conservation:

```bio
# requires: internet connection (sequences fetched above)
# Dotplot comparing first 200 amino acids of human vs mouse BRCA1
let human_prot = results |> filter(|r| r.species == "Human") |> map(|r| r.protein_seq)
let mouse_prot = results |> filter(|r| r.species == "Mouse") |> map(|r| r.protein_seq)

if len(human_prot) > 0 && len(mouse_prot) > 0 {
    # Use the first 200 residues for readability
    let h_sub = substr(human_prot[0], 0, 200)
    let m_sub = substr(mouse_prot[0], 0, 200)
    println("Human vs Mouse BRCA1 Protein (first 200 aa)")
    dotplot(h_sub, m_sub)
}
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

---

## Amino Acid Composition Across Species

Different species have distinct codon usage biases, which translate into differences in amino acid composition. Comparing the balance of hydrophobic, polar, and charged residues across orthologs reveals whether protein chemistry is conserved even when exact sequence diverges.

```bio
# requires: internet connection (sequences fetched above)
fn aa_composition(seq) {
    let residues = chars(seq)
    let hydrophobic = residues |> filter(|aa| contains("AVLIMFWP", aa)) |> len()
    let polar = residues |> filter(|aa| contains("STNQYC", aa)) |> len()
    let charged = residues |> filter(|aa| contains("DEKRH", aa)) |> len()
    let total = len(residues)
    {
        hydrophobic: round(hydrophobic / total * 100, 1),
        polar: round(polar / total * 100, 1),
        charged: round(charged / total * 100, 1)
    }
}

println("Amino acid composition comparison:")
for r in results {
    let comp = aa_composition(r.protein_seq)
    println("  " + r.species + ": hydrophobic=" + str(comp.hydrophobic) + "%, polar=" + str(comp.polar) + "%, charged=" + str(comp.charged) + "%")
}
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output:

```
Amino acid composition comparison:
  Human: hydrophobic=32.4%, polar=33.7%, charged=29.3%
  Mouse: hydrophobic=33.4%, polar=32.8%, charged=28.1%
  Chicken: hydrophobic=33.0%, polar=32.6%, charged=29.4%
  Frog: hydrophobic=33.5%, polar=33.1%, charged=28.2%
```

Despite hundreds of millions of years of divergence, the overall amino acid composition is remarkably stable. Hydrophobic and polar residues each make up about 33% of BRCA1, and charged residues about 28-29%. This conservation of bulk chemistry, even when individual residues change, reflects the structural constraints on the protein.

---

## Building a Comparison Table

A comprehensive cross-species table brings all the metrics together in one view.

```bio
# requires: internet connection (sequences fetched above)
mkdir("results")

# The CDS ends with a stop codon, which has no amino acid: hence the "- 3"
let full_comparison = results |> map(|r| {
    species: r.species,
    protein_len: r.protein_len,
    cds_len: r.cds_len,
    gc_percent: r.gc,
    cds_protein_ratio: round((r.cds_len - 3) / r.protein_len, 1)
})
let table = full_comparison |> to_table()
println(table)
write_csv(table, "results/species_comparison.csv")
println("Saved results/species_comparison.csv")
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output:

```
Table: 4 rows x 5 cols
 species | protein_len | cds_len | gc_percent | cds_protein_ratio
 <str>   | <int>       | <int>   | <dbl>      | <dbl>
 --------+-------------+---------+------------+------------------
 Human   | 1863        | 5592    | 41.2       | 3.0
 Mouse   | 1812        | 5439    | 46.7       | 3.0
 Chicken | 1725        | 5178    | 41.0       | 3.0
 Frog    | 1655        | 4968    | 42.9       | 3.0

Saved results/species_comparison.csv
```

The CDS-to-protein ratio is 3.0 (three nucleotides per codon) once the stop codon is left out --- a sanity check that confirms the sequences are correctly paired. If it were not exactly 3.0, it would indicate a problem with the sequence retrieval: the `"cdna"` sequence, for instance, includes the untranslated regions and would give a larger ratio.

---

## Visualizing Phylogenetic Relationships

BioLang can render phylogenetic trees from Newick-format strings. It does not compute phylogenies --- for that, you need external tools like RAxML, IQ-TREE, or PhyML. But for visualizing known evolutionary relationships, `phylo_tree()` is a one-line solution.

```bio
# Newick string representing known evolutionary relationships
# Branch lengths are approximate divergence times (arbitrary units)
let tree = "((Human:0.1,Mouse:0.25):0.08,(Chicken:0.35,Frog:0.45):0.15);"
save_svg(phylo_tree(tree, {title: "BRCA1 Species Phylogeny"}), "results/phylo_tree.svg")
println("Saved results/phylo_tree.svg")
```

`phylo_tree()` returns the tree as an SVG figure, like the plots of Day 19:

![BRCA1 Species Phylogeny](images/day20-phylogenetic-tree.svg)

The tree shows mammals (human and mouse) as a clade, with chicken and frog on the other side of the root. Branch lengths reflect relative divergence --- frog has the longest branch, consistent with amphibians splitting from the line leading to mammals and birds some 350 million years ago.

> **Important**: For actual phylogenetic inference from sequence data, export your sequences to FASTA (see the Export section below) and use dedicated tools:
> - **MAFFT** or **MUSCLE** for multiple sequence alignment
> - **IQ-TREE**, **RAxML**, or **PhyML** for tree inference
> - **FigTree** or **iTOL** for tree visualization and annotation

---

## Multi-Gene Comparison

Comparing a single gene gives one data point. Comparing multiple genes reveals whether conservation patterns are consistent or gene-specific.

```bio
# requires: internet connection

# Gene symbols are not always the same across species: mouse TP53 is Trp53
let symbol_overrides = {Mouse: {TP53: "Trp53"}}

fn species_symbol(gene_symbol, sp) {
    if has_key(symbol_overrides, sp.name) && has_key(symbol_overrides[sp.name], gene_symbol) {
        symbol_overrides[sp.name][gene_symbol]
    } else {
        gene_symbol
    }
}

fn compare_gene_across_species(gene_symbol, species_list) {
    let found = []
    for sp in species_list {
        try {
            let gene = ensembl_symbol(sp.id, species_symbol(gene_symbol, sp))
            let prot = ensembl_sequence(gene.canonical_transcript, "protein")
            found = found + [{
                gene: gene_symbol,
                species: sp.name,
                symbol: gene.symbol,
                length: len(prot.seq)
            }]
        } catch e {
            println("  " + gene_symbol + " not found in " + sp.name + " (" + str(e) + ")")
        }
    }
    found
}

let genes = ["TP53", "BRCA1", "EGFR"]
let all_results = genes |> flat_map(|g| compare_gene_across_species(g, species))
let summary = all_results |> to_table()
println(summary)
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output:

```
Table: 12 rows x 4 cols
 gene  | species | symbol | length
 <str> | <str>   | <str>  | <int>
 ------+---------+--------+-------
 TP53  | Human   | TP53   | 393
 TP53  | Mouse   | Trp53  | 390
 TP53  | Chicken | TP53   | 195
 TP53  | Frog    | tp53   | 362
 BRCA1 | Human   | BRCA1  | 1863
 BRCA1 | Mouse   | Brca1  | 1812
 BRCA1 | Chicken | BRCA1  | 1725
 BRCA1 | Frog    | brca1  | 1655
 EGFR  | Human   | EGFR   | 1210
 EGFR  | Mouse   | Egfr   | 1210
 EGFR  | Chicken | EGFR   | 1248
 EGFR  | Frog    | egfr   | 1215
```

EGFR is remarkably consistent in length across all four species (1210-1248 aa). TP53 is too in human, mouse and frog (362-393 aa), which makes sense --- it is one of the most critical tumor suppressors and is under strong purifying selection. BRCA1 shows more variation, shrinking steadily from human to frog.

The 195-residue chicken TP53 is not biology but annotation: the canonical transcript in Ensembl's current chicken gene set covers only part of the protein, while UniProt's chicken p53 (P10360, Day 17) has 367 residues. An outlier like this is a reason to check the source before drawing conclusions.

### Visualizing Multi-Gene Comparison

```bio
# Bar chart of protein lengths grouped by gene
for gene_name in genes {
    println("\n" + gene_name + " Protein Length by Species")
    let gene_data = all_results
        |> filter(|r| r.gene == gene_name)
        |> map(|r| {label: r.species, value: r.length})
    bar_chart(gene_data)
}
```

---

## Exporting for External Tools

BioLang handles sequence retrieval and comparison, but multiple sequence alignment and phylogenetic inference are better done with specialized tools. Export your sequences to standard formats for downstream analysis.

### Exporting to FASTA

```bio
# requires: internet connection (sequences fetched above)
# Export protein sequences for multiple sequence alignment
let seqs = results |> map(|r| {id: r.species + "_BRCA1", seq: r.protein_seq})
write_fasta(seqs, "results/brca1_orthologs.fasta")
println("Exported to results/brca1_orthologs.fasta")
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

Expected output:

```
Exported to results/brca1_orthologs.fasta
```

The resulting FASTA file looks like:

```
>Human_BRCA1
MDLSALREVE...
>Mouse_BRCA1
MDLSALRDVE...
>Chicken_BRCA1
MDLSGLRDIE...
>Frog_BRCA1
MDLSAVRDVE...
```

### Running External Tools

After exporting, use standard bioinformatics tools for alignment and tree building:

```bio
# These commands run outside BioLang, in your terminal
# Step 1: Multiple sequence alignment with MAFFT
# mafft brca1_orthologs.fasta > brca1_aligned.fasta

# Step 2: Phylogenetic tree inference with IQ-TREE
# iqtree -s brca1_aligned.fasta -m AUTO

# Step 3: View the resulting tree in BioLang
# let tree_str = read_text("brca1_aligned.fasta.treefile")
# save_svg(phylo_tree(tree_str, {title: "BRCA1 Inferred Phylogeny"}), "results/inferred_tree.svg")
```

The workflow is: BioLang fetches and exports sequences, external tools align and build trees, and BioLang can visualize the resulting Newick tree.

---

## Complete Multi-Species Pipeline

Here is the full pipeline combining all concepts from this lesson into a single script.

```bio
# requires: internet connection
# Complete multi-species comparison pipeline

println(repeat("=", 60))
println("Multi-Species Gene Comparison Pipeline")
println(repeat("=", 60))
mkdir("results")

# ── Step 1: Define species ──────────────────────────────────────
let species = [
    {name: "Human", id: "homo_sapiens"},
    {name: "Mouse", id: "mus_musculus"},
    {name: "Chicken", id: "gallus_gallus"},
    {name: "Frog", id: "xenopus_tropicalis"},
]

# ── Step 2: Fetch BRCA1 orthologs ──────────────────────────────
println("\n── Fetching BRCA1 Orthologs ──\n")
let results = []
for sp in species {
    try {
        let gene = ensembl_symbol(sp.id, "BRCA1")
        let protein = ensembl_sequence(gene.canonical_transcript, "protein")
        let cds = ensembl_sequence(gene.canonical_transcript, "cds")
        # ensembl_sequence() returns the letters as text; dna() makes them a DNA value
        let cds_seq = dna(cds.seq)
        results = results + [{
            species: sp.name,
            gene_id: gene.id,
            protein_len: len(protein.seq),
            protein_seq: protein.seq,
            cds_len: len(cds_seq),
            cds_seq: cds_seq,
            gc: round(gc_content(cds_seq) * 100, 1)
        }]
        println("  " + sp.name + ": " + gene.id + " (" + str(len(protein.seq)) + " aa)")
    } catch e {
        println("  " + sp.name + ": not found (" + str(e) + ")")
    }
}

# ── Step 3: Comparison table ───────────────────────────────────
println("\n── Cross-Species Comparison ──\n")
let full_comparison = results |> map(|r| {
    species: r.species,
    protein_len: r.protein_len,
    cds_len: r.cds_len,
    gc_percent: r.gc,
    cds_protein_ratio: round((r.cds_len - 3) / r.protein_len, 1)
})
let table = full_comparison |> to_table()
println(table)
write_csv(table, "results/species_comparison.csv")

# ── Step 4: GC content bar chart ──────────────────────────────
println("\n── GC Content (%) ──\n")
bar_chart(results |> map(|r| {label: r.species, value: r.gc}))

# ── Step 5: K-mer similarity ─────────────────────────────────
println("\n── K-mer Similarity (k=8) ──\n")

fn kmer_jaccard(seq1, seq2, k) {
    let k1 = set(kmers(seq1, k))
    let k2 = set(kmers(seq2, k))
    let shared = len(intersection(k1, k2))
    let total = len(union(k1, k2))
    if total > 0 { round(shared / total, 3) } else { 0.0 }
}

let sequences = results |> map(|r| {name: r.species, seq: r.cds_seq})
for i in range(0, len(sequences)) {
    for j in range(i + 1, len(sequences)) {
        let sim = kmer_jaccard(sequences[i].seq, sequences[j].seq, 8)
        println("  " + sequences[i].name + " vs " + sequences[j].name + ": " + str(sim))
    }
}

# ── Step 6: Amino acid composition ────────────────────────────
println("\n── Amino Acid Composition ──\n")

fn aa_composition(seq) {
    let residues = chars(seq)
    let hydrophobic = residues |> filter(|aa| contains("AVLIMFWP", aa)) |> len()
    let polar = residues |> filter(|aa| contains("STNQYC", aa)) |> len()
    let charged = residues |> filter(|aa| contains("DEKRH", aa)) |> len()
    let total = len(residues)
    {
        hydrophobic: round(hydrophobic / total * 100, 1),
        polar: round(polar / total * 100, 1),
        charged: round(charged / total * 100, 1)
    }
}

for r in results {
    let comp = aa_composition(r.protein_seq)
    println("  " + r.species + ": hydrophobic=" + str(comp.hydrophobic) + "%, polar=" + str(comp.polar) + "%, charged=" + str(comp.charged) + "%")
}

# ── Step 7: Phylogenetic tree ─────────────────────────────────
println("\n── Phylogenetic Tree ──\n")
let tree = "((Human:0.1,Mouse:0.25):0.08,(Chicken:0.35,Frog:0.45):0.15);"
save_svg(phylo_tree(tree, {title: "BRCA1 Species Phylogeny"}), "results/phylo_tree.svg")
println("Saved results/phylo_tree.svg")

# ── Step 8: Export sequences ──────────────────────────────────
println("\n── Exporting Sequences ──\n")
let seqs = results |> map(|r| {id: r.species + "_BRCA1", seq: r.protein_seq})
write_fasta(seqs, "results/brca1_orthologs.fasta")
println("Exported to results/brca1_orthologs.fasta")
println("Next steps:")
println("  mafft results/brca1_orthologs.fasta > results/brca1_aligned.fasta")
println("  iqtree -s results/brca1_aligned.fasta -m AUTO")

println("\n" + repeat("=", 60))
println("Pipeline complete!")
println(repeat("=", 60))
```

> **Requires CLI:** This example uses file I/O / network APIs not available in the browser. Run with `bl run`.

---

## Exercises

1. **TP53 protein length across 5 species**: Add a fifth species (e.g., dog: `{name: "Dog", id: "canis_lupus_familiaris"}`) to the species list and compare TP53 protein length across all five species. Which species has the shortest TP53, and is that a real difference or an annotation artifact?

2. **K-mer Jaccard for TP53**: Fetch TP53 CDS sequences for human and mouse. Compute the k-mer Jaccard similarity at k=8. Is TP53 more or less conserved than BRCA1 at the nucleotide level?

3. **Dotplot comparison**: Use `dotplot()` to compare two short DNA sequences of your own design --- one with an insertion and one without. Observe how the insertion affects the diagonal pattern.

4. **Three-gene, four-species table**: Use the `compare_gene_across_species()` function to compare TP53, BRCA1, and EGFR across all four species. Build a single table with gene, species, and protein length. Which gene is most consistent in size across species?

5. **Bar chart visualization**: From the multi-gene comparison in exercise 4, create a bar chart showing protein length by species for each gene. Export the comparison table to CSV.

---

## Key Takeaways

- Conservation across species reveals functional importance --- genes preserved over hundreds of millions of years of evolution are almost certainly essential
- The Ensembl API (`ensembl_symbol`, `ensembl_sequence`) provides ortholog sequences for hundreds of species
- K-mer Jaccard similarity (`kmers`, `set`, `intersection`, `union`) gives alignment-free sequence comparison that follows expected phylogenetic patterns
- Dotplots (`dotplot`) visually reveal collinear similarity, insertions, and divergent regions between two sequences
- Amino acid composition is remarkably conserved across orthologs even when exact sequences diverge
- `phylo_tree()` visualizes Newick-format trees but does not compute them --- use MAFFT/MUSCLE for alignment and IQ-TREE/RAxML for inference
- Always handle missing orthologs gracefully with `try/catch` --- not every gene exists, or is annotated, in every species, and symbols differ (mouse `Trp53` is human `TP53`)
- Export sequences to FASTA with `write_fasta()` for downstream analysis with external alignment tools

---

## What's Next

Week 4 starts tomorrow: **Performance and Parallel Processing** --- making your analyses fast. You will learn about BioLang's lazy evaluation, stream processing, and parallel execution to handle genome-scale datasets efficiently.
