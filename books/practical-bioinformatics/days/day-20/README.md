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
- How to compare sequence properties and compute alignment-free similarity
- How to visualize conservation patterns and phylogenetic relationships
- How to export sequences for external alignment and tree-building tools

## Files

| File | Description |
|------|-------------|
| `scripts/multi_species.bl` | Complete BioLang multi-species comparison pipeline |
| `scripts/multi_species.py` | Python equivalent (Biopython, requests) |
| `scripts/multi_species.R` | R equivalent (biomaRt, Biostrings) |
| `compare.md` | Language comparison (BioLang vs Python vs R) |
| `expected/output.txt` | Expected console output |

## Quick Start

There is no data to generate: every sequence comes from the Ensembl REST API, so all three versions need an internet connection. The BioLang script creates `results/` itself.

```bash
# Run the BioLang version
bl run scripts/multi_species.bl

# Run the Python version
python scripts/multi_species.py

# Run the R version
Rscript scripts/multi_species.R
```

## Output Files

After running:

| File | Description |
|------|-------------|
| `results/species_comparison.csv` | Cross-species comparison table |
| `results/brca1_orthologs.fasta` | BRCA1 protein sequences for external alignment |
| `results/phylo_tree.svg` | The species tree drawn from a Newick string |
