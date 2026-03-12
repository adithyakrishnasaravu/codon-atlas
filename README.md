# codon-atlas

Counts codon and amino acid frequencies across the SARS-CoV-2 genome and produces grouped bar chart comparisons between whole-genome and coding-sequence contexts.

## Overview

Understanding codon usage bias in SARS-CoV-2 reveals selective pressures on the viral genome. This pipeline parses raw FASTA files, tallies every non-overlapping 3-mer codon, maps codons to amino acids via the standard genetic code, and visualises both distributions side-by-side for the whole genome versus annotated coding sequences.

## Tech Stack

- **Python 3** — core language
- `collections.Counter` — codon frequency tallying
- `pandas` — CSV I/O and DataFrame merging
- `matplotlib`, `numpy` — grouped bar chart rendering
- Standard genetic code lookup table (embedded in `make_barplot2.py`)

## Project Structure

```
codon-atlas/
├── count_codons.py                    # Reads a FASTA file; writes codon→count CSV
├── make_barplot1.py                   # Merges two codon CSVs; saves grouped bar chart
├── make_barplot2.py                   # Converts codon counts to amino acid counts; saves bar chart
├── SARS-CoV-2_whole_genome.fna        # Full SARS-CoV-2 genome (NCBI FASTA)
├── SARS-CoV-2_separate_genes.fna      # Annotated coding sequences only
├── SARS-CoV-2_whole_genome_output.csv # Codon counts for the whole genome
├── SARS-CoV-2_separate_genes_output.csv # Codon counts for coding sequences
├── codon_barplot.png                  # Rendered codon frequency comparison
├── amino_acid_barplot.png             # Rendered amino acid frequency comparison
└── requirements.txt                   # pandas, matplotlib, numpy
```

## Usage

```bash
pip install pandas matplotlib numpy

# 1. Count codons
python count_codons.py SARS-CoV-2_whole_genome.fna SARS-CoV-2_whole_genome_output.csv
python count_codons.py SARS-CoV-2_separate_genes.fna SARS-CoV-2_separate_genes_output.csv

# 2. Plot codon comparison
python make_barplot1.py SARS-CoV-2_whole_genome_output.csv SARS-CoV-2_separate_genes_output.csv codon_barplot.png

# 3. Plot amino acid comparison
python make_barplot2.py SARS-CoV-2_whole_genome_output.csv SARS-CoV-2_separate_genes_output.csv amino_acid_barplot.png
```

## Results / Output

- Two CSV files with per-codon counts (64 possible codons).
- `codon_barplot.png`: grouped bar chart of all 64 codons sorted by coding-sequence frequency, comparing whole-genome vs. coding-sequence usage.
- `amino_acid_barplot.png`: the same comparison collapsed to 20 amino acids plus stop codons, revealing which residues the SARS-CoV-2 proteome favours.
