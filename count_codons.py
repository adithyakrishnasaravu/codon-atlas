"""Counts codon frequencies in a FASTA genome sequence and writes results to CSV."""

import sys
import csv
from collections import Counter

def read_fasta_sequence(filename):
    """Read a FASTA file and return the full nucleotide sequence as a single string.

    Args:
        filename: Path to the FASTA file.

    Returns:
        Concatenated sequence string with header lines omitted.
    """
    sequence = ''
    with open(filename, 'r') as file:
        for line in file:
            if not line.startswith('>'):
                sequence += line.strip()
    return sequence


def count_codons(sequence):
    """Split a nucleotide sequence into non-overlapping codons and count each.

    Args:
        sequence: Nucleotide string (length truncated to a multiple of 3).

    Returns:
        Counter mapping each 3-mer codon to its frequency.
    """
    codons = [sequence[i:i+3] for i in range(0, len(sequence) - len(sequence) % 3, 3)]
    return Counter(codons)


def write_codon_counts_to_csv(codon_counts, output_filename):
    """Write a codon-count mapping to a two-column CSV file.

    Args:
        codon_counts: Mapping of codon string to integer count.
        output_filename: Destination CSV path.
    """
    with open(output_filename, 'w', newline='') as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(['Codon', 'Count'])
        for codon, count in codon_counts.items():
            writer.writerow([codon, count])

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python counting.py <input_fasta> <output_csv>")
        sys.exit(1)

    input_fasta = sys.argv[1]
    output_csv = sys.argv[2]

    genome_sequence = read_fasta_sequence(input_fasta)
    codon_counts = count_codons(genome_sequence)
    write_codon_counts_to_csv(codon_counts, output_csv)
