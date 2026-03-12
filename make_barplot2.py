"""Converts codon count CSVs to amino acid counts and plots a grouped bar chart."""

import csv
import sys
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

def codon_to_aa(codon):
    """Map a DNA codon to its single-letter amino acid symbol using the standard genetic code.

    Args:
        codon: Three-character uppercase DNA string.

    Returns:
        Single-letter amino acid symbol, 'Stp' for stop codons, or None if not found.
    """
    codon_table = {
    'AAA':'K', 'AAC':'N', 'AAG':'K', 'AAT':'N',
    'ACA':'T', 'ACC':'T', 'ACG':'T', 'ACT':'T',
    'AGA':'R', 'AGC':'S', 'AGG':'R', 'AGT':'S',
    'ATA':'I', 'ATC':'I', 'ATG':'M', 'ATT':'I',
    'CAA':'Q', 'CAC':'H', 'CAG':'Q', 'CAT':'H',
    'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P',
    'CGA':'R', 'CGC':'R', 'CGG':'R', 'CGT':'R',
    'CTA':'L', 'CTC':'L', 'CTG':'L', 'CTT':'L',
    'GAA':'E', 'GAC':'D', 'GAG':'E', 'GAT':'D',
    'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A',
    'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G',
    'GTA':'V', 'GTC':'V', 'GTG':'V', 'GTT':'V',
    'TAA':'Stp', 'TAC':'Y', 'TAG':'Stp', 'TAT':'Y',
    'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S',
    'TGA':'Stp', 'TGC':'C', 'TGG':'W', 'TGT':'C',
    'TTA':'L', 'TTC':'F', 'TTG':'L', 'TTT':'F',
    }
    return codon_table.get(codon, None)

def codon_counts_to_aa_counts(codon_counts):
    """Aggregate codon counts into amino acid counts using the standard genetic code.

    Args:
        codon_counts: Mapping of codon string to integer count.

    Returns:
        Dict mapping amino acid symbol to total count.
    """
    aa_counts = {}
    for codon, count in codon_counts.items():
        aa = codon_to_aa(codon)
        if aa:
            if aa in aa_counts:
                aa_counts[aa] += count
            else:
                aa_counts[aa] = count
    return aa_counts


def read_aa_counts(filename):
    """Read an amino-acid count CSV into a DataFrame.

    Args:
        filename: Path to the CSV file.

    Returns:
        pandas DataFrame with amino acid frequency data.
    """
    return pd.read_csv(filename)


def merge_aa_counts(df1, df2):
    """Merge two amino-acid count DataFrames on the 'Amino Acid' column.

    Args:
        df1: DataFrame from the first source (whole genome).
        df2: DataFrame from the second source (coding sequences).

    Returns:
        Merged DataFrame with suffixed Count columns.
    """
    merged_df = pd.merge(df1, df2, on='Amino Acid', suffixes=('_whole_genome', '_coding_sequences'))
    return merged_df


def plot_aa_counts(merged_df, output_image):
    """Render and save a grouped bar chart of amino acid counts from two sources.

    Args:
        merged_df: Merged DataFrame with 'Count_whole_genome' and 'Count_coding_sequences' columns.
        output_image: Output file path for the saved plot.
    """
    merged_df = merged_df.sort_values(by='Count_coding_sequences', ascending=False)

    x = np.arange(len(merged_df['Amino Acid']))
    width = 0.35

    fig, ax = plt.subplots(figsize=(15, 8))
    bars1 = ax.bar(x - width/2, merged_df['Count_whole_genome'], width, label='Whole Genome')
    bars2 = ax.bar(x + width/2, merged_df['Count_coding_sequences'], width, label='Coding Sequences')

    ax.set_xlabel('Amino Acid')
    ax.set_ylabel('Counts')
    ax.set_title('Amino Acid Counts: Whole Genome vs Coding Sequences')
    ax.set_xticks(x)
    ax.set_xticklabels(merged_df['Amino Acid'], rotation=90)
    ax.legend()

    fig.tight_layout()
    plt.savefig(output_image)
    plt.close()


if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Usage: python make_barplot2.py <input_csv1> <input_csv2> <output_image>")
        sys.exit(1)

    input_csv1 = sys.argv[1]
    input_csv2 = sys.argv[2]
    output_image = sys.argv[3]

    df1 = read_aa_counts(input_csv1)
    df2 = read_aa_counts(input_csv2)

    df1.columns = ['Codon', 'Count']

    aa_counts1 = codon_counts_to_aa_counts(dict(zip(df1['Codon'], df1['Count'])))
    aa_df1 = pd.DataFrame(list(aa_counts1.items()), columns=['Amino Acid', 'Count'])

    if 'Codon' in df2.columns:
        aa_counts2 = codon_counts_to_aa_counts(dict(zip(df2['Codon'], df2['Count'])))
        aa_df2 = pd.DataFrame(list(aa_counts2.items()), columns=['Amino Acid', 'Count'])
    elif 'Amino Acid' in df2.columns:
        aa_df2 = df2.copy()
    else:
        print("Invalid columns in input 2:", df2.columns)
        sys.exit(1)

    merged_df = merge_aa_counts(aa_df1, aa_df2)
    plot_aa_counts(merged_df, output_image)
