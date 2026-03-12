"""Generates a grouped bar chart comparing codon counts from two CSV sources."""

import sys
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

def read_codon_counts(filename):
    """Read a codon-count CSV into a DataFrame.

    Args:
        filename: Path to the CSV file with 'Codon' and 'Count' columns.

    Returns:
        pandas DataFrame with codon frequency data.
    """
    return pd.read_csv(filename)


def merge_codon_counts(df1, df2):
    """Merge two codon-count DataFrames on the 'Codon' column.

    Args:
        df1: DataFrame from the first source (whole genome).
        df2: DataFrame from the second source (coding sequences).

    Returns:
        Merged DataFrame with suffixed Count columns.
    """
    merged_df = pd.merge(df1, df2, on='Codon', suffixes=('_whole_genome', '_separate_genes'))
    return merged_df


def plot_codon_counts(merged_df, output_image):
    """Render and save a grouped bar chart of codon counts from two sources.

    Args:
        merged_df: Merged DataFrame with 'Count_whole_genome' and 'Count_separate_genes' columns.
        output_image: Output file path for the saved plot.
    """
    merged_df = merged_df.sort_values(by='Count_separate_genes', ascending=False)

    x = np.arange(len(merged_df['Codon']))
    width = 0.35

    fig, ax = plt.subplots(figsize=(15, 8))
    bars1 = ax.bar(x - width/2, merged_df['Count_whole_genome'], width, label='Whole Genome')
    bars2 = ax.bar(x + width/2, merged_df['Count_separate_genes'], width, label='Coding Sequences')

    ax.set_xlabel('Codon')
    ax.set_ylabel('Counts')
    ax.set_title('Codon Counts: Whole Genome vs Coding Sequences')
    ax.set_xticks(x)
    ax.set_xticklabels(merged_df['Codon'], rotation=90)
    ax.legend()

    fig.tight_layout()
    plt.savefig(output_image)
    plt.close()

if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Usage: python make_barplot.py <input_csv1> <input_csv2> <output_image>")
        sys.exit(1)

    input_csv1 = sys.argv[1]
    input_csv2 = sys.argv[2]
    output_image = sys.argv[3]

    df1 = read_codon_counts(input_csv1)
    df2 = read_codon_counts(input_csv2)

    merged_df = merge_codon_counts(df1, df2)
    plot_codon_counts(merged_df, output_image)
