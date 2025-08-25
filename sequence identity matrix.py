from Bio import SeqIO, pairwise2
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

def create_percent_identity_matrix(query_file, subject_file, method="shorter"):
    """
    Generate a percent identity matrix between sequences in two FASTA files.

    Parameters:
        query_file : str
            Path to the query FASTA file.
        subject_file : str
            Path to the subject FASTA file.
        method : str, "shorter" or "longer"
            Determines denominator for percent identity calculation.

    Returns:
        pd.DataFrame : DataFrame with query IDs as rows, subject IDs as columns.
    """
    # Read sequences
    qseq = list(SeqIO.parse(query_file, "fasta"))
    sseq = list(SeqIO.parse(subject_file, "fasta"))

    # Initialize DataFrame
    scorematrix = pd.DataFrame(index=[q.id for q in qseq],
                               columns=[s.id for s in sseq])

    # Compute percent identity
    for q in qseq:
        for s in sseq:
            alignment = pairwise2.align.globalxx(q.seq, s.seq, one_alignment_only=True)[0]
            matches = alignment.score
            denom = min(len(q.seq), len(s.seq))  # shorter length only
            percent_id = (matches / denom) * 100 if denom > 0 else 0
            scorematrix.loc[q.id, s.id] = round(percent_id, 2)

    # Save DataFrame to CSV
    scorematrix.to_csv("percent_identity_matrix.csv")

    # Convert to numeric for plotting
    matrix_numeric = scorematrix.astype(float)

    # Create and save heatmap
    plt.figure(figsize=(12, 8))
    sns.heatmap(matrix_numeric, annot=True, fmt=".1f", cmap="viridis", cbar_kws={'label': 'Percent Identity'})
    plt.title("Percent Identity Heatmap (Shorter Length)")
    plt.xlabel("Subject Sequences")
    plt.ylabel("Query Sequences")
    plt.xticks(rotation=45, ha='right')
    plt.yticks(rotation=0)
    plt.tight_layout()
    plt.savefig("percent_identity_heatmap.png", dpi=300)  # save figure
    plt.show()

    # Return the DataFrame only
    return scorematrix
