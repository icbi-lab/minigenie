from Bio.Seq import Seq
from Bio.Data import CodonTable
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
from generate_minigenes import singleton

def create_seq_record(index, row):
    """
    Create a SeqRecord object for a fusion sequence.

    Parameters:
        index (int): The row index.
        row (pd.Series): A row from the fusion table containing sequence details.

    Returns:
        SeqRecord: A Biopython SeqRecord object containing the processed sequence and metadata.
    """
    id = f"{index}_fusion_{row['#gene1']}_{row['gene2']}"
    sequence = row['mini_peptide_sequence']
    description = f'breakpoint1={row["breakpoint1"]},breakpoint2={row["breakpoint2"]},reading_frame={row["reading_frame"]},confidence={row["confidence"]}'
    return SeqRecord(Seq(sequence), id=id, description=description)

def from_fasta(fasta):
    """
    Parse a FASTA file and return a generator for SeqRecord objects.

    Parameters:
        fasta (str): Path to the FASTA file.

    Returns:
        generator: Generator yielding SeqRecord objects.
    """
    return SeqIO.parse(fasta, "fasta")