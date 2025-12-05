import pandas as pd
from miniGENIE import fasta_handler
from Bio.Seq import Seq
from Bio.Data.CodonTable import standard_dna_table
from Bio.SeqRecord import SeqRecord

def create_seq_record_mt(index, row):
    """
    Create a SeqRecord object for a fusion sequence.

    Parameters:
        index (int): The row index.
        row (pd.Series): A row from the fusion table containing sequence details.

    Returns:
        SeqRecord: A Biopython SeqRecord object containing the processed sequence and metadata.
    """
    id = f"MT_{index}_fusion_{row['#gene1']}_{row['gene2']}"
    sequence = row['mini_peptide_sequence']
    description = f'breakpoint1={row["breakpoint1"]},breakpoint2={row["breakpoint2"]},reading_frame={row["reading_frame"]},confidence={row["confidence"]}'
    seq_record_mt = SeqRecord(Seq(sequence), id=id, description=description)

    return seq_record_mt

def create_seq_record_wt(index, row):
    #print(row["reading_frame"])
    if row["reading_frame"] == 'in-frame':

        id = f"WT_1_{index}_fusion_{row['#gene1']}_{row['gene2']}"
        sequence = row['mini_peptide_ref1']
        description = f'breakpoint1={row["breakpoint1"]},breakpoint2={row["breakpoint2"]},reading_frame={row["reading_frame"]},confidence={row["confidence"]}'
        seq_record_wt1 = SeqRecord(Seq(sequence), id=id, description=description)

    
        id = f"WT_2_{index}_fusion_{row['#gene1']}_{row['gene2']}"
        sequence = row['mini_peptide_ref2']
        description = f'breakpoint1={row["breakpoint1"]},breakpoint2={row["breakpoint2"]},reading_frame={row["reading_frame"]},confidence={row["confidence"]}'
        seq_record_wt2 = SeqRecord(Seq(sequence), id=id, description=description)

        return  [seq_record_wt1, seq_record_wt2]
    
    else:
        id = f"WT_1_{index}_fusion_{row['#gene1']}_{row['gene2']}"
        sequence = row['mini_peptide_ref1']
        description = f'breakpoint1={row["breakpoint1"]},breakpoint2={row["breakpoint2"]},reading_frame={row["reading_frame"]},confidence={row["confidence"]}'
        seq_record_wt1 = SeqRecord(Seq(sequence), id=id, description=description)

        return  seq_record_wt1

    


def process_fusion_sequence(row):
    """
    Process a fusion sequence based on its reading frame.

    Parameters:
        row (pd.Series): A row from the fusion table containing 'peptide_sequence' and 'reading_frame'.

    Returns:
        str: A processed peptide sequence based on the reading frame or None if the sequence is invalid.
    """
    sequence = row['peptide_sequence']
    frame = row['reading_frame']
    
    if '|' not in sequence:
        return None  # Skip rows without the required '|' character
    
    try:
        before, after = sequence.split('|')
    except:

        print(sequence)

    if frame == 'in-frame':
        # Extract last 15 residues from 'before' and first 16 residues from 'after'
        before_segment = before[-15:]
        after_segment = after[:16]
        ref1 = before[-31:]
        ref2 = after[:31]
        return before_segment + after_segment, ref1, ref2
    
    elif frame == 'out-of-frame':
        # Extract last 15 residues from 'before' and the entire 'after'
        before_segment = before[-15:]
        after_segment = after 
        ref1 = before[-31:]
        ref2 = ''
        return before_segment + after_segment, ref1, ref2
    


def from_fusions(table):
    """
    Process a fusion table to generate SeqRecord objects for valid fusion sequences.

    Parameters:
        table (str): Path to the fusion table (CSV file).

    Returns:
        list of SeqRecord: A list of SeqRecord objects for the fusion sequences.
    """
    fusion_table = pd.read_csv(table, sep='\t')
    # Filter and retain relevant columns
    filtered_fusions = fusion_table[['#gene1', 'gene2', 'breakpoint1', 'breakpoint2', 'confidence', 'reading_frame', 'fusion_transcript', 'peptide_sequence','split_reads1', 'split_reads2', 'discordant_mates', 'coverage1', 'coverage2']]
    filtered_fusions = filtered_fusions[(filtered_fusions['peptide_sequence'] != '.') & (filtered_fusions['confidence'] != 'low')]
    #print(filtered_fusions)
    # Process the 'mini_peptide_sequence'
    filtered_fusions[['mini_peptide_sequence','mini_peptide_ref1','mini_peptide_ref2']] = filtered_fusions.apply(lambda row: pd.Series(process_fusion_sequence(row)), axis=1)
    filtered_fusions = filtered_fusions.dropna(subset=['mini_peptide_sequence'])  # Drop rows with invalid sequences


    all_wt_records = []

    for index, row in filtered_fusions.iterrows():
        result = create_seq_record_wt(index, row)
        
        # If the function returns a tuple (two SeqRecords)...
        if isinstance(result, tuple) or isinstance(result, list):
            all_wt_records.extend(result)
        # If the function returns a single SeqRecord...
        else:
            all_wt_records.append(result)


    #print(filtered_fusions)

    return [create_seq_record_mt(index, row) for index, row in filtered_fusions.iterrows()] ,all_wt_records  ,filtered_fusions