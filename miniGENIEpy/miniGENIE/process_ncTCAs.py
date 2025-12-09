import pysam
import pandas as pd 
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import os
from contextlib import redirect_stderr


def extract_sequence_from_fasta_string(fasta_entry_string):
    """Extracts the sequence part from a multi-line FASTA string."""
    
    # Split the string into individual lines
    lines = fasta_entry_string.split('\n')
    
    # Filter out lines that start with '>' (the header)
    # and strip any leading/trailing whitespace
    sequence_lines = [line.strip() for line in lines if not line.startswith('>') and line.strip()]
    
    # Join the sequence lines together into one continuous string
    sequence = "".join(sequence_lines)
    
    return sequence

def get_insert(table, bam, output_fasta ,insert_size_nt=93):

    nctas = pd.read_csv(table, sep='\t')
    
    ncta_records = []
    nr = 0
    
    for index, row in nctas.iterrows():

        nr = nr + 1

        insert = row['NEW_NT']
        chr = row['Chr']
        start = row['Peptide_START']
        end = row['Peptide_STOP']
        transcript = row['Transcript']
        snp = row['SNP']
        annotation = row['Annotation']

        is_missing = pd.isna(snp)

        is_empty_string = (snp == "")

        if is_missing or is_empty_string:
            snp = 'no'
            
        else:
            snp = ''

        length_insert = len(insert)

        flank = insert_size_nt - length_insert
        half_flank = flank // 2
        flank_left = half_flank  - (half_flank % 3)
        flank_right = half_flank  + (-half_flank % 3)


        start_minigene = start - flank_left +1
        end_minigene = end + flank_right

        region = f"{chr}:{start_minigene}-{end_minigene}"

        fasta_entry = pysam.samtools.consensus("-r",region,
                                        "-f","FASTA",
                                        "-d","10",
                                        "--call-fract","0.5",
                                        #"-o", output_fasta,
                                        bam,
                                        _stdout=True                              
                                        )

        sequence = extract_sequence_from_fasta_string(fasta_entry)
        coding_dna = Seq(sequence)

        aa_sequence = coding_dna.translate()

        record_id = f'ncTSA_minigenie_{nr}_{chr}:{start_minigene}-{end_minigene}'
        record_description = f'ncTSA_of_{transcript}_with_{snp}_mutation_originating_from_{annotation}'



        ncta_records.append(SeqRecord(Seq(aa_sequence),id=record_id, description=record_description))

    return ncta_records


records = get_insert(table ='/data/projects/2024/DART2OS/new_structure/results/DART2OS/DART2OS_01/neoantigens/NovumRNA/Final_MHCI/DART2OS_01_MET1_final_class_I_prediction.tsv',
           bam = '/data/projects/2024/DART2OS/new_structure/results/DART2OS/DART2OS_01/neoantigens/NovumRNA/intermediate_results/02_alignment/DART2OS_01_MET1_Aligned.sortedByCoord.out.bam',
           output_fasta = '/data/scratch/gronauer/tests/minigenie/test_NCTSA_extraction')

print(records)