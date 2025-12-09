import pysam
import pandas as pd 
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from miniGENIE import singleton
import os

def extract_sequence_from_fasta_string(fasta_entry_string):

    lines = fasta_entry_string.split('\n')
    
    sequence_lines = [line.strip() for line in lines if not line.startswith('>') and line.strip()]

    sequence = "".join(sequence_lines)
    
    return sequence

class extract_ncTSAs:

    def __init__(self, samplesheet, sample_id):

        self.config = singleton.SharedConfig()
        self.args = self.config.args
        self.workdir = f'{os.path.abspath(self.config.workdir)}/'

        if samplesheet is not None:

            self.ncTSA_table = samplesheet.loc[samplesheet['sample_id'] == sample_id, 'novumRNA_table'].values[0] if 'novumRNA_table' in samplesheet.columns else None
            self.ncTSA_bam = samplesheet.loc[samplesheet['sample_id'] == sample_id, 'novumRNA_bam'].values[0] if 'novumRNA_bam' in samplesheet.columns else None
         
        else:
            raise ValueError("Error: Required samplesheet not found.")
        
        self.insert_size_nt = self.args.insert_length * 3

    def get_insert(self):

        nctas = pd.read_csv(self.ncTSA_table, sep='\t')
        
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

            flank = self.insert_size_nt - length_insert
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
                                            self.ncTSA_bam,
                                            _stdout=True                              
                                            )

            sequence = extract_sequence_from_fasta_string(fasta_entry)
            coding_dna = Seq(sequence)

            aa_sequence = coding_dna.translate()

            record_id = f'ncTSA_minigenie_{nr}_{chr}:{start_minigene}-{end_minigene}'
            record_description = f'ncTSA_of_{transcript}_with_{snp}_mutation_originating_from_{annotation}'



            ncta_records.append(SeqRecord(Seq(aa_sequence),id=record_id, description=record_description))

        return ncta_records




