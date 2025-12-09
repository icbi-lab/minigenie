from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from Bio import SeqIO
import pandas as pd
import os
from miniGENIE import process_fusions
from Bio.Data import CodonTable
from collections import defaultdict
from miniGENIE import singleton

class slidingWindow():

    def __init__(self):

        self.config = singleton.SharedConfig()
        self.args = self.config.args
        self.workdir = f'{os.path.abspath(self.config.workdir)}/'

    
    def apply_window(self, sequence, id, desc):
            
        records = []

        start = 0
        end = len(sequence) - self.args.insert_length + 1

        if len(sequence) > self.args.insert_length:

            for i, start in enumerate(range(start, end, self.args.step_size), start=0):
                #print(sequence)
                #print(start)
                window_seq = sequence[start:start + self.args.insert_length]
                #print(window_seq)
                window_id = f"{id}.{i:02d}"

                records.append(SeqRecord(Seq(window_seq), id=window_id, description=desc))
            
            #print(records)
        
        return records
            


    
    def apply_sliding_window(self,record,window_size, step_size, label = None, blast_seq=False):

        """
        Apply a sliding window to a sequence and generate multiple SeqRecords.

        Parameters:
            record (SeqRecord): The input SeqRecord.
            window_size (int): The size of the sliding window.
            step_size (int): The step size for the sliding window.

        Returns:
            list of SeqRecord: A list of SeqRecord objects generated from the sliding window.
        """




        records = []
        sequence = str(record.seq).upper()  # Ensure uppercase sequences
        window_size = int(window_size)
        step_size = int(step_size)



        flanking_sequence_left = self.args.insert_length // 2
        
        if blast_seq == False:

            start = 0
            end = len(sequence) - window_size + 1
            
            if len(sequence) > window_size:
                for i, start in enumerate(range(start, end , step_size), start=0):
                    window_seq = sequence[start:start + window_size]
                    window_id = f"{record.id}.{i:02d}"
                    records.append(SeqRecord(Seq(window_seq), id=window_id, description=record.description))
            else:
                # For sequences shorter than the window size, retain the full sequence
                records.append(SeqRecord(Seq(sequence), id=record.id, description=record.description))
        
        if blast_seq == True:

            start = flanking_sequence_left - window_size + 1

            for i, start in enumerate(range(start, len(sequence) - window_size + step_size, step_size), start=0):

                window_seq = sequence[start:start + window_size]
                window_id = f"{record.id}.{label}.{i:02d}"
                records.append(SeqRecord(Seq(window_seq), id=window_id, description=record.description))

            
        return records
        
    def get_blast_sequences(self, records, output_file, lrange):
        
        """
        Generate sequences for BLAST from input records and write them directly to a file.

        Parameters:
            records (list of SeqRecord): The input SeqRecord objects.
            flank (int): Flanking sequence length.
            target_length_range (range): A range of lengths for the sequences.
            output_file (str): Path to the output FASTA file where sequences will be written.

        Returns:
            None
        """

        
        with open(output_file, "w") as out_handle:
            for record in records:
                if 'fusion' not in record.id:
                    # Non-fusion records
                    for i in lrange:
                        blast_records = self.apply_sliding_window(
                            record=record,
                            window_size=i,
                            label=f'for_blast_length{i}',
                            step_size=1,
                            blast_seq=True
                        )
                        SeqIO.write(blast_records, out_handle, "fasta")
                elif 'fusion' in record.id and 'in-frame' in record.description:
                    # In-frame fusion records
                    for i in lrange:
                        blast_records = self.apply_sliding_window(
                            record=record,
                            window_size=i,
                            label=f'for_blast_length{i}',
                            step_size=1,
                            blast_seq=True
                        )
                        SeqIO.write(blast_records, out_handle, "fasta")
                elif 'fusion' in record.id and 'out-of-frame' in record.description:
                    # Out-of-frame fusion records
                    for i in lrange:
                        blast_records = self.apply_sliding_window(
                            record=record,
                            window_size=i,
                            label=f'for_blast_length{i}',
                            step_size=1,
                            blast_seq=True
                        )
                        SeqIO.write(blast_records, out_handle, "fasta")



class process_sequences():

    def __init__(self):
        
        self.config = singleton.SharedConfig()
        self.args = self.config.args
        self.workdir = self.config.workdir
    
    @staticmethod
    def parse_pepmatch_hits(pep_hits):

        pep_hits_df = pep_hits[['Query ID','Matched Sequence','Gene','Mismatches']]
        pep_hits_df['Query ID'] = pep_hits_df['Query ID'].str.replace(r'\.for_blast.*', '', regex=True)

        pep_hits_df = pep_hits_df.drop_duplicates(subset=['Query ID','Gene'], keep='first')

        pep_hits_df.dropna(subset=['Matched Sequence'], inplace=True)

        return pep_hits_df
    
    
    def fill_minigenes(self, sequence, stop="TAA",filler_sequence='AC'):

        seq_length = len(sequence)


        if seq_length == int(self.args.insert_length) * 3:
            return sequence
        
        else:
            frame_offset = seq_length % 3
            if frame_offset != 0:
                sequence = sequence[:-(frame_offset)]
            
            sequence += stop

            remaining_length = 93 - len(sequence)

            if remaining_length <= 0:

                return sequence
            
            else:

                full_filler = (filler_sequence * ((remaining_length + len(filler_sequence) - 1) // len(filler_sequence)))[:remaining_length]

                padded_sequence = sequence + Seq(full_filler)

                return padded_sequence
            

    
    def codon_optimization(self,sequence):

        # Codon usage table for human genes (source: Kazusa codon usage database)
        human_codon_usage = {
            "TTT": 0.17, "TTC": 0.23, "TTA": 0.07, "TTG": 0.13,
            "CTT": 0.13, "CTC": 0.20, "CTA": 0.07, "CTG": 0.40,
            "ATT": 0.15, "ATC": 0.25, "ATA": 0.07, "ATG": 0.22,
            "GTT": 0.11, "GTC": 0.18, "GTA": 0.07, "GTG": 0.35,
            "TCT": 0.16, "TCC": 0.19, "TCA": 0.12, "TCG": 0.05,
            "CCT": 0.17, "CCC": 0.21, "CCA": 0.17, "CCG": 0.07,
            "ACT": 0.13, "ACC": 0.21, "ACA": 0.14, "ACG": 0.06,
            "GCT": 0.18, "GCC": 0.28, "GCA": 0.16, "GCG": 0.08,
            "TAT": 0.12, "TAC": 0.18, "TAA": 0.01, "TAG": 0.01,
            "CAT": 0.12, "CAC": 0.19, "CAA": 0.12, "CAG": 0.39,
            "AAT": 0.17, "AAC": 0.24, "AAA": 0.24, "AAG": 0.36,
            "GAT": 0.22, "GAC": 0.25, "GAA": 0.29, "GAG": 0.41,
            "TGT": 0.10, "TGC": 0.14, "TGA": 0.01, "TGG": 0.13,
            "CGT": 0.05, "CGC": 0.11, "CGA": 0.06, "CGG": 0.11,
            "AGT": 0.12, "AGC": 0.19, "AGA": 0.11, "AGG": 0.12,
            "GGT": 0.10, "GGC": 0.22, "GGA": 0.11, "GGG": 0.17
        }

        optimized_sequence = ""        
        current_codon = ""

        for i in range(0, len(sequence), 3):
            current_codon = sequence[i:i+3]
            if len(current_codon) == 3:
                try:
                    # Get all synonymous codons
                    synonymous_codons = [codon for codon, _ in human_codon_usage.items() if Seq(codon).translate() == Seq(current_codon).translate()]
                    # Find the codon with the highest usage frequency
                    best_codon = max(synonymous_codons, key=lambda codon: human_codon_usage[codon])
                    optimized_sequence += best_codon
                except:
                    optimized_sequence += current_codon

        return optimized_sequence
    
class backtranslation():

    def __init__(self):
        
        self.table = CodonTable.unambiguous_dna_by_name["Standard"]

    def back_translate(self, pep, seq):
        """
        Back-translate a peptide sequence into a nucleotide sequence.

        Parameters:
            pep (str): The peptide sequence.
            seq (str): The original sequence (used for validation).

        Returns:
            str: The back-translated nucleotide sequence.
        """
        seq = Seq(seq)
        dna_seq = ""
        for aa in pep:
            if aa == "*":  # Handle stop codon explicitly
                dna_seq += "TAA"
            else:
                for cd, a_ac in self.table.forward_table.items():
                    if a_ac == aa:
                        dna_seq += cd
                        break
        #print('finished backtranslation')

        return dna_seq

    def apply_back_translation(self, records):
        """
        Apply back-translation to a list of SeqRecord objects.

        Parameters:
            records (list of SeqRecord): The input SeqRecord objects.

        Returns:
            list of SeqRecord: A list of back-translated SeqRecord objects.
        """
        translated_records = []

        for record in records:
            translated_sequence = self.back_translate(str(record.seq), str(record.seq))

            translated_record = SeqRecord(
                Seq(translated_sequence),
                id=record.id,
                description=record.description)
            
            translated_records.append(translated_record)
        
        return translated_records
