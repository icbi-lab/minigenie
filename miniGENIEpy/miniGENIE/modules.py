import pandas as pd
from Bio.SeqRecord import SeqRecord
from miniGENIE import singleton
from Bio import SeqIO
from miniGENIE import process_fusions
from miniGENIE import process_sequences
import logging
from miniGENIE import fasta_handler
from concurrent.futures import ThreadPoolExecutor
import os 
from miniGENIE import filter as filters
from Bio.Seq import Seq
import copy
import random
import importlib.resources
from itertools import chain
import re
import os
import numpy as np
from time import sleep
from pepmatch import Preprocessor, Matcher

def safe_translate(nt_seq):
    """
    A helper function to safely translate a nucleotide sequence.
    Assumes the input is NOT 'Failed' or NaN based on the numpy.where check.
    """
    try:
        # Use str(Seq(nt_seq).translate()) to get the AA string
        return str(Seq(nt_seq).translate())
    except Exception as e:
        # Catch unexpected translation errors (e.g., non-ATGC characters)
        # You can log this error if needed. For now, return an empty string.
        # print(f"Translation error on sequence: {nt_seq}. Error: {e}")
        return ''

class minigenes():

    def __init__(self, samplesheet, sample_id):

        self.config = singleton.SharedConfig()
        self.args = self.config.args
        self.workdir = f'{os.path.abspath(self.config.workdir)}/'
        self.sliding_window = process_sequences.slidingWindow()

        if samplesheet is not None:

            self.fusion_table = samplesheet.loc[samplesheet['sample_id'] == sample_id, 'fusion_table'].values[0] if 'fusion_table' in samplesheet.columns else None
            self.splice_site_fasta = samplesheet.loc[samplesheet['sample_id'] == sample_id, 'splice_site_fasta'].values[0] if 'splice_site_fasta' in samplesheet.columns else None
            self.expression = samplesheet.loc[samplesheet['sample_id'] == sample_id, 'expression_table'].values[0] if 'expression_table' in samplesheet.columns else None
        
        else:
            raise ValueError("Error: Required samplesheet not found.")
        
        if self.args.insert_length < (2*self.args.flank):

            self.crop = self.args.flank - (self.args.insert_length // 2) 
        
        elif self.args.insert_length == (2*self.args.flank):

            self.crop = 0
        
        elif self.args.insert_length > (2*self.args.flank):

            raise ValueError("Error: 5' flanking region of insert to short for generating minnigenes with the rewired insert size")
        



    def generate_splice_site_minigenes(self):


        fasta_records = list(SeqIO.parse(self.splice_site_fasta, "fasta"))

        splice_site_minigenes = []
        
        for record in fasta_records:

            sequence = str(record.seq).upper()
            record_id = "Splicesite_" + record.id

            record_description = record.description

            sequence = sequence[self.crop:]

            if len(sequence) > self.args.insert_length:

                minigenes = self.sliding_window.apply_window(sequence,record_id,record_description)

                splice_site_minigenes.extend(minigenes)
            
            else:

                splice_site_minigenes.append(SeqRecord(Seq(sequence),id=record_id, description=record_description))

        return splice_site_minigenes
    
    
    def generate_snp_minigenes(self,fasta):

        left_crop = self.crop 
        right_crop = left_crop+self.args.insert_length

        #print(left_crop)
        #print(right_crop)

        fasta_records = list(SeqIO.parse(fasta, "fasta"))

        snp_minigenes = []
        
        for record in fasta_records:

            sequence = str(record.seq).upper()
            record_id =record.id
            
            record_description = record.description

            if 'missense' in record.id:

                left_crop = self.crop 
                right_crop = left_crop+self.args.insert_length

                sequence = sequence[left_crop:right_crop]
                
                

                snp_minigenes.append(SeqRecord(Seq(sequence),id=record_id, description=record_description))

            else:
                #print(f'Sequence = {record_id}')
                #print(f'Length raw sequence {len(sequence)}')
                sequence = sequence[left_crop:]
                #print(f'Length cropt sequence {len(sequence)}')
                #print(sequence)
                if len(sequence) > self.args.insert_length:

                    minigenes = self.sliding_window.apply_window(sequence,record_id,record_description)
                    #print(minigenes)
                    snp_minigenes.extend(minigenes)
            
                else:

                    snp_minigenes.append(SeqRecord(Seq(sequence),id=record_id, description=record_description))


        return snp_minigenes
    

    
    def generate_fusion_minigenes(self):

        fusion_records, ref_fusion, fusion_df = process_fusions.from_fusions(self.fusion_table)

        return fusion_records, ref_fusion, fusion_df
            

    def generate_wt_minigenes(self,fasta):


        fasta_records = list(SeqIO.parse(fasta, "fasta"))

        wt_minigenes = []

        for record in fasta_records:

            sequence = str(record.seq).upper()
            record_id =record.id
            
            record_description = record.description

            left_crop = self.crop
            right_crop = left_crop+self.args.insert_length

            sequence = sequence[left_crop:right_crop]
        
            wt_minigenes.append(SeqRecord(Seq(sequence),id=record_id, description=record_description))

        return wt_minigenes

    def generate_constructs(self,records,stop_codon = 'TAA',flank_left='GTGAGCGCGTCTCCAATG',flank_right='TAAGGGAGACG'):

        if self.args.barcodes:

            barcodes_file = self.args.barcodes
            with open(barcodes_file, "r") as f:
                barcodes = [line.strip() for line in f if line.strip()]
        
        else:

            with importlib.resources.open_text("generate_minigenes.data", "barcodes.txt") as f:
                barcodes = [line.strip() for line in f if line.strip()]

        
        random.shuffle(barcodes)

        if len(barcodes) < len(records) * 2:
            raise ValueError("Not enough barcodes to assign a unique one to each record.")
        
        duplicates = set([barcode for barcode in barcodes if barcodes.count(barcode) > 1])

        if len(duplicates) > 0:
            raise ValueError(f"The following barcodes are duplicated: {', '.join(duplicates)}")



        if self.args.motiv_filter:
            df = pd.read_csv(self.args.motiv_filter)
            motifs = df['Sequence'].tolist()
        
        motifs = []
        constructs = []
        used_barcodes = set()



        for i, record in enumerate(records):
            sequence = str(record.seq)
            description = record.description

            for application in range(2):  # Apply twice per record
                barcode = None
                for candidate in barcodes:
                    # Ensure the barcode is unused and passes motif filtering
                    seq_with_barcode = sequence + stop_codon + candidate
                    if candidate not in used_barcodes and not any(motif in seq_with_barcode for motif in motifs):
                        barcode = candidate
                        break

                if not barcode:
                    seq_with_no_barcode = sequence + stop_codon
                    new_record = copy.deepcopy(record)
                    new_record.seq = Seq(seq_with_no_barcode)
                    new_record.description = f"{description} no_suitable_barcode_found"
                    print(f'No barcode is matching to {new_record}')
                    constructs.append(new_record)
                    
                else:

                    used_barcodes.add(barcode)

                        # Create augmented sequence
                    seq_with_barcode = flank_left + sequence + stop_codon + barcode + flank_right

                        # Create a new record
                    new_record = copy.deepcopy(record)
                    new_record.seq = Seq(seq_with_barcode)
                    new_record.description = f"{description} Barcode_{barcode}"
                        #print(new_record)
                    with open(f'{self.workdir}/Construct_records.txt', 'a') as f:
                        f.write(f">{new_record.seq}, {new_record.id}, {new_record.description}\n")
                    constructs.append(new_record)

        barcode_counts = {}
        for construct in constructs:
            description = construct.description
            if "Barcode_" in description:
                barcode = description.split("Barcode_")[-1]
                barcode_counts[barcode] = barcode_counts.get(barcode, 0) + 1

        duplicates = [barcode for barcode, count in barcode_counts.items() if count > 1]
        if duplicates:
            raise ValueError(f"Duplicate barcodes found: {duplicates}")
        
        unused_barcodes = [barcode for barcode in barcodes if barcode not in used_barcodes]
        
        return constructs, unused_barcodes



    
class checkpeptides():

    def __init__(self):
            
        self.config = singleton.SharedConfig()
        self.args = self.config.args
        self.workdir = f'{os.path.abspath(self.config.workdir)}/'

    
    def generate_pep_sequences(self, minigenes, sample_name):

        if not self.args.blast_peptide_length:
            lrange = range(8, 11 + 1)

        else:

            try:
                start, end = map(int, self.args.blast_peptide_length.split(','))
                lrange = range(start, end + 1)
            
            except ValueError:
                logging.error("Invalid format for --blast_peptide_length. Use 'start,end' format.")

        output_file = f'{self.args.workdir}{sample_name}_records_for_blast.fasta'
            

        get_blast_seq = process_sequences.slidingWindow()

        get_blast_seq.get_blast_sequences(records=minigenes, output_file=output_file, lrange=lrange)

        return output_file
    
    
    def check_peptides(self, pep_file):
        Preprocessor(self.args.ref_prot).sql_proteome(k=5)

        # Initialize the Matcher for an exact search (0 mismatches)
        matcher = Matcher(
            query=pep_file,
            proteome_file=self.args.ref_prot,
            max_mismatches=0,
            k=5
        )

        # Run the search and get results
        results_df = matcher.match()

        return results_df
    

class filtering:

    def __init__(self):
            
        self.config = singleton.SharedConfig()
        self.args = self.config.args
        self.workdir = f'{os.path.abspath(self.config.workdir)}/'


    def filter_and_backtranslate_minigenes(self,records):

        filtered_and_optimized_records = []
        sequenceProcessor = process_sequences.process_sequences()
        backtranslator = process_sequences.backtranslation()


        nt_records = backtranslator.apply_back_translation(records)
        

        
        
        if self.args.optimize_codon or self.args.motiv_filter:

            if self.args.motiv_filter:
                

                df = pd.read_csv(self.args.motiv_filter)
                motifs = df['Sequence'].tolist()

            for record in nt_records:

                new_record = copy.deepcopy(record)
                sequence = str(new_record.seq)

                #print(sequence)
                
                if self.args.optimize_codon:

                    #logging.info(f"Executin codon optimization")
                    
                    sequence = sequenceProcessor.codon_optimization(sequence)
                
                                
                if self.args.motiv_filter:
                    
                    #logging.info(f"Filter sequences")
                    sequence, note = filters.filter_unfavorable_sequences(sequence, motifs=motifs)

                

                it = 0
                #logging.info(f"Process Short Sequences")
                    
                it = it + 1

                

                seq_new = sequenceProcessor.fill_minigenes(sequence=sequence)
                #print('return_seq')
                #print(seq_new)
                new_record.seq = seq_new
                new_record.description = new_record.description + note

                #logging.info(f"Finished Short Sequence processing")

                filtered_and_optimized_records.append(new_record)

            logging.info(f"Finisched Filtering and optimization")

            return filtered_and_optimized_records

            
        
        else:

            it = 0
            logging.info(f"Process Short Sequences")
            for record in nt_records:

                it = it + 1

                sequence = str(record.seq)

                seq_new = sequenceProcessor.fill_minigenes(sequence=sequence)

                record.seq = seq_new

            return nt_records
      
       
class output_generator():

    def __init__(self,samplesheet):

        self.config = singleton.SharedConfig()
        self.args = self.config.args
        self.workdir = f'{os.path.abspath(self.config.workdir)}/'
        self.samplesheet = samplesheet
        self.output_dir = self.args.output_dir
        
    @staticmethod
    def some_logic(value, df):
        return value in df["ID"].values
    
    def make_minigene_df(self,fasta,sample_id,fusion_df,unused_barcodes,expression_df=None,flank_left='GTGAGCGCGTCTCCAATG',flank_right='TAAGGGAGACG'):

        def extract_barcode(desc):
            if desc and '_' in desc:
                return desc.rsplit('_', 1)[-1]
            return desc
        
        def extract_gene1(id_str):
            if id_str.startswith("fusion_"):
                match = re.search(r'^fusion_(.*?)_', id_str)
            elif id_str.startswith("Splicesite_"):
                match = re.search(r'^Splicesite_(.*?)\.ENST', id_str)
            else:
                parts = id_str.split('.')
                if len(parts) >= 2:
                    return parts[1]
                return None
            return match.group(1) if match else None

        mt_records = []
        for record in SeqIO.parse(fasta, "fasta"): 
            if record.id.startswith("MT") or record.id.startswith("Splicesite_") or record.id.startswith('ncTSA'):
                record.name = record.id.replace("MT.","").replace("MT_", "")
                if re.search(r'\.\d{2}$', record.name):
                    record.name = re.sub(r'\.\d{2}$', '', record.name)
                mt_records.append(record)
        #print(mt_records)
        wt_records = []
        
        for record in SeqIO.parse(fasta, "fasta"):
            if record.id.startswith("WT_1") or record.id.startswith("WT.") or record.id.startswith("WT_2"):
                record.name = record.id.replace("WT.","").replace("WT_1_","").replace("WT_2_","")
                wt_records.append(record)

        ref2_records = []
        for record in SeqIO.parse(fasta, "fasta"): 
            if record.id.startswith("WT_2"):
                record.name = record.id.replace("WT_2_","")
                ref2_records.append(record)

        df = pd.DataFrame(
        {
            "ID": [record.id for record in mt_records],
            "Name": [record.name for record in mt_records],
            "Desc": [record.description for record in mt_records],
            "Sequence": [str(record.seq) for record in mt_records],
        }
        )
        
        df[['Description','Barcodes']] = df['Desc'].str.split('Barcode_',expand=True)
        df.drop(columns=['Desc'], inplace=True)

        df['Note'] = df['Description'].str.contains(
            'Failed to remove unfavorable patterns from sequence', 
            na=False
        ).map({True: 'Failed to remove unfavorable patterns from sequence', False: ''})
        df['Description'] = df['Description'].str.replace('Failed to remove unfavorable patterns from sequence', '', regex=False)
        df['Barcode_Label'] = df.groupby('Description').cumcount() + 1
        df['Barcode_Label'] = 'Barcode ' + df['Barcode_Label'].astype(str)

        df1 = pd.DataFrame(
        {
            "ID": [record.id for record in wt_records],
            "Name": [record.name for record in wt_records],
            "Desc": [record.description for record in wt_records],
            "Sequence": [str(record.seq) for record in wt_records],

        }
        )
        #print(df1)
        #print(df1['Desc'])

        df1[['Description','Barcodes']] = df1['Desc'].str.split('Barcode_',expand=True)
        df1.drop(columns=['Desc'], inplace=True)
        df1['Barcode_Label'] = df1.groupby('Description').cumcount() + 1
        df1['Barcode_Label'] = 'Barcode ' + df1['Barcode_Label'].astype(str)

        #df["IDx"] = df["ID"].str.replace("MT_", "" ).str.replace("MT.", "")

        #df["IDx"] = df["IDx"].apply(
        #    lambda x: x.split('.', 1)[0] if "fusion" in x else x
            
        #)

        #def remove_dot_number(input_string):
        #    return re.sub(r'\.\d+$', '', input_string)
        
        #df["IDx"] = df["IDx"].apply(remove_dot_number)
        

        df.to_csv(f'{self.args.output_dir}{sample_id}_minigene_constructs_debugg1.tsv', index=False, sep="\t")
        #df1.to_csv(f'{self.args.output_dir}{sample_id}_minigene_constructs_debugg2.csv', index=False)

        for i1, row1 in df.iterrows():
            
            for i2, row2 in df1.iterrows():
            
                if row1["Name"] in row2["ID"] and row1["Barcode_Label"] == row2["Barcode_Label"]:

                    if "WT_1" in row2['ID']:

                        df.at[i1,'ref1_sequence'] = row2["Sequence"]
                        df.at[i1,'ref1_barcode'] = row2["Barcodes"]
                        df.at[i1,'ref1_Barcode_Label'] = row2["Barcode_Label"]
                
                    elif "WT_2" in row2['ID']:

                        df.at[i1,'ref2_sequence'] = row2["Sequence"]
                        df.at[i1,'ref2_barcode'] = row2["Barcodes"]
                        df.at[i1,'ref2_Barcode_Label'] = row2["Barcode_Label"]
                    
                    elif "WT." in row2['ID']:

                        df.at[i1,'ref1_sequence'] = row2["Sequence"]
                        df.at[i1,'ref1_barcode'] = row2["Barcodes"]
                        df.at[i1,'ref1_Barcode_Label'] = row2["Barcode_Label"]
        #print(df)
        df.to_csv(f'{self.args.output_dir}{sample_id}_minigene_constructs_debugg2.tsv', index=False, sep="\t")

        blast_hits = pd.read_csv(f'{self.args.workdir}{sample_id}Filtered_pepmatch_results.csv',sep=",")   
        hits = blast_hits['Query ID'].to_list()

        df['blast_hit'] = df['ID'].apply(lambda x: 'yes' if any(x in hit for hit in hits) else 'no')

        df['gene_1'] = df['ID'].apply(lambda x: 
            pd.Series(x).str.extract(r'MT\..*?\.(.*?)\.ENST').dropna().squeeze()
            if 'MT.' in x else 
            pd.Series(x).str.extract(r'fusion_(.*?)_').dropna().squeeze()
            if 'fusion_' in x else 
            pd.Series(x).str.extract(r'Splicesite_(.*?)\.ENST').dropna().squeeze()
            if 'Splicesite_' in x else None
        )

        df['gene_2'] = df['ID'].str.extract(
            r'fusion_(?:[^_]*_){1,2}([^_\.]*)'
        )
        
        if expression_df is None:

            expression = self.samplesheet.loc[self.samplesheet['sample_id'] == sample_id, 'expression_table'].values[0] if 'expression_table' in self.samplesheet.columns else None

        else: expression = expression_df
       
        if expression is not None:
        
            expression_df = pd.read_csv(expression,sep='\t')
            expression_df.columns = expression_df.columns.str.lower().str.strip().str.replace('.', '', regex=False)

            def match_expression(id_value):
                for geneid, tpm in zip(expression_df['geneid'], expression_df['tpm']):
                    if geneid == id_value:  # Check if 'geneid' is part of the 'ID'
                        return tpm
                return None  # Return None if no match found

            df['TPM_gene1'] = df['gene_1'].apply(match_expression)
            df['TPM_gene2'] = df['gene_2'].apply(match_expression)

        else:
            df['Expression(TPM)'] = None
        
        if fusion_df is not None:

            def match_fusion(id_value):
                for idx, row in fusion_df.iterrows():
                    if f'{idx}_fusion' in id_value:
                        return row[['split_reads1', 'split_reads2', 'discordant_mates', 'coverage1', 'coverage2']].tolist()
                return [None, None, None, None, None]  # No match found

            fusion_data = df['ID'].apply(match_fusion)
            fusion_columns = ['split_reads1', 'split_reads2', 'discordant_mates', 'coverage1', 'coverage2']
            fusion_df1 = pd.DataFrame(fusion_data.tolist(), columns=fusion_columns)
            df = pd.concat([df, fusion_df1], axis=1)
        else:
            df[['split_reads1', 'split_reads2', 'discordant_mates', 'coverage1', 'coverage2']] = None

        left_cut = len(flank_left)
        right_cut = 3 + 8 + len(flank_right)

        df['93nt_sequence'] = df['Sequence'].str[left_cut : -right_cut]
        df['ref1_93nt_sequence'] = df['ref1_sequence'].str[left_cut : -right_cut]
        df['ref2_93nt_sequence'] = df['ref2_sequence'].str[left_cut : -right_cut]


        # Apply the logic using numpy.where
        df['31aa_sequence'] = np.where(
            # --- CONDITION: Check for 'Failed' or NaN ---
            # 1. Check if the string CONTAINS 'Failed' (case-sensitive)
            (df['93nt_sequence'].str.contains('Failed', na=False)) |
            # 2. Check if the value is NaN
            (df['93nt_sequence'].isna()),
            
            # --- THEN: (If Failed or NaN) ---
            # Set the AA sequence to an empty string.
            '',
            
            # --- ELSE: (If valid sequence) ---
            # Apply the safe_translate function to the remaining rows.
            df['93nt_sequence'].apply(safe_translate)
)

        df['ref1_31aa_sequence'] = df['ref1_93nt_sequence'].apply(lambda x: str(Seq(x).translate())if pd.notna(x) else None)
        df['ref2_31aa_sequence'] = df['ref2_93nt_sequence'].apply(lambda x: str(Seq(x).translate())if pd.notna(x) else None)

        df = df.sort_values(by=df.columns[0])

        df.to_csv(f'{self.args.output_dir}{sample_id}_minigene_constructs_debugg4..tsv', index=False, sep='\t')

        df['ref1_93nt_sequence_1'] = df['ref1_93nt_sequence'].where(df.groupby(df['ref1_93nt_sequence']).cumcount() < 2, np.nan)
        df['ref2_93nt_sequence_1'] = df['ref2_93nt_sequence'].where(df.groupby(df['ref2_93nt_sequence']).cumcount() < 2, np.nan)
        df = df[df.groupby('93nt_sequence').cumcount() < 2]

        df.to_csv(f'{self.args.output_dir}{sample_id}_minigene_constructs_debugg5..tsv', index=False, sep='\t')

        unused_barcodes_ref1 = df.loc[df['ref1_93nt_sequence'].isna(), 'ref1_barcode'].tolist()
        unused_barcodes_ref2 = df.loc[df['ref2_93nt_sequence'].isna(), 'ref2_barcode'].tolist()

        df.loc[df['ref1_93nt_sequence_1'].isna(), 'ref1_barcode'] = np.nan
        df.loc[df['ref2_93nt_sequence_1'].isna(), 'ref2_barcode'] = np.nan
        df.loc[df['ref1_93nt_sequence_1'].isna(), 'ref1_sequence'] = np.nan
        df.loc[df['ref2_93nt_sequence_1'].isna(), 'ref2_sequence'] = np.nan

        columns_to_fill = ['ref1_31aa_sequence','ref1_93nt_sequence_1','ref1_barcode','ref1_sequence']

        condition_column = 'ref1_Barcode_Label'

        for col in columns_to_fill:
            values = df[col].tolist()
            condition = df[condition_column].tolist()
            last_vals = []
            result = []
            nan_counter = 0#

            for val, cond in zip(values, condition):
                if not pd.isna(val):
                    last_vals.append(val)
                    if len(last_vals) > 2:
                        last_vals = last_vals[-2:]
                    result.append(val)
                    nan_counter = 0
                else:
                    if not pd.isna(cond) and len(last_vals) == 2:
                        filler = last_vals[nan_counter % 2]
                        result.append(filler)
                        nan_counter += 1
                    else:
                        result.append(np.nan)

            df[col] = result

        columns_to_fill = ['ref2_31aa_sequence','ref2_93nt_sequence_1','ref2_barcode','ref2_sequence']
        df.to_csv(f'{self.args.output_dir}{sample_id}_minigene_constructs_debugg6.tsv', index=False, sep='\t')
        condition_column = 'ref2_Barcode_Label'

        for col in columns_to_fill:
            values = df[col].tolist()
            condition = df[condition_column].tolist()
            last_vals = []
            result = []
            nan_counter = 0

            for val, cond in zip(values, condition):
                if not pd.isna(val):
                    last_vals.append(val)
                    if len(last_vals) > 2:
                        last_vals = last_vals[-2:]
                    result.append(val)
                    nan_counter = 0
                else:
                    if not pd.isna(cond) and len(last_vals) == 2:
                        filler = last_vals[nan_counter % 2]
                        result.append(filler)
                        nan_counter += 1
                    else:
                        result.append(np.nan)#

            df[col] = result

        df.to_csv(f'{self.args.output_dir}{sample_id}_minigene_constructs_debugg7.tsv', index=False, sep='\t')
        df1.to_csv(f'{self.args.output_dir}{sample_id}_minigene_constructs_debugg.csv')
        df  = df[['ID','Sequence','93nt_sequence','31aa_sequence','Description','Note','Barcodes','Barcode_Label','ref1_sequence','ref1_93nt_sequence','ref1_31aa_sequence','ref1_barcode','ref1_Barcode_Label','ref2_sequence','ref2_93nt_sequence','ref2_31aa_sequence','ref2_barcode','ref2_Barcode_Label','blast_hit','gene_1','gene_2','TPM_gene1','TPM_gene2','split_reads1','split_reads2','discordant_mates','coverage1','coverage2']]
        df.to_csv(f'{self.args.output_dir}{sample_id}_minigene_constructs.tsv', index=False, sep='\t')

        df1 = df[['ID','Sequence','ref1_sequence','ref2_sequence']].copy()


        def get_combined_ids(df, col):
            seq_to_ids = {}
            for seq, group in df.groupby(col):
                if pd.notna(seq) and len(group) > 1:
                    seq_to_ids[seq] = '&'.join(sorted(group['ID']))
            return seq_to_ids

        # Process ref1_sequence
        ref1_map = get_combined_ids(df1, 'ref1_sequence')
        #print(ref1_map)
        df1['ID_ref1'] = df1.apply(
            lambda row: ref1_map.get(row['ref1_sequence'], row['ID']) if pd.notna(row['ref1_sequence']) else '',
            axis=1
        )
        df1['ID_ref1'] = df1['ID_ref1'].where(df1.groupby(df1['ID_ref1']).cumcount() < 2, np.nan)


        # Replace duplicate ref1 values (except first) with NaN
        df1['ref1_sequence'] = df1['ref1_sequence'].where(~df1.duplicated(subset=['ref1_sequence']), np.nan)

        # Process ref2_sequence
        ref2_map = get_combined_ids(df1, 'ref2_sequence')
        df1['ID_ref2'] = df1.apply(
            lambda row: ref2_map.get(row['ref2_sequence'], row['ID']) if pd.notna(row['ref2_sequence']) else '',
            axis=1
        )
        df1['ID_ref2'] = df1['ID_ref2'].where(df1.groupby(df1['ID_ref2']).cumcount() < 2, np.nan)

        # Replace duplicate ref2 values (except first) with NaN
        df1['ref2_sequence'] = df1['ref2_sequence'].where(~df1.duplicated(subset=['ref2_sequence']), np.nan)

        df1 = df1[['ID','Sequence','ID_ref1','ref1_sequence','ID_ref2','ref2_sequence']]
        
        columns = [
            "ID", "Description", "Sequence", "Barcodes", "Barcode_Label",
            "ref1_sequence", "ref1_barcode", "ref1_Barcode_Label", "ref2_sequence",
            "ref2_barcode", "ref2_Barcode_Label", "blast_hit", "gene_1", "gene_2",
            "TPM_gene1", "TPM_gene2", "split_reads1", "split_reads2",
            "discordant_mates", "coverage1", "coverage2"
        ]

        descriptions = [
            "Unique identifier for the SNP or fusion, including metadata about the genomic position and associated genes.",
            "Detailed metadata, including the genomic position of the fusion breakpoint and information on barcode suitability for minigene constructs.",
            "Nucleotide sequence of the mutated minigene constructs.",
            "Barcode sequences used for identifying the minigene constructs.",
            "Specifies the barcode number when multiple barcodes are assigned to a single minigene sequence.",
            "Nucleotide sequence of the reference wild-type minigene constructs, or the sequence of the left fusion gene for fusion minigenes.",
            "Barcode sequences used for the wild-type reference minigene constructs.",
            "Specifies the barcode number when multiple barcodes are assigned to wild-type reference minigene sequences.",
            "Nucleotide sequence of the second reference minigene constructs, representing the right fusion gene in the case of in-frame fusions.",
            "Barcode sequences used for the second wild-type reference minigene constructs.",
            "Specifies the barcode number when multiple barcodes are assigned to second wild-type reference minigene sequences.",
            f"Indicates whether any part of the insert sequence has a BLAST hit against the human proteome. See {sample_id}_Filtered_blast_hits.csv for details.",
            "Gene affected by the mutation or, in the case of a fusion, the left fusion gene.",
            "Right fusion gene in the case of a fusion.",
            "log-transformed TPM expression level of the gene affected by the mutation or the left fusion gene in the case of a fusion.",
            "log-transformed TPM expression level of the right fusion gene in the case of a fusion.",
            "Number of split reads supporting the left fusion breakpoint.",
            "Number of split reads supporting the right fusion breakpoint.",
            "Number of discordant mate pairs supporting the fusion event.",
            "Sequence coverage for the left fusion gene.",
            "Sequence coverage for the right fusion gene."
        ]

        # Creating the DataFrame
        description = pd.DataFrame({
            "Column Name": columns,
            "Description": descriptions
        })
        barcodes_mt = df['Barcodes'].tolist()
        barcodes_wt = df['ref1_barcode'].tolist()
        barcodes_wt2 = df['ref2_barcode'].tolist()
        usded_barcodes = barcodes_mt 
        #(+ list(set(barcodes_wt)) + list(set(barcodes_wt2)))
        max_length = max(len(unused_barcodes), len(usded_barcodes), len(barcodes_mt), len(barcodes_wt))

        unused_barcodes.extend([np.nan] * (max_length - len(unused_barcodes)))
        usded_barcodes.extend([np.nan] * (max_length - len(usded_barcodes)))
        barcodes_mt.extend([np.nan] * (max_length - len(barcodes_mt)))
        barcodes_wt.extend([np.nan] * (max_length - len(barcodes_wt)))
        barcodes_wt2.extend([np.nan] * (max_length - len(barcodes_wt2)))

        
        barcodes_df = pd.DataFrame({
            'unused_barcodes': unused_barcodes,
            'MT_barcodes': barcodes_mt,
            'Ref1_barcodes' : barcodes_wt,
            'Ref2_barcodes' : barcodes_wt2
        })

        #if barcodes_df['used_barcodes'].duplicated().any():

        #    raise ValueError(f"Duplicate barcodes found:")



        with pd.ExcelWriter(f'{self.args.output_dir}{sample_id}_minigene_constructs.xlsx') as writer:

            df.to_excel(writer, sheet_name='Minigene Constructs', index=False)
            df1.to_excel(writer, sheet_name='Minigenes_to_order', index=False)
            barcodes_df.to_excel(writer, sheet_name='Barcodes', index=False)
            description.to_excel(writer, sheet_name='Description', index=False)
            

    def make_minigene_df_from_fasta(self,fasta,sample_id,unused_barcodes):


            records = [
                record for record in SeqIO.parse(fasta, "fasta") 
            ]

            df = pd.DataFrame(
            {
                "ID": [record.id for record in records],
                "Description": [record.description for record in records],
                "Sequence": [str(record.seq) for record in records],
            }
        
            )
            #print(df)
            df.rename(columns={'Description': 'Description_old'},inplace=True)
            #print(df['Description_old'])
            df[['Description','Barcodes']] = df['Description_old'].str.split('Barcode_',expand=True)
            df.drop(columns=['Description_old'], inplace=True)
            df['Barcode_Label'] = df.groupby('ID').cumcount() + 1
            df['Barcode_Label'] = 'Barcode ' + df['Barcode_Label'].astype(str)

            
            columns = [
                "ID", "Description", "Sequence", "Barcodes", "Barcode_Label"
            ]

            descriptions = [
                "Unique identifier for the SNP or fusion, including metadata about the genomic position and associated genes.",
                "Detailed metadata, including the genomic position of the fusion breakpoint and information on barcode suitability for minigene constructs.",
                "Nucleotide sequence of the mutated minigene constructs.",
                "Barcode sequences used for identifying the minigene constructs.",
                "Specifies the barcode number when multiple barcodes are assigned to a single minigene sequence.",

            ]

            # Creating the DataFrame
            description = pd.DataFrame({
                "Column Name": columns,
                "Description": descriptions
            })
            barcodes = df['Barcodes'].tolist()
            used_barcodes = barcodes
            #(+ list(set(barcodes_wt)) + list(set(barcodes_wt2)))
            max_length = max(len(unused_barcodes), len(used_barcodes))

            unused_barcodes.extend([np.nan] * (max_length - len(unused_barcodes)))
            used_barcodes.extend([np.nan] * (max_length - len(used_barcodes)))

            
            barcodes_df = pd.DataFrame({
                'unused_barcodes': unused_barcodes,
                'used_barcodes': used_barcodes
            })

            #if barcodes_df['used_barcodes'].duplicated().any():

            #    raise ValueError(f"Duplicate barcodes found:")



            with pd.ExcelWriter(f'{self.args.output_dir}{sample_id}_minigene_constructs.xlsx') as writer:

                df.to_excel(writer, sheet_name='Minigene Constructs', index=False)
                barcodes_df.to_excel(writer, sheet_name='Barcodes', index=False)
                description.to_excel(writer, sheet_name='Description', index=False)
                

        