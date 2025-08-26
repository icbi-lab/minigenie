import os
import argparse
import re
import copy
import pandas as pd
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Data import CodonTable
from Bio.Data.CodonTable import standard_dna_table



class SequenceProcessor():

    def __init__(self):

        self.table = CodonTable.unambiguous_dna_by_name["Standard"]


    def back_translate_records(self, records):

        translated_records = []
            
        for record in records:
            dna_seq = []
            for aa in str(record.seq):
                if aa == "*":  
                    dna_seq.append("TAA")
                else:
                    for codon, amino in self.table.forward_table.items():
                        if amino == aa:
                            dna_seq.append(codon)
                            break

            translated_record = SeqRecord(
                Seq("".join(dna_seq)),
                id=record.id,
                description=record.description
            )
            translated_records.append(translated_record)
            
        return translated_records
    
    def fill_minigenes(self, sequence, insert_length, stop="TAA",filler_sequence='AC'):

        seq_length = len(sequence)


        if seq_length == int(insert_length):
            return sequence
        
        else:
            frame_offset = seq_length % 3
            if frame_offset != 0:
                sequence = sequence[:-(frame_offset)]
            
            sequence += stop

            remaining_length = insert_length - len(sequence)

            if remaining_length <= 0:

                return sequence
            
            else:

                full_filler = (filler_sequence * ((remaining_length + len(filler_sequence) - 1) // len(filler_sequence)))[:remaining_length]

                padded_sequence = sequence + Seq(full_filler)

                return padded_sequence
            

class Filtering():

    def __init__(self):
        pass

    def filter_unfavorable_sequences(sequence, motifs):

        codon_table = standard_dna_table.forward_table 
        stop_codons = standard_dna_table.stop_codons
        modified_sequence = list(sequence)  

        count = 0
        max_itt = 10000
        
        while count <= max_itt:

            sequence_modified = False 

            for motif in motifs:
                for match in re.finditer(motif, "".join(modified_sequence)):
                    start = match.start()
                    end = match.end()

                    for codon_start in range(start // 3 * 3, end, 3):
                        codon = "".join(modified_sequence[codon_start:codon_start + 3])
                        
                        if len(codon) == 3 and codon not in stop_codons:
                            amino_acid = codon_table.get(codon, None)

                            if amino_acid:

                                synonymous_codons = [
                                    c for c, aa in codon_table.items() if aa == amino_acid
                                ]

                                for synonym in synonymous_codons:
                                    if synonym[:2] == codon[:2] and synonym != codon:
                                        modified_sequence[codon_start + 2] = synonym[2]
                                        sequence_modified = True
                                        count += 1
                                        break

            if not sequence_modified:
                break

        modified_sequence_str = "".join(modified_sequence)
    
        for motif in motifs:
            if re.search(motif, modified_sequence_str):
                return sequence + "Failed to remove unfavorable patterns from sequence"

        if Seq(modified_sequence_str).translate() != Seq(sequence).translate():
            return "Failed to remove unfavorable patterns from sequence"

        return modified_sequence_str

class minigenes():

    def __init__(self):
        
        self.seq_processor = SequenceProcessor()
        self.filtering = Filtering
        
    
    def parse_blast_hits(blast_hits):

        blast_hits = pd.read_csv(blast_hits, sep="\t", header=None, names=["peptide_id", "ref_match_protein_id", "query_len", "align_len", "number_ident", "peptide_seq"])

        def extract_window(pid):
            match = re.search(r'\.(\d{2})$', pid)
            return int(match.group(1)) + 1 if match else 1

        filtered = blast_hits[
            (blast_hits['query_len'] == blast_hits['number_ident']) & 
            (blast_hits['query_len'] >= 8)
        ].copy()

        filtered['ref_match_protein_id'] = filtered['ref_match_protein_id'].str.extract(r'\|([^|]+)\|')

        filtered['peptide_id_normalized'] = filtered['peptide_id'].str.replace(r'\.for_blast.*', '', regex=True)

        agg = filtered.groupby('peptide_id_normalized').agg({
            'peptide_seq': lambda x: sorted(set(x)),  # deduplicate early
            'ref_match_protein_id': lambda x: sorted(set(x)),
            'peptide_id': lambda x: sorted(set(x))    # preserve all original IDs
        }).reset_index()

        agg['peptide_seq'] = agg['peptide_seq'].apply(lambda x: ';'.join(x))
        agg['ref_match_protein_id'] = agg['ref_match_protein_id'].apply(lambda x: ';'.join(x))
        agg['peptide_id_long'] = agg['peptide_id'].apply(lambda x: ';'.join(x))
        agg['peptide_id'] = agg['peptide_id_normalized']
        agg.drop(columns='peptide_id_normalized', inplace=True)

        agg['window'] = agg['peptide_id'].apply(extract_window)

        final_cols = ['peptide_id', 'window', 'peptide_seq', 'ref_match_protein_id', 'peptide_id_long']

        return agg[final_cols]
    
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
    
    def filter_and_backtranslate(self, records, optimize_codon=False, motif_filter=None, insert_lenght=93):

        filtered_and_optimized_records = []


        nt_records = self.seq_processor.back_translate_records(records=records)


        if optimize_codon or motif_filter:

            if motif_filter:
                
                df = pd.read_csv(motif_filter)
                motifs = df['Sequence'].tolist()

            for record in nt_records:

                new_record = copy.deepcopy(record)
                sequence = str(new_record.seq)
                
                if optimize_codon:
                    
                    sequence = self.codon_optimization(sequence)
                                
                if motif_filter:

                    sequence = self.filtering.filter_unfavorable_sequences(sequence, motifs=motifs)

                it = 0
                    
                it = it + 1

                seq_new = self.seq_processor.fill_minigenes(sequence=sequence,insert_length=insert_lenght)

                new_record.seq = seq_new

                filtered_and_optimized_records.append(new_record)

            return filtered_and_optimized_records
        
    def generate_constucts(self, records ,barcodes_file,unwanted_motives=None ,stop_codon='TAA', flank_left='GTGAGCGCGTCTCCAATG', flank_right='TAAGGGAGACG'):

        with open(barcodes_file, "r") as f:
            barcodes = [line.strip() for line in f if line.strip()]

        if len(barcodes) < len(records) * 2:
            raise ValueError("Not enough barcodes to assign a unique one to each record.")
        
        duplicates = set([barcode for barcode in barcodes if barcodes.count(barcode) > 1])

        if len(duplicates) > 0:
            raise ValueError(f"The following barcodes are duplicated: {', '.join(duplicates)}")

        if unwanted_motives is not None:
            motifs = pd.read_csv(unwanted_motives, usecols=['Sequence'])['Sequence'].tolist()


        constructs = []
        used_barcodes = set()

        motifs_u = [m.strip().upper() for m in motifs if m and str(m).strip()]
        barcodes_norm = [b.strip() for b in barcodes if b and str(b).strip()]
        stop_codon_u = stop_codon.upper()


        for i, record in enumerate(records):
            sequence = str(record.seq)
            description = record.description
            id = record.id
            seq_for_check = sequence.upper()

            for application in range(2):  # Apply twice per record
                barcode = None
                for candidate in barcodes_norm:
                    candidate_u = candidate.upper()
                    # Ensure the barcode is unused and passes motif filtering
                    seq_with_barcode = sequence + stop_codon + candidate
                    if candidate not in used_barcodes and not any(motif in seq_with_barcode for motif in motifs if  not motif.endswith('TAAA')):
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
                    new_record.id = f"{id}_Barcode_lable{application}"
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

    
    
    def make_minigene_df(self,construts, unused_bacrodes):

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
        
        def extract_uid_or_id(record):
            match = re.search(r'UID_(fusion|snp)_\d+', record.id)
            return match.group(0) if match else record.id
                
        mt_records = []

        for record in construts:
            if record.id.startswith("MT") or record.id.startswith("Splicesite_"):
                record.name = record.id.replace("MT.","").replace("MT_", "")
                if re.search(r'\.\d{2}$', record.name):
                    record.name = re.sub(r'\.\d{2}$', '', record.name)
                mt_records.append(record)

        ref1_records = []

        for record in construts:
            if record.id.startswith("WT_1") or record.id.startswith("WT."):
                record.name = record.id.replace("WT.","").replace("WT_1_","")
                ref1_records.append(record)

        ref2_records = []
        
        for record in construts:
            if record.id.startswith("WT_2"):
                record.name = record.id.replace("WT_2_","")
                ref2_records.append(record)

        df = pd.DataFrame(
        {
            "ID": [record.id for record in mt_records],
            "Name": [record.name for record in mt_records],
            "Desc": [record.description for record in mt_records],
            "Sequence": [str(record.seq) for record in mt_records],
            "UID":[extract_uid_or_id(record) for record in mt_records]
        })

        df[['Description', 'Barcodes']] = df.pop('Desc').str.split('Barcode_', expand=True)
        df['Barcode_Label'] = 'Barcode ' + (df.groupby('Description').cumcount() + 1).astype(str)

        df['ref1_sequence'] = None
        df['ref1_barcode'] = None
        df['ref1_Barcode_Label'] = None

        df['ref2_sequence'] = None
        df['ref2_barcode'] = None
        df['ref2_Barcode_Label'] = None


        for record in ref1_records:
            for i, row in df.iterrows():
                if row['UID'] in record.id and 'Barcode_lable0' in record.id and df.at[i, 'Barcode_Label'] == 'Barcode 1':
                    df.at[i, 'ref1_sequence'] = str(record.seq)
                    df.at[i, 'ref1_barcode'] = extract_barcode(record.description)
                    df.at[i, 'ref1_Barcode_Label'] = 'Barcode 1' 
                    df.at[i, 'ref1_id'] = str(record.id)
                
                elif row['UID'] in record.id and 'Barcode_lable1' in record.id and df.at[i, 'Barcode_Label'] == 'Barcode 2':
                    df.at[i, 'ref1_sequence'] = str(record.seq)
                    df.at[i, 'ref1_barcode'] = extract_barcode(record.description)
                    df.at[i, 'ref1_Barcode_Label'] = 'Barcode 2'
                    df.at[i, 'ref1_id'] = str(record.id)


        for record in ref2_records:
            for i, row in df.iterrows():
                if row['UID'] in record.id and 'Barcode_lable0' in record.id and df.at[i, 'Barcode_Label'] == 'Barcode 1':
                    df.at[i, 'ref2_sequence'] = str(record.seq)
                    df.at[i, 'ref2_barcode'] = extract_barcode(record.description)
                    df.at[i, 'ref2_Barcode_Label'] = 'Barcode 1'
                    df.at[i, 'ref2_id'] = str(record.id)

                elif row['UID'] in record.id and 'Barcode_lable1' in record.id and df.at[i, 'Barcode_Label'] == 'Barcode 2':
                    df.at[i, 'ref2_sequence'] = str(record.seq)
                    df.at[i, 'ref2_barcode'] = extract_barcode(record.description)
                    df.at[i, 'ref2_Barcode_Label'] = 'Barcode 2'
                    df.at[i, 'ref2_id'] = str(record.id)

        return df



if __name__ == "__main__":

    parser = argparse.ArgumentParser()
    parser.add_argument("-i1", "--input_fasta_1", required=True, help="Input FASTA file")
    parser.add_argument("-i2", "--input_fasta_2", required=False, help="Input FASTA file")
    parser.add_argument("-b", "--barcodes", required=True, help="Barcodes file")
    parser.add_argument("-m", "--motiv_filter", required=False, help="CSV file of unwanted motifs")
    parser.add_argument("-o", "--output", required=True, help="Output minigene DataFrame file (CSV)")
    parser.add_argument("-is","--insert_length", required=False, default=93, help="Target insert length after padding")
    parser.add_argument("-oc","--optimize_codon", action='store_true', help="Whether to perform codon optimization")
    args = parser.parse_args()

    # Attach args to the class
    mg = minigenes()

    if args.input_fasta_2:
        records_SNP = list(SeqIO.parse(args.input_fasta_1, "fasta"))
        records_fusions = list(SeqIO.parse(args.input_fasta_2, "fasta"))
        records = records_SNP + records_fusions
        
    else:
        
        records = SeqIO.parse(args.input_fasta_1, "fasta")
    
    if args.optimize_codon:
        oc = True
    else:
        oc = False

    filtered_records = mg.filter_and_backtranslate(records, optimize_codon=oc, motif_filter=args.motiv_filter, insert_lenght=args.insert_length)

    constructs, unused_barcodes = mg.generate_constucts(
        records=filtered_records,
        barcodes_file=args.barcodes,
        unwanted_motives=args.motiv_filter
    )


    minigene_df = mg.make_minigene_df(constructs, unused_barcodes)

    pd.DataFrame(unused_barcodes, columns=["Unused_Barcodes"]).to_csv(f"{args.output}unused_barcodes.csv", index=False)

    minigene_df.to_csv(args.output, index=False, sep='\t')
