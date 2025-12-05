from miniGNEIE import config
from miniGENIE import external 
from miniGENIE import run

import os
import pandas as pd
import subprocess
import re
import copy
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
from Bio.Data.CodonTable import standard_dna_table

class FusionProcessor:
    def __init__(self, tsv_path, flank_before=15, flank_after=16, ref_flank=31):
        self.tsv_path = tsv_path
        self.df = None
        self.flank_before = flank_before
        self.flank_after = flank_after
        self.ref_flank = ref_flank

    def _load_and_filter(self):
        usecols = [
            '#gene1', 'gene2', 'breakpoint1', 'breakpoint2', 'confidence', 'reading_frame',
            'fusion_transcript', 'peptide_sequence', 'split_reads1', 'split_reads2',
            'discordant_mates', 'coverage1', 'coverage2'
        ]

        df = pd.read_csv(self.tsv_path, sep='\t', usecols=usecols)
        df = df[(df['peptide_sequence'] != '.') & (df['confidence'] != 'low')].copy()

        split_seqs = df['peptide_sequence'].str.split('|', n=1, expand=True)
        df['before'] = split_seqs[0]
        df['after'] = split_seqs[1]
        df = df.dropna(subset=['before', 'after'])

        df['mini_peptide_ref1'] = df['before'].str[-self.ref_flank:]
        df['mini_peptide_segment'] = df['before'].str[-self.flank_before:]

        in_frame_mask = df['reading_frame'] == 'in-frame'

        df.loc[in_frame_mask, 'mini_peptide_ref2'] = df.loc[in_frame_mask, 'after'].str[:self.ref_flank]
        df.loc[in_frame_mask, 'mini_peptide_segment'] += df.loc[in_frame_mask, 'after'].str[:self.flank_after]

        df.loc[~in_frame_mask, 'mini_peptide_ref2'] = ''
        df.loc[~in_frame_mask, 'mini_peptide_segment'] += df.loc[~in_frame_mask, 'after']

        df.rename(columns={'mini_peptide_segment': 'mini_peptide_sequence'}, inplace=True)
        df = df.dropna(subset=['mini_peptide_sequence'])

        self.df = df.reset_index(drop=True)

    def _create_seq_record_mt(self, idx, row):
        id = f"MT_{idx}_fusion_{row['#gene1']}_{row['gene2']}"
        desc = f"breakpoint1={row['breakpoint1']},breakpoint2={row['breakpoint2']},reading_frame={row['reading_frame']},confidence={row['confidence']}"
        return SeqRecord(Seq(row['mini_peptide_sequence']), id=id, description=desc)

    def _create_seq_record_wt(self, idx, row):
        records = []
        desc = f"breakpoint1={row['breakpoint1']},breakpoint2={row['breakpoint2']},reading_frame={row['reading_frame']},confidence={row['confidence']}"

        record1 = SeqRecord(Seq(row['mini_peptide_ref1']), id=f"WT_1_{idx}_fusion_{row['#gene1']}_{row['gene2']}", description=desc)
        records.append(record1)

        if row['reading_frame'] == 'in-frame':
            record2 = SeqRecord(Seq(row['mini_peptide_ref2']), id=f"WT_2_{idx}_fusion_{row['#gene1']}_{row['gene2']}", description=desc)
            records.append(record2)

        return records

    def process(self):
        self._load_and_filter()

        mt_records = []
        wt_records = []

        for idx, row in self.df.iterrows():
            mt_records.append(self._create_seq_record_mt(idx, row))
            wt_records.extend(self._create_seq_record_wt(idx, row))

        return mt_records, wt_records, self.df

    def write_fasta(self, mt_filename="mutant.fasta", wt_filename="wildtype.fasta"):
        mt_records, wt_records, _ = self.process()

        mt_path = os.path.join(mt_filename)
        wt_path = os.path.join(wt_filename)

        SeqIO.write(mt_records, mt_path, "fasta")
        SeqIO.write(wt_records, wt_path, "fasta")

        print(f"Wrote {len(mt_records)} mutant records to {mt_path}")
        print(f"Wrote {len(wt_records)} wild-type records to {wt_path}")

class FastaProcessor():

    def __init__(self, samplename):
        
        self.config = config.SharedConfig()
        self.workdir = os.path.abspath(self.config.workdir)
        self.samplename = samplename

    def split_fasta_mt_wt(self, fasta_path):

        mt_records = []
        wt_records = []

        with open(fasta_path, "r") as handle:
            for record in SeqIO.parse(handle, "fasta"):
                desc = record.description.upper()
                if "MT" in desc:
                    mt_records.append(record)
                elif "WT" in desc:
                    wt_records.append(record)

        mt_path = os.path.join(self.workdir, f"{self.samplename}_mt_snv_inserts.fasta")
        wt_path = os.path.join(self.workdir, f"{self.samplename}_wt_snv_inserts.fasta")

        if mt_records:
            SeqIO.write(mt_records, mt_path, "fasta")

        if wt_records:
            SeqIO.write(wt_records, wt_path, "fasta")

        return mt_path, wt_path

    def combine_fasta(self, fasta_paths, output_path):

        try:
            subprocess.run(['cat'] + fasta_paths, stdout=open(output_path, 'w'), check=True)
            config.logger.info(f"Combined {len(fasta_paths)} FASTA files into {output_path}")
        except subprocess.CalledProcessError as e:
            config.logger.error(f"Error during FASTA combination: {e}")


class SequenceProcessor():

    def __init__(self):

        self.config = config.SharedConfig()
        self.args = self.config.args
        self.workdir = f'{os.path.abspath(self.config.workdir)}'
        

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
            

class Filtering():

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
        
        self.config = config.SharedConfig()
        self.args = self.config.args
        self.workdir = f'{os.path.abspath(self.config.workdir)}'
        self.external = external.commands()
        self.seq_processor = SequenceProcessor
        self.filtering = Filtering
        

    def generate_protein_fasta(self, prefix):

        fasta_processor = FastaProcessor(
            samplename=prefix
            )
        
        fusion_processor = FusionProcessor(
            tsv_path=self.args.fusions,
            flank_before=flank or 15,
            flank_after=(flank + 1) if flank else 16,                
            ref_flank=(flank * 2 + 1) if flank else 31
            )
        
        if self.args.vcf != None:

            protein_fasta = self.external.run_pvacseq_protein_fasta()
            mt_snv_path, wt_snv_path = fasta_processor.split_fasta_mt_wt(fasta_path=protein_fasta)

        if self.args.fusions != None:
            flank = self.args.flank
            mt_fusion_path = f"{self.workdir}{prefix}_fusion_mt_inserts.fasta", 
            wt_fusion_path = f"{self.workdir}{prefix}_fusion_wt_inserts.fasta"

            fusion_processor.write_fasta(mt_filename=mt_fusion_path, wt_filename=wt_fusion_path)

        if self.args.vcf == None: 
            mt_path = mt_fusion_path
            wt_path = wt_fusion_path

        elif self.args.fusions == None:
            mt_path = mt_snv_path
            wt_path = wt_snv_path
        
        else:

            mt_path = f"{self.workdir}{prefix}_mt_inserts.fasta"
            wt_path = f"{self.workdir}{prefix}_wt_inserts.fasta"

            fasta_processor.combine_fasta(fasta_paths = [mt_snv_path,mt_fusion_path], output_path = mt_path)
            fasta_processor.combine_fasta(fasta_paths = [wt_snv_path,wt_fusion_path], output_path = wt_path)

        return mt_path, wt_path
    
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
    
    def filter_and_backtranslate(self, records):

        filtered_and_optimized_records = []

        nt_records = self.seq_processor.back_translate_records(records)


        if self.args.optimize_codon or self.args.motiv_filter:

            if self.args.motiv_filter:
                
                df = pd.read_csv(self.args.motiv_filter)
                motifs = df['Sequence'].tolist()

            for record in nt_records:

                new_record = copy.deepcopy(record)
                sequence = str(new_record.seq)
                
                if self.args.optimize_codon:
                    
                    sequence = self.codon_optimization(sequence)
                                
                if self.args.motiv_filter:

                    sequence = self.filtering.filter_unfavorable_sequences(sequence, motifs=motifs)

                it = 0
                    
                it = it + 1

                seq_new = self.seq_processor.fill_minigenes(sequence=sequence)

                new_record.seq = seq_new

                filtered_and_optimized_records.append(new_record)

            return filtered_and_optimized_records
        

        

        def generate_constucts(self, wt_records, mt_records, stop_codon='TAA', flank_left='GTGAGCGCGTCTCCAATG', flank_right='TAAGGGAGACG'):

