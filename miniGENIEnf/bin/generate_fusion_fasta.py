import pandas as pd
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
from Bio.Seq import Seq
import argparse
from collections import defaultdict

class Process_fusions:
    def __init__(self, input_file, flank,  step):
        self.input_file = input_file
        self.flank = int(flank)
        self.step = int(step)

        self.flank_after = self.flank
        self.ref_flank = self.flank * 2 + 1

    def load_data(self):

        #load fusion data from arriba output
        usecols = [
            '#gene1', 'gene2', 'breakpoint1', 'breakpoint2', 'confidence', 'reading_frame',
            'fusion_transcript', 'peptide_sequence', 'split_reads1', 'split_reads2',
            'discordant_mates', 'coverage1', 'coverage2'
        ]

        df = pd.read_csv(self.input_file, sep='\t', usecols=usecols)
        df = df[(df['peptide_sequence'] != '.') & (df['confidence'] != 'low')].copy()

        df[['before', 'after']] = df['peptide_sequence'].str.split('|', n=1, expand=True)
        df = df.dropna(subset=['before', 'after'])

        # Add WT and MT peptide segments
        df['mini_peptide_ref1'] = df['before'].str[-self.flank:]             # WT before
        df['mini_peptide_segment'] = df['before'].str[-self.flank:]          # MT before

        # For in-frame fusions, get WT ref2 and MT after-segment
        in_frame = df['reading_frame'] == 'in-frame'
        df.loc[in_frame, 'mini_peptide_ref2'] = df.loc[in_frame, 'after'].str[:self.ref_flank]
        df.loc[in_frame, 'mini_peptide_segment'] += df.loc[in_frame, 'after'].str[:self.flank_after]

        # For out-of-frame fusions
        df.loc[~in_frame, 'mini_peptide_ref2'] = ''
        df.loc[~in_frame, 'mini_peptide_segment'] += df.loc[~in_frame, 'after']

        # Final field cleanup
        df.rename(columns={'mini_peptide_segment': 'mini_peptide_sequence'}, inplace=True)
        df = df.dropna(subset=['mini_peptide_sequence'])

        self.df = df.reset_index(drop=True)

    def _apply_sliding_window(self, record):

        records = []
        sequence = str(record.seq).upper()  # Ensure uppercase sequences
        window_size = int(self.flank)*2 + 1
        step_size = int(self.step)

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

        return records
    

    def _create_seq_record_mt(self, idx, row,uniqid):

        id = f"MT_{idx}_fusion_{row['#gene1']}_{row['gene2']}_{uniqid}"
        desc = f"breakpoint1={row['breakpoint1']},breakpoint2={row['breakpoint2']},reading_frame={row['reading_frame']},confidence={row['confidence']}"

        record = SeqRecord(Seq(row['mini_peptide_sequence']), id=id, description=desc)

        return self._apply_sliding_window(record)

    def _create_seq_record_wt(self, idx, row, uniqid):
        records = []
        desc = f"breakpoint1={row['breakpoint1']},breakpoint2={row['breakpoint2']},reading_frame={row['reading_frame']},confidence={row['confidence']}"

        record1 = SeqRecord(Seq(row['mini_peptide_ref1']), 
                            id=f"WT_1_{idx}_fusion_{row['#gene1']}_{row['gene2']}_{uniqid}", 
                            description=desc)
        records.append(record1)

        if row['reading_frame'] == 'in-frame':
            record2 = SeqRecord(Seq(row['mini_peptide_ref2']), 
                                id=f"WT_2_{idx}_fusion_{row['#gene1']}_{row['gene2']}_{uniqid}", 
                                description=desc)
            records.append(record2)

        return records
    
    @staticmethod
    def deduplicate_wt_records(wt_records):
        seq_to_records = defaultdict(list)
        
        for rec in wt_records:
            seq_to_records[str(rec.seq)].append(rec)

        deduped_records = []

        for seq, records in seq_to_records.items():
            uniqids = sorted(set(rec.id.rsplit('_', 1)[-1] for rec in records))
            combined_id = records[0].id.rsplit('_', 1)[0] + '_' + '&'.join(uniqids)

            base = records[0]
            base.id = combined_id
            deduped_records.append(base)

        return deduped_records
    def process(self):

        self.load_data()

        mt_records = []
        wt_records = []

        for idx, row in self.df.iterrows():
            uniqid = f"UID_fusion_{idx}"
            mt_records.extend(self._create_seq_record_mt(idx, row, uniqid))
            wt_records.extend(self._create_seq_record_wt(idx, row, uniqid))

        wt_records = self.deduplicate_wt_records(wt_records)

        return mt_records+wt_records
    def write_records_to_fasta(self, records, output_path):

        SeqIO.write(records, output_path, "fasta")


if __name__ == "__main__":


    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", required=True, help="Input table with mutation info")
    parser.add_argument("-f", "--flank", required=True, help="Flank size")
    parser.add_argument("-s", "--step", required=True, help="Step size for sliding window")
    parser.add_argument("-o", "--output", required=True, help="Output FASTA file")
    args = parser.parse_args()

    processor = Process_fusions(input_file=args.input,flank=args.flank, step=args.step)
    records = processor.process()
    processor.write_records_to_fasta(records, args.output)