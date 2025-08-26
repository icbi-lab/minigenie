import pandas as pd
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
from Bio.Seq import Seq
import argparse

class ProcessFasta:
    def __init__(self, input_file, flank,  step):
        self.input_file = input_file
        self.flank = int(flank)
        self.step = int(step)

    def _apply_sliding_window(self, record, uid):

        records = []
        sequence = str(record.seq).upper()  # Ensure uppercase sequences
        window_size = int(self.flank)*2 + 1
        step_size = int(self.step)

        start = 0
        end = len(sequence) - window_size + 1
            
        if len(sequence) > window_size:
            for i, start in enumerate(range(start, end , step_size), start=0):
                window_seq = sequence[start:start + window_size]
                window_id = f"{record.id}.{i:02d}_{uid}"
                records.append(SeqRecord(Seq(window_seq), id=window_id, description=record.description))
        else:
            # For sequences shorter than the window size, retain the full sequence

            records.append(SeqRecord(Seq(sequence), id=f'{record.id}_{uid}', description=record.description))

        return records


    def process(self, output_path):

        records = []
        uid_nr = 0 
        
        for record in SeqIO.parse(self.input_file, "fasta"):
            
            uid_nr = uid_nr + 1
            uid = f"UID_snp{uid_nr}"

            records.extend(self._apply_sliding_window(record,uid=uid))
                            
        SeqIO.write(records, output_path, "fasta")


if __name__ == "__main__":


    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", required=True, help="Input table with mutation info")
    parser.add_argument("-f", "--flank", required=True, help="Flank size")
    parser.add_argument("-s", "--step", required=True, help="Step size for sliding window")
    parser.add_argument("-o", "--output", required=True, help="Output FASTA file")
    args = parser.parse_args()

    processor = ProcessFasta(input_file=args.input,flank=args.flank, step=args.step)
    records = processor.process(args.output)
