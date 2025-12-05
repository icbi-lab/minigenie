from generate_minigenes import singleton
from Bio import SeqIO

def split_fasta_mt_wt(fasta, sample_id):
    """Split a FASTA file into MT and WT sequences."""

    config = singleton.SharedConfig()

    mt_records = []
    wt_records = []

    with open(fasta, "r") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            if "MT" in record.description.upper():  
                mt_records.append(record)
            elif "WT" in record.description.upper():  
                wt_records.append(record)

    if mt_records:
        SeqIO.write(mt_records, f'{config.args.workdir}{sample_id}_MT.fasta', "fasta")
    else:
        print("No mutant (MT) sequences found.")

    if wt_records:
        SeqIO.write(wt_records, f'{config.args.workdir}{sample_id}_WT.fasta', "fasta")
    else:
        print("No wild-type (WT) sequences found.")

    return f'{config.args.workdir}{sample_id}_MT.fasta', f'{config.args.workdir}{sample_id}_WT.fasta'