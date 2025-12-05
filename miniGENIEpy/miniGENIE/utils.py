import os 
import pysam
import pandas as pd 
from functools import reduce
import subprocess
import re
from collections import defaultdict
from Bio import SeqIO
from miniGENIE import singleton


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

def pool_fasta(input_files, output_file):
    """
    Concatenates multiple FASTA files, removes duplicates, 
    writes unique sequences to an output file, 
    and returns a dictionary with FASTA IDs as keys 
    and duplicate counts as values.

    Args:
        input_files: A list of paths to the input FASTA files.
        output_file: The path to the output FASTA file.

    Returns:
        A dictionary where keys are FASTA IDs and values 
        are the number of times the sequence was duplicated.
    """

    unique_sequences = {}
    frequency = {}
    output_records = []

    for input_file in input_files:
        for record in SeqIO.parse(input_file, "fasta"):
            seq_str = str(record.seq)
            key = record.id
            if key in unique_sequences and unique_sequences[key] == seq_str:

                frequency[record.id] += 1 
            else:
                unique_sequences[key]=seq_str
                output_records.append(record)
                frequency[record.id] = 1 
                



    SeqIO.write(output_records, output_file, "fasta")
    return frequency  # Convert defaultdict to regular dict


def pool_vcfs(input_vcfs, output_vcf, pool_name, workdir):
    unique_records = []
    seen_records = set()
    renamed_header = None
    frequency = {}

    # Iterate through each VCF file
    for vcf_file in input_vcfs:
        with pysam.VariantFile(vcf_file, "r") as vcf_in:
            if renamed_header is None:
                # Initialize and rename the header
                original_header = vcf_in.header.copy()
                renamed_header = pysam.VariantHeader()

                # Copy all records from the original header
                for record in original_header.records:
                    renamed_header.add_record(record)

                # Add renamed samples
                for sample in original_header.samples:
                    if "tumor" in sample.lower():
                        renamed_header.add_sample(f"{pool_name}_tumor")
                    else:
                        renamed_header.add_sample(f"{pool_name}_normal")

            # Process records
            for record in vcf_in:
                # Create a unique key based on contig, position, and alleles
                record_key = (record.contig, record.start, record.alleles)

                ref = record.ref
                alt = ','.join(record.alts)

                info_field = record.info.get("CSQ", "")
                ensg_or_enst_id = None

                info_field = record.info.get("CSQ", "")
                if isinstance(info_field, tuple):  # If it's a tuple, join it into a string
                    info_field = ",".join(info_field)

                if info_field:
                    # CSQ is a comma-separated string; process to extract IDs
                    annotations = info_field.split(",")
                    for annotation in annotations:
                        # Use regex to find the first ENSG or ENST ID
                        match = re.search(r'Transcript\|(ENST\d+)', annotation)
                        if match:
                            enst_id = match.group(1) 

                        if "frameshift_variant" in annotation:
                            variant_type = "FS"
                        elif "missense_variant" in annotation:
                            variant_type = "missense"
                        else:
                            variant_type = "other"

                        # Break if both ENST ID and variant type are found
                        if enst_id and variant_type:
                            break

                key = f"{enst_id}.{variant_type}.12.{ref}/{alt}"

                if key in frequency:
                    frequency[key] += 1
                else:
                    frequency[key] = 1

                if record_key not in seen_records:
                    seen_records.add(record_key)
                    unique_records.append(record)

    # Write the unique records to the output VCF
    with pysam.VariantFile(f'{workdir}/unsorted_{pool_name}.vcf', "w", header=renamed_header) as vcf_out:
        for record in unique_records:
            vcf_out.write(record)

    subprocess.run(["bcftools", "sort", "-o", output_vcf, f'{workdir}/unsorted_{pool_name}.vcf'], check=True)
    subprocess.run(["bgzip", "-f", output_vcf], check=True)

    pysam.tabix_index(f'{output_vcf}.gz', preset="vcf", force=True)
    
    return frequency


def pool_fusions(input_dfs, output_df):

    dataframes = [pd.read_csv(file_path, sep="\t") for file_path in input_dfs]

    merged_df = pd.concat(dataframes).drop_duplicates().reset_index(drop=True)

    merged_df.to_csv(output_df, index=False, sep='\t')

    return merged_df


def pool_expression(input_dfs, output_df):

    dataframes = [pd.read_csv(file_path, sep="\t") for file_path in input_dfs]
    
    merged_df = reduce(lambda left, right: pd.merge(left, right, on='Geneid', how='outer', suffixes=('', '_dup')), dataframes)

    raw_count_columns = [col for col in merged_df.columns if 'Raw_Counts' in col]
    tpm_columns = [col for col in merged_df.columns if 'TPM' in col]

    merged_df['Max_Raw_Counts'] = merged_df[raw_count_columns].max(axis=1, skipna=True)
    merged_df['Max_TPM'] = merged_df[tpm_columns].max(axis=1, skipna=True)

    result_df = merged_df[['GeneID', 'TPM']]
    result_df = result_df.rename(columns={'TPM': 'tpm'})

    result_df.to_csv(output_df, index=False, sep='\t')
