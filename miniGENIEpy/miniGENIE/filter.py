from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Data.CodonTable import standard_dna_table
import re

def filter_fasta_by_start(input_fasta, output_fasta):
    """
    Filters a FASTA file to retain only sequences that start with 'M'.
    
    :param input_fasta: Path to the input FASTA file.
    :param output_fasta: Path to the output filtered FASTA file.
    """
    with open(input_fasta, "r") as input_handle, open(output_fasta, "w") as output_handle:
        # Iterate over the records and write only those starting with 'M'
        filtered_records = (record for record in SeqIO.parse(input_handle, "fasta") if record.seq.startswith("M"))
        SeqIO.write(filtered_records, output_handle, "fasta")

def filter_unfavorable_sequences(sequence, motifs):
    """
    Modifies the third codon position for motifs to preserve the encoded amino acid,
    looping until all motifs are eliminated.

    Args:
        sequence (str): Input DNA sequence.
        motifs (list of str): Motifs to search for (regular expressions allowed).

    Returns:
        str: Modified DNA sequence.
    """
    codon_table = standard_dna_table.forward_table  # Codon-to-amino acid mapping
    stop_codons = standard_dna_table.stop_codons
    modified_sequence = list(sequence)  # Convert to list for mutability

    count = 0
    max_itt = 10000
    
    while count <= max_itt:

        sequence_modified = False  # Flag to check if changes are made in this iteration

        # Iterate over each motif
        for motif in motifs:
            for match in re.finditer(motif, "".join(modified_sequence)):
                start = match.start()
                end = match.end()
                #print(match)
                # Process codons overlapping the motif
                for codon_start in range(start // 3 * 3, end, 3):
                    codon = "".join(modified_sequence[codon_start:codon_start + 3])
                    
                    if len(codon) == 3 and codon not in stop_codons:
                        amino_acid = codon_table.get(codon, None)

                        if amino_acid:
                            # Find synonymous codons
                            synonymous_codons = [
                                c for c, aa in codon_table.items() if aa == amino_acid
                            ]
                            # Replace third nucleotide with a synonymous alternative
                            for synonym in synonymous_codons:
                                if synonym[:2] == codon[:2] and synonym != codon:
                                    modified_sequence[codon_start + 2] = synonym[2]
                                    sequence_modified = True
                                    count += 1
                                    break

        # Exit the loop if no modifications were made in this iteration
        if not sequence_modified:
            break

        


    # Validation
    modified_sequence_str = "".join(modified_sequence)
   
   # Step 1: Check that all motifs are absent from the modified sequence.
    for motif in motifs:
        if re.search(motif, modified_sequence_str):
            #print("Failed to remove unfavorable patterns from sequence")
            return sequence , "Failed to remove unfavorable patterns from sequence"

    # Step 2: Verify that the translation is preserved.
    if Seq(modified_sequence_str).translate() != Seq(sequence).translate():
        return '' ,"Failed to remove unfavorable patterns from sequence"

    # Step 3: Both checks passed; return the modified sequence.
    return modified_sequence_str, ''

def filter_dublicated_sequences(records):

    """
    Filters a list of SeqRecord objects to keep only unique sequences
    within groups defined by a truncated ID (ID minus the final .XX).
    """
    # Dictionary to store the unique sequences seen for each truncated ID
    # Format: {truncated_id: {unique_sequence_string, ...}}
    unique_sequences_per_group = {}
    
    # List to store the final, filtered SeqRecord objects
    filtered_records = []

    # Regex to truncate the ID: removes '.[number]' at the end
    id_truncation_pattern = re.compile(r'\.[0-9]+$')

    for record in records:
        # 1. Truncate the ID to use as the group key
        # We use record.id and apply the regex substitution
        truncated_id = id_truncation_pattern.sub('', record.id)
        
        # 2. Get the sequence as a string for easy comparison
        sequence_str = str(record.seq)

        # 3. Check for uniqueness within the group
        
        # Initialize the set for a new truncated ID if it hasn't been seen
        if truncated_id not in unique_sequences_per_group:
            unique_sequences_per_group[truncated_id] = set()

        # Check if the current sequence has ALREADY been seen for this truncated ID
        if sequence_str not in unique_sequences_per_group[truncated_id]:
            # This is a new, unique sequence for this group

            # Store the sequence in the set of unique sequences for this group
            unique_sequences_per_group[truncated_id].add(sequence_str)
            
            # Keep the record
            filtered_records.append(record)
            
        # If the sequence IS in the set, it's a duplicate and is skipped (discarded)

    return filtered_records