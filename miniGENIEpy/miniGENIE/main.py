import argparse
import logging
from miniGENIE import singleton
from miniGENIE import pipeline
import pandas as pd

def setup_logging():
    """
    Setup logging configuration for the script.

    Logs messages to the console with a standard format, including timestamps, log levels, and messages.
    """
    logging.basicConfig(
        format="%(asctime)s - %(levelname)s - %(message)s",
        level=logging.INFO
    )
    logging.info("Logging is configured.")


def setup_minigenes_parser(subparsers):

    """
    Setup the argument parser for the 'minigenes' command.
    
    Adds arguments related to generating nucleotide sequences for minigenes using Mutations and Fusions with 
    pvacseq sliding window and backtranslation.

    :param subparsers: The subparsers object to which this parser will be added.
    """

    parser = subparsers.add_parser(
        'minigenes',
        help='Generate nucleotide sequences for minigenes from Mutations and Fusions using pvacseq sliding window and backtranslation'
    )
    parser.add_argument(
        '--SampleSheet', '-S', required=True,
        help=(
            '.csv file containing the sample information. Must have the columns sample_id, vcf. '
            'Optional columns: phased_vcf, input_TSV (A pVACseq TSV file for subsetting the input VCF).'
        )
    )

    parser.add_argument('--output_dir', '-O', required=True, help='Output directory')
    parser.add_argument('--flank', '-F', type=int, default=31, help="legth of the 3' overhang in the provided aa fasta files")
    parser.add_argument('--workdir', '-w', help='Intermediate files directory (default: created in output directory)')
    parser.add_argument('--blast_peptide_length', '-Bl', help='Range of peptide chunk lengths to blast (default: 8-11)')
    parser.add_argument('--insert_length', '-I', type=int, default=31, help='Length of the minigene AA sequence (default: 31)')
    parser.add_argument('--step_size', '-s', type=int, default=5, help='Step size for sliding window (default: 5)')
    parser.add_argument('--ref_prot', '-rp', required=True, help='Comma-separated list of BLAST databases')
    parser.add_argument('--motiv_filter', '-MF', help='csv file containing a column Sequence wich contains nucleotide motives wich should not occure in the final minigene construct (e.g. restiction enzyme cutting sites)')
    parser.add_argument('--optimize_codon','-oc', action='store_true',help='apply codon optimization to the minigene sequence')
    parser.add_argument('--barcodes','-BC', help='file with baccode sequences one barcode per line')
    parser.add_argument('--input_tsv','-itsv', help = 'look pvactools documnetation')



def setup_fasta_parser(subparsers):

    """
    Setup the argument parser for the 'minigenes_from_fasta' command.
    
    Adds arguments for generating nucleotide sequences for minigenes from a single protein FASTA file 
    using sliding window and backtranslation.

    :param subparsers: The subparsers object to which this parser will be added.
    """

    parser = subparsers.add_parser(
        'minigenes_from_fasta',
        help='Generate nucleotide sequences for minigenes from single protein fasta file using sliding window and backtranslation'
    )
    parser.add_argument('--fasta', '-faa', required=True, help='Input FASTA file')
    parser.add_argument('--output_dir', '-O', required=True, help='Output directory')
    parser.add_argument('--flank', '-F', type=int, default=15, help='Length of the flanking sequences (default: 15)')
    parser.add_argument('--step_size', '-s', type=int, default=1, help='Step size for sliding window (default: 1)')
    parser.add_argument('--insert_length', '-I', type=int, default=31, help='Length of the minigene AA sequence (default: 31)')
    parser.add_argument('--barcodes','-BC', help='file with baccode sequences one barcode per line')
    parser.add_argument('--workdir', '-w', help='Intermediate files directory (default: created in output directory)')
    parser.add_argument('--sample_id', '-ID', help='Range of peptide chunk lengths to blast (default: 8-11)')
    parser.add_argument('--optimize_codon','-oc', action='store_true',help='apply codon optimization to the minigene sequence')
    parser.add_argument('--motiv_filter', '-MF', help='csv file containing a column Sequence wich contains nucleotide motives wich should not occure in the final minigene construct (e.g. restiction enzyme cutting sites)')

def main():

    """
    Main function to parse command-line arguments and execute the appropriate pipeline.
    
    Handles two main commands:
    - 'minigenes': Processes a sample sheet to generate nucleotide sequences for minigenes.
    - 'minigenes_from_fasta': Processes a FASTA file to generate minigenes.
    """

    setup_logging()

    # Create the main argument parser
    parser = argparse.ArgumentParser(description="Pipeline for generating nucleotide sequences for minigenes.")
    # Add subcommands 
    subparsers = parser.add_subparsers(dest='command', help='Subcommands')

    # Add parsers for each subcommand
    setup_minigenes_parser(subparsers)
    setup_fasta_parser(subparsers)

    # Parse arguments
    args = parser.parse_args()

    # Ensure a command is provided
    if not args.command:
        parser.print_help()
        exit(1)

    # Initialize shared configuration
    config = singleton.SharedConfig()
    config.args = args

    # Initialize the pipeline runner
    pipeline_runner = pipeline.ExecutePipelines()

    # Execute the appropriate pipeline based on the command
    if args.command == 'minigenes':
        logging.info("Executing 'minigenes' command.")
        pipeline_runner.execute_minigenes(samplesheet=args.SampleSheet)

    elif args.command == 'minigenes_from_fasta':
        logging.info("Executing 'minigenes_from_fasta' command.")
        pipeline_runner.execute_minigenes_from_fasta()

    else:
        # Handle unknown commands
        logging.error(f"Unknown command: {args.command}")
        parser.print_help()
        exit(1)


if __name__ == "__main__":
    main()

