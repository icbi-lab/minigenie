import argparse
import logging
import sys
from . import minigenie



def setup_logging():
    """
    Configure logging to print messages with timestamps and severity level.
    Useful for monitoring execution and debugging.
    """
    logging.basicConfig(
        format="%(asctime)s - %(levelname)s - %(message)s",  # Timestamp, level, message
        level=logging.INFO                                   # Default log level
    )
    logging.info("Logging is configured.")  # Example log message to confirm setup


# Define subparser for the 'single' command
def setup_minigenie_parser(subparsers):
    parser = subparsers.add_parser(
        help='Requires pvactools and a VCF file with mutations or a fusion TSV at minimum.',
        description='Generate minigenes based on fasta files with MT and WT '
    )
    parser.add_argument('--fasta', '-f', required=True, help='Fasta file with MT and WT sequences')
    parser.add_argument('--insert_length', '-I', type=int, default=31, help='Length of the minigene AA sequence (default: 31)')
    parser.add_argument('--step_size', '-s', type=int, default=5, help='Step size for sliding window (default: 5)')
    parser.add_argument('--motiv_filter', '-MF', help='csv file containing a column Sequence wich contains nucleotide motives wich should not occure in the final minigene construct (e.g. restiction enzyme cutting sites)')
    parser.add_argument('--optimize_codon','-oc', action='store_true',help='apply codon optimization to the minigene sequence')
    parser.add_argument('--barcodes','-BC', help='file with baccode sequences one barcode per line')
    parser.add_argument('--fusions','-FU',help = 'fusion tsv file')
    parser.set_defaults(func=minigenie.run)


def main():
    # Set up logging to track execution
    setup_logging()

    # Create main CLI parser
    parser = argparse.ArgumentParser(description="miniGENIE: Generate minigenes for immune screens.")
    subparsers = parser.add_subparsers(dest='command', help='Subcommands')

    # Register each subcommand with their respective argument sets
    setup_minigenie_parser(subparsers)


    # Parse the CLI arguments
    args = parser.parse_args()

    # If no subcommand was given, print help and exit
    if not args.command:
        parser.print_help()
        sys.exit(1)

    # Store args in shared configuration object for access by submodules
    conf = config.SharedConfig()
    conf.args = args

    # Call the function associated with the selected subcommand
    args.func()

# Ensure this script runs only when called directly
if __name__ == "__main__":
    main()