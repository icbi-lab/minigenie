import os
from miniGENIE import config
from miniGENIE import utils
from miniGENIE import external

class pipeline:

    def __init__(self):
        self.config = config.SharedConfig()
        self.args = self.config.args
        self.workdir = f'{os.path.abspath(self.config.workdir)}'
        self.minigenes = utils.minigenes()
        self.commands = external.commands()


    def pipeline(self):

        mt_fasta, wt_fasta = self.minigenes.generate_protein_fasta()  
        combined_blast = self.commands.run_blastp(fasta=mt_fasta)
        filtered_blast = self.minigenes.parse_blast_hits(combined_blast)
        mt = self.minigenes.filter_and_backtranslate(mt_fasta)
        wt = self.minigenes.filter_and_backtranslate(wt_fasta)
        all_minigenes = mt+wt
        constructs, unused_barcodes = 






    
