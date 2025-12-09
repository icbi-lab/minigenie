import pandas as pd
from Bio import SeqIO
from concurrent.futures import ThreadPoolExecutor
import logging
import os
from time import sleep
import re
from miniGENIE import filter as filters
from miniGENIE import singleton
from miniGENIE import modules
from miniGENIE import process_sequences
from miniGENIE import utils as local_utils
from miniGENIE import process_ncTSAs
import polars as pl

def check_data(df,column):
    
    try:        
        return df[column].count() > 0

    except ValueError as e:

        if "Usecols do not match columns" in str(e):
             raise ValueError(f"Error: Required column '{column}' not found in the file at '{df}'.")
        else:
             raise



class Pipelines:
    """Class to execute pipelines for multiple samples."""

    def __init__(self):

        self.config = singleton.SharedConfig()
        self.args = self.config.args
        self.workdir = f'{os.path.abspath(self.config.workdir)}/'
    

    def run_minigenes(self, samplesheet, sample_id):

        minigenes = modules.minigenes(samplesheet=samplesheet, sample_id=sample_id)
        ncTSAs = process_ncTSAs.extract_ncTSAs(samplesheet=samplesheet, sample_id=sample_id)
        pepmatch = modules.checkpeptides()
        filtering = modules.filtering()
        output = modules.output_generator(samplesheet=samplesheet)


        snp_data = check_data(samplesheet,'snp_fasta')
        fusion_data = check_data(samplesheet,'fusion_table')
        splice_data = check_data(samplesheet, 'splice_site_fasta')
        ncTSA_data = check_data(samplesheet, 'novumRNA_table')


        if snp_data and fusion_data and splice_data and ncTSA_data:

            snp_fasta = samplesheet.loc[samplesheet['sample_id'] == sample_id, 'snp_fasta'].squeeze()

            splice_site_fasta = samplesheet.loc[samplesheet['sample_id'] == sample_id, 'splice_site_fasta'].squeeze()

            mt_fasta, wt_fasta = local_utils.split_fasta_mt_wt(snp_fasta, sample_id)

            splice_site_minigenes = minigenes.generate_splice_site_minigenes()

            with open(f'{self.args.output_dir}{sample_id}splice_site_minigenes.faa', "w") as out_handle:

                SeqIO.write(splice_site_minigenes, out_handle, "fasta")

            snp_minigenes = minigenes.generate_snp_minigenes(fasta=mt_fasta)

            ncTSA_minigenes = ncTSAs.get_insert()

            fusions_minigenes, wt_fusions, fusion_df = minigenes.generate_fusion_minigenes()

            mt_minigenes = snp_minigenes + fusions_minigenes + splice_site_minigenes + ncTSA_minigenes

            wt_minigenes = wt_fusions + minigenes.generate_wt_minigenes(fasta=wt_fasta)


        elif snp_data and splice_data and not fusion_data:

            snp_fasta = samplesheet.loc[samplesheet['sample_id'] == sample_id, 'snp_fasta'].squeeze()

            splice_site_fasta = samplesheet.loc[samplesheet['sample_id'] == sample_id, 'splice_site_fasta'].squeeze()

            mt_fasta, wt_fasta = local_utils.split_fasta_mt_wt(snp_fasta, sample_id)

            splice_site_minigenes = minigenes.generate_splice_site_minigenes(fasta=splice_site_fasta)

            with open(f'{self.args.output_dir}{sample_id}splice_site_minigenes.faa', "w") as out_handle:

                SeqIO.write(splice_site_minigenes, out_handle, "fasta")

            mt_minigenes, wt_fusions, fusion_df = minigenes.generate_minigenes(fasta=mt_fasta)

            mt_minigenes = mt_minigenes + splice_site_minigenes

            wt_minigenes = list(SeqIO.parse(wt_fasta, "fasta"))


        elif snp_data and not splice_data and not fusion_data:

            snp_fasta = samplesheet.loc[samplesheet['sample_id'] == sample_id, 'snp_fasta'].squeeze()

            mt_fasta, wt_fasta = local_utils.split_fasta_mt_wt(snp_fasta, sample_id)

            mt_minigenes, wt_fusions, fusion_df = minigenes.generate_minigenes(fasta=mt_fasta)

            wt_minigenes = list(SeqIO.parse(wt_fasta, "fasta"))

        
        elif not snp_data and not splice_data and fusion_data:

            mt_fasta = None

            mt_minigenes, wt_minigenes, fusion_df = minigenes.generate_minigenes(fasta=mt_fasta)


        else:
            raise ValueError("Analysis aborted: Both SNP data and Fusion data flags are FALSE.")

        

        with open(f'{self.args.output_dir}{sample_id}MT_minigenes.faa', "w") as out_handle:

             SeqIO.write(mt_minigenes, out_handle, "fasta")


        with open(f'{self.args.output_dir}{sample_id}WT_minigenes.faa', "w") as out_handle:

             SeqIO.write(wt_minigenes, out_handle, "fasta")

        pepmatch_records = pepmatch.generate_pep_sequences(minigenes=mt_minigenes,sample_name=sample_id)

        # Execute BLAST
        logging.info(f"Starting BLASTp for sample {sample_id}.")

        pepmatch_results = pepmatch.check_peptides(pep_file=pepmatch_records)
        pepmatch_results = pepmatch_results.to_pandas()

        pepmatch_results.to_csv(f'{self.args.workdir}{sample_id}pepmatch_results.csv')

        filtered_pepmach = process_sequences.process_sequences.parse_pepmatch_hits(pep_hits = pepmatch_results)
        filtered_pepmach.to_csv(f'{self.args.workdir}{sample_id}Filtered_pepmatch_results.csv')


        

        
        #logging.info(f"Finished BLASTp for sample {sample_id}.")
        

        logging.info(f"Started Backtranslation for sample {sample_id}.")
        mt_minigenes = filtering.filter_and_backtranslate_minigenes(mt_minigenes)

        print(mt_minigenes)
        
        wt_minigenes = filtering.filter_and_backtranslate_minigenes(wt_minigenes)

        logging.info(f"Construnting minigenes {sample_id}.")
        all_minigenes = mt_minigenes+wt_minigenes


        constructs, unused_barcodes = minigenes.generate_constructs(all_minigenes)
        

        with open(f'{self.args.output_dir}{sample_id}all_minigenes.fna', "w") as out_handle:

             SeqIO.write(all_minigenes, out_handle, "fasta")

        with open(f'{self.args.output_dir}{sample_id}minigene_constructs.fna', "w") as out_handle:

             SeqIO.write(constructs, out_handle, "fasta")
            
        output.make_minigene_df(fasta=f'{self.args.output_dir}{sample_id}minigene_constructs.fna',sample_id=sample_id,fusion_df=fusion_df, unused_barcodes=unused_barcodes)

        

    def run_minigenes_pool(self,samplesheet,pool_id):

        fusion_tsvs = samplesheet['fusion_table'].tolist()
        expression_tsvs = samplesheet['expression_table'].tolist()


        mt_fastas = []
        wt_fastas = []
        splice_site_fastas = []


        for i in samplesheet['sample_id']:
            
            splice_site_fasta = samplesheet.loc[samplesheet['sample_id'] == i, 'splice_site_fasta'].squeeze()

            minigenes = modules.minigenes(samplesheet=samplesheet, sample_id=i)
            blast = modules.blastOperations()
            filtering = modules.filtering()
            output = modules.output_generator(samplesheet=samplesheet)

            snp_fasta = minigenes.generate_protein_fasta(samplesheet= samplesheet, sample_id=i)

            mt_fasta, wt_fasta = local_utils.split_fasta_mt_wt(snp_fasta, i)

            mt_minigenes, wt_fusions, fusion_df = minigenes.generate_minigenes(fasta=mt_fasta)
            wt_minigenes = wt_fusions + list(SeqIO.parse(wt_fasta, "fasta"))

            #splice_site_minigenes = minigenes.generate_splice_site_minigenes(fasta=splice_site_fasta)

            with open(f'{self.args.output_dir}{i}MT_minigenes.faa', "w") as out_handle:

                SeqIO.write(mt_minigenes, out_handle, "fasta")

            with open(f'{self.args.output_dir}{i}WT_minigenes.faa', "w") as out_handle:

                SeqIO.write(wt_minigenes, out_handle, "fasta")

            #with open(f'{self.args.output_dir}{i}splice_site_minigenes.faa', "w") as out_handle:

             #   SeqIO.write(splice_site_minigenes, out_handle, "fasta")

            mt_fastas.append(f'{self.args.output_dir}{i}MT_minigenes.faa')
            wt_fastas.append(f'{self.args.output_dir}{i}WT_minigenes.faa')
            #splice_site_fastas.append(f'{self.args.output_dir}{i}splice_site_minigenes.faa')

        frequency = local_utils.pool_fasta(mt_fastas,f'{self.args.output_dir}{pool_id}MT_minigenes.faa')
        local_utils.pool_fasta(wt_fastas,f'{self.args.output_dir}{pool_id}WT_minigenes.faa')
        #local_utils.pool_fasta(splice_site_fastas,f'{self.args.output_dir}{pool_id}splice_site_minigenes.faa')
        fusion_df = local_utils.pool_fusions(input_dfs= fusion_tsvs , output_df = f'{self.workdir}{pool_id}_input_fusions.tsv')
        local_utils.pool_expression(input_dfs = expression_tsvs, output_df = f'{self.workdir}{pool_id}_input_expression.tsv' )

        
        mt_minigenes = list(SeqIO.parse(f'{self.args.output_dir}{pool_id}MT_minigenes.faa', "fasta"))
        wt_minigenes = list(SeqIO.parse(f'{self.args.output_dir}{pool_id}WT_minigenes.faa', "fasta"))
        #splice_site_minigenes = list(SeqIO.parse(f'{self.args.output_dir}{pool_id}splice_site_minigenes.faa', "fasta"))

        blast_records = blast.generate_blast_sequences(minigenes=mt_minigenes,sample_name=pool_id)

        # Execute BLAST
        logging.info(f"Starting BLASTp for sample {pool_id}.")

        blast_results = blast.run_blast_operations(sample_id=pool_id)

        blast.process_blast_results(pool_id, blast_results)
        logging.info(f"Finished BLASTp for sample {pool_id}.")
        

        logging.info(f"Started Backtranslation for sample {pool_id}.")
        mt_minigenes = filtering.filter_and_backtranslate_minigenes(mt_minigenes)
        
        wt_minigenes = filtering.filter_and_backtranslate_minigenes(wt_minigenes)

        #splice_site_minigenes = filtering.filter_and_backtranslate_minigenes(splice_site_minigenes)

        logging.info(f"Construnting minigenes {pool_id}.")
        all_minigenes = mt_minigenes+wt_minigenes #+splice_site_minigenes


        constructs, unused_barcodes = minigenes.generate_constructs(all_minigenes)
        
        with open(f'{self.args.output_dir}{pool_id}minigene_constructs.fna', "w") as out_handle:

                    SeqIO.write(constructs, out_handle, "fasta")
            
        output.make_minigene_df(fasta=f'{self.args.output_dir}{pool_id}minigene_constructs.fna',sample_id=pool_id,fusion_df=fusion_df, unused_barcodes=unused_barcodes, expression_df = f'{self.workdir}{pool_id}_input_expression.tsv')
        
        
        
        excel_data = pd.ExcelFile(f'{self.args.output_dir}{pool_id}_minigene_constructs.xlsx')
        df = excel_data.parse('Minigene Constructs')

        logging.info(f"adding frequency values for {pool_id}.")
        
        df['Counts in Pool'] = df['ID'].map(frequency)


        with pd.ExcelWriter(f'{self.args.output_dir}{pool_id}_minigene_constructs.xlsx', engine='openpyxl', mode='a', if_sheet_exists='replace') as writer:
            df.to_excel(writer, sheet_name='Minigene Constructs', index=False)        

                        




    def minigenes_from_fasta(self, sample_id):
        """
        Generate minigenes from a FASTA file using a sliding window and backtranslation.
        

        :param sample_id: Identifier for the sample being processed.
        """
        # Setup arguments for nucleotide and peptide generation
        minigenes_generator = modules.minigenes(samplesheet=None,sample_id=sample_id)
        filtering = modules.filtering()

        # Generate nucleotide and peptide sequences
        logging.info(f"Generating nucleotide and peptide sequences for sample {sample_id} from FASTA.")

        minigenes_raw = minigenes_generator.generate_minigenes(fasta=self.args.fasta)

        minigenes_raw_filtered =  filters.filter_dublicated_sequences(minigenes_raw)

        minigenes = filtering.filter_and_backtranslate_minigenes(minigenes_raw_filtered)

        logging.info(f"Generating minigene constructs for {sample_id}")

        constructs, unused_barcodes = minigenes_generator.generate_constructs(minigenes)

        with open(f'{self.args.output_dir}{sample_id}minigene_constructs.fna', "w") as out_handle:

            SeqIO.write(constructs, out_handle, "fasta")

        output = modules.output_generator(samplesheet=None)    
        output.make_minigene_df_from_fasta(fasta=f'{self.args.output_dir}{sample_id}minigene_constructs.fna',sample_id=sample_id, unused_barcodes=unused_barcodes) 

        excel_data = pd.ExcelFile(f'{self.args.output_dir}{sample_id}_minigene_constructs.xlsx')
        df = excel_data.parse('Minigene Constructs')


        with pd.ExcelWriter(f'{self.args.output_dir}{sample_id}_minigene_constructs.xlsx', engine='openpyxl', mode='a', if_sheet_exists='replace') as writer:
            df.to_excel(writer, sheet_name='Minigene Constructs', index=False)   



class ExecutePipelines:
    """Class to execute pipelines for multiple samples."""

    def __init__(self):
        self.pipeline = Pipelines()
        self.config = singleton.SharedConfig()
        self.args = self.config.args
        self.workdir = f'{os.path.abspath(self.config.workdir)}/'

    #def execute_minigenes(self, samplesheet):
    #    """Execute the minigenes pipeline for all samples in the samplesheet."""
    #    samplesheet = pd.read_csv(samplesheet)
    #    with ThreadPoolExecutor() as executor:
    #        futures = [
    #            executor.submit(self.pipeline.run_minigenes, samplesheet=samplesheet, sample_id=sample_id)
    #            for sample_id in samplesheet['sample_id']
    #        ]#
#
#            for future in futures:
#                future.result()
    def execute_minigenes(self, samplesheet):
        """Execute the minigenes pipeline for all samples in the samplesheet."""
        samplesheet = pd.read_csv(samplesheet)

        for pool_id in samplesheet['pool_id'].unique():

            if pool_id =="" or pd.isna(pool_id):

                filtered_samplesheet = samplesheet[samplesheet['pool_id'].isna() | (samplesheet['pool_id'] == "")]

                for sample_id in filtered_samplesheet['sample_id']:

                    self.pipeline.run_minigenes(samplesheet=filtered_samplesheet,sample_id=sample_id)

            else:

                pool_sample_sheet = samplesheet[samplesheet['pool_id'] == pool_id]

                self.pipeline.run_minigenes_pool(samplesheet=pool_sample_sheet,pool_id = pool_id)



    def execute_minigenes_from_fasta(self):
        """Execute the minigenes_from_fasta pipeline."""
        self.pipeline.minigenes_from_fasta(sample_id=self.args.sample_id)


