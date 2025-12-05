import os
import subprocess

from miniGENIE import config
from miniGENIE import run

class commands():

    def __init__(self):
        
        self.config = config.SharedConfig()
        self.args = self.config.args
        self.executor = run.ClusterManager()
        self.workdir = f'{os.path.abspath(self.config.workdir)}'

    def _pvacseq_protein_fasta(self, vcf = None, sample_name = None, phased_vcf = None, in_tsv = None, sample_tag = None):

        vcf = vcf if vcf != None else self.args.vcf
        protein_fasta = f"{self.workdir}{sample_name}_pvacseq_out.fasta"
        sample_name = sample_name if sample_name != None else os.path.basename(self.args.vcf).replace('.vcf','')

        command = (
            f"pvacseq generate_protein_fasta {f'-p {phased_vcf}' if phased_vcf != None else ''} " 
            f"{f'--input-tsv {self.args.input_tsv}' if self.args.input_tsv else ''} "
            f"{'--pass-only' if self.args.pass_only else ''} "
            f"{'--mutant-only' if self.args.mutant_only else ''} "
            f"{'--aggregate-report-evaluation' if self.args.aggregate_report_evaluation else ''} "
            f"--downstream-sequence-length { self.args.downstream_sequence_length} "
            f"-s {sample_tag if sample_tag != None else ''} "
            f"{vcf} {self.args.flank} {protein_fasta}" 
            )

        return command, protein_fasta 
    


    def  run_pvacseq_protein_fasta(self, vcf = None, sample_name = None, phased_vcf = None, in_tsv = None, sample_tag = None):

        command, out = self._pvacseq_protein_fasta(vcf = None, sample_name = None, phased_vcf = None, in_tsv = None, sample_tag = None)
        self.executor.run_external_command(command = command,cpu=8,mem='32G',walltime='04:00:00')

        return out
    
    def _blastp(self,fasta,db,sample_name = None):
        
        sample_name = sample_name if sample_name != None else os.path.basename(self.args.vcf).replace('.vcf','') 
        db_name = os.path.basename(db)       
        out = f'{self.workdir}{db_name}{sample_name}_blastp.out'
        command = (f"blastp -query {fasta} -db {db} -out {out} -outfmt 6 -max_target_seqs 1 -num_threads 8")

        return command, out
    
    def run_blastp(self,fasta,db=None,sample_name = None):

        sample_name = sample_name if sample_name != None else os.path.basename(self.args.vcf).replace('.vcf','') 
        blast_res = []
        db = [db] if db != None else [self.args.db]

        for db in db:
            command, out = self._blastp(fasta,db,sample_name)
            self.executor.run_external_command(command = command,cpu=8,mem='32G',walltime='04:00:00')
            blast_res.append(out)

        with open(f"{self.workdir}{sample_name}_blastp.out", "w") as outfile:
            for i, fname in enumerate(blast_res):
                with open(fname, "r") as infile:
                    if i == 0:
                        outfile.writelines(infile)
                    else:
                        next(infile)
                        outfile.writelines(infile)
        
        return f"{self.workdir}{sample_name}_blastp.out"