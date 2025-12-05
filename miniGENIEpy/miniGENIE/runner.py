import os
import subprocess
from generate_minigenes import singleton
from time import sleep
from datetime import datetime
import logging

class Commands:

    def __init__(self):
        self.config = singleton.SharedConfig()
        self.args = self.config.args
        self.workdir = f'{os.path.abspath(self.config.workdir)}/'


    def pvacseq(self, vcf, sample_name, phased_vcf = None, in_tsv = None, sample_tag = None):

        command = (
            f"pvacseq generate_protein_fasta {f'-p {phased_vcf}' if phased_vcf != None else ''} " 
            f"{f'--input-tsv {self.args.input_tsv}' if self.args.input_tsv else ''} "
            f"{'--pass-only' if self.args.pass_only else ''} "
            f"{'--mutant-only' if self.args.mutant_only else ''} "
            f"{'--aggregate-report-evaluation' if self.args.aggregate_report_evaluation else ''} "
            f"--downstream-sequence-length { self.args.downstream_sequence_length} "
            f"-s {sample_tag if sample_tag != None else ''} "
            f"{vcf} {self.args.flank} {self.workdir}pvacseq_out_{sample_name}.fasta"
            )

        return command 
    
    def blastp(self, blastdb, fasta, sample_id):

        outfile = f'{self.workdir}blast_hits_{sample_id}_db_{os.path.basename(blastdb)}.tsv'

        if self.args.runtype == 'local':

            threads = 1

        else:

            threads = self.args.blast_threads

        command = (
            f'blastp -task blastp-short -db {blastdb} -query {fasta} -out {outfile}'
            f' -outfmt "6 qseqid sseqid qlen length nident qseq" -num_alignments 5 -num_threads {threads}'
            f' -comp_based_stats 0 -ungapped -seg no'
            )
        
        return command, outfile
    


class executor:

    def __init__(self):
        self.config = singleton.SharedConfig()
        self.args = self.config.args
        self.workdir = f'{os.path.abspath(self.config.workdir)}/'

    def run_command(self,command,command_name,mem='8G',time='04:00:00',env=None,threads = 1,module=None):

        if self.args.runtype == 'local':
            os.system(self.command)
            self.write_log(f'Command executed locally: {self.command}')
        
            job = 'run_local'

        elif self.args.runtype == 'cluster_slurm':

            with open(f'{self.workdir}run_{command_name}.sh', 'w') as f:
                f.write(f"""#!/bin/bash
#SBATCH -D {self.workdir}
#SBATCH -J {command_name}
#SBATCH -o {self.workdir}{command_name}.log
#SBATCH --no-requeue
#SBATCH -t {time}
#SBATCH --cpus-per-task {threads}
#SBATCH --mem {mem}\n\n
source ~/.bash_profile\n\n
module purge \n\n""")
                    

                if module:
                    
                    f.write(f'module load {module}\n\n')                

                if env:
                    
                    f.write(f'conda init\n\
    source ~/.bashrc\n\
    conda activate {env}\n\n')   

                f.write(f'{command}\n')

            job = subprocess.check_output(f'sbatch {self.workdir}run_{command_name}.sh', shell=True)
            
            print(str(job.decode('utf-8').strip()))

        elif self.args.runtype == 'cluster_SGE':
             
             print('Cluster SGE is not implemented yet')
        
        return job
    
    def observe_running(self, job):

        state = subprocess.check_output(f'squeue -o "%.18i %.9P %.40j %.8u %.2t %.10M %.6D %R"', shell=True)
                    
        while f'{job}'.encode('utf-8') in state:
            sleep (1)
            state = subprocess.check_output(f'squeue -o "%.18i %.9P %.40j %.8u %.2t %.10M %.6D %R"', shell=True)
            if f'{job}'.encode('utf-8') not in state:
                continue
                    
        return 'job ended successfully' 

    def write_log(self, message):

        with open(f'{self.workdir}.pipeline.log','w') as f:
            f.write(f'{datetime.now()}: {message}\n\n')    

class logging:

    def __init__(self):

        self.config = singleton.SharedConfig()
        self.args = self.config.args
        self.workdir = f'{os.path.abspath(self.config.workdir)}/'
        
    def write_log(self, message):

        with open(f'{self.workdir}.pipeline.log','w') as f:
            f.write(f'{datetime.now()}: {message}\n\n')