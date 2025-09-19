nextflow.enable.dsl=2

include { PVACSEQ_GENERATE_PROTEIN_FASTA } from '../../../modules/local/generate_protein_fasta/main'
include { GENERATE_FUSION_FASTA }          from '../../../modules/local/generate_fusion_fasta/main'
include { MINIGENIE as MINIGENIE_PROC }    from '../../../modules/local/minigenie/main'


workflow MINIGENIE {

    take:
        vcf                 
        phased_vcf          
        pvacseq_in_tsv                  
        fusion_table        
        flank_size          
        step_size           
        ch_versions

    main:

        PVACSEQ_GENERATE_PROTEIN_FASTA(
            vcf,                 
            phased_vcf,          
            pvacseq_in_tsv,           
            flank_size,          
            step_size            
        )

        GENERATE_FUSION_FASTA(
            fusion_table, 
        )

        pvac_keyed   = PVACSEQ_GENERATE_PROTEIN_FASTA.out.map { sample, fasta -> tuple(sample, 'pvac',   fasta) }
        
        fusion_keyed = GENERATE_FUSION_FASTA.out.map { sample, fasta -> tuple(sample, 'fusion', fasta) }


        combined_fastas = pvac_keyed.mix(fusion_keyed)

        MINIGENIE_PROC(
            combined_fastas,
        )

    emit:
      pvacseq_out   = PVACSEQ_GENERATE_PROTEIN_FASTA.out
      fusion_out    = GENERATE_FUSION_FASTA.out
      minigenie_out = MINIGENIE_PROC.out
      versions      = ch_versions
}
