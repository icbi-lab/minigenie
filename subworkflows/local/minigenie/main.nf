// subworkflows/minigenie.nf
nextflow.enable.dsl=2

include { PVACSEQ_GENERATE_PROTEIN_FASTA } from '../../../modules/local/generate_protein_fasta/main'
include { GENERATE_FUSION_FASTA }          from '../../../modules/local/generate_fusion_fasta/main'
include { MINIGENIE as MINIGENIE_PROC }    from '../../../modules/minigenie/main'

workflow MINIGENIE {

    take:
      pvacseq_in_ch    // inputs for PVACSEQ_GENERATE_PROTEIN_FASTA
      fusion_in_ch     // inputs for GENERATE_FUSION_FASTA
      minigenie_in_ch  // inputs for MINIGENIE module

    main:
      PVACSEQ_GENERATE_PROTEIN_FASTA(pvacseq_in_ch)
      GENERATE_FUSION_FASTA(fusion_in_ch)
      MINIGENIE_PROC(minigenie_in_ch)

    emit:
      pvacseq_out   = PVACSEQ_GENERATE_PROTEIN_FASTA.out
      fusion_out    = GENERATE_FUSION_FASTA.out
      minigenie_out = MINIGENIE_PROC.out
      versions      = Channel.empty()   // keep placeholder; wire real versions later if needed
}