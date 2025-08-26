nextflow.enable.dsl=2

// Reuse your existing subworkflow
include { MINIGENIE as MINIGENIE_SW } from '../subworkflows/local/minigenie/main.nf'

/*
 * Pipeline-level workflow
 * Pass-through wrapper so main.nf can call MINIGENIE()
 */
workflow MINIGENIE {
  take:
    pvacseq_in_ch
    fusion_in_ch
    minigenie_in_ch

  main:
    MINIGENIE_SW(pvacseq_in_ch, fusion_in_ch, minigenie_in_ch)

  emit:
    pvacseq_out   = MINIGENIE_SW.pvacseq_out
    fusion_out    = MINIGENIE_SW.fusion_out
    minigenie_out = MINIGENIE_SW.minigenie_out
}