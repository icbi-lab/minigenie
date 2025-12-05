nextflow.enable.dsl=2

// Reuse your existing subworkflow
include { MINIGENIE as MINIGENIE_SW } from '../subworkflows/local/minigenie/main.nf'

/*
 * Pipeline-level workflow
 * Pass-through wrapper so main.nf can call MINIGENIE()
 */

def clean(x) {
    def s = x?.toString()?.trim()
    return (s && !s.equalsIgnoreCase('NA')) ? x : null
}

workflow MINIGENIE {

    main:
        input_ch = Channel
            .fromSamplesheet(params.input)
            .map { meta, vcf, vcf_phased, input_tsv, fusions ->

                // sanitize optional columns
                vcf_phased = clean(vcf_phased)
                input_tsv  = clean(input_tsv)
                fusions    = clean(fusions)

                // emit tuple with all values
                [meta, vcf, vcf_phased, input_tsv, fusions]
            }

        // fan-out into the channels expected by MINIGENIE_SW
        vcf_ch            = input_ch.map { meta, vcf, _vcf_phased, _input_tsv, _fusions -> [ meta, [vcf] ] }
        phased_vcf_ch     = input_ch.map { _meta, _vcf, vcf_phased, _input_tsv, _fusions -> vcf_phased }
        pvacseq_in_tsv_ch = input_ch.map { _meta, _vcf, _vcf_phased, input_tsv, _fusions -> input_tsv }
        fusion_table_ch   = input_ch.map { _meta, _vcf, _vcf_phased, _input_tsv, fusions -> fusions }

        // call subworkflow with named arguments
        MINIGENIE_SW(
            vcf_ch,
            phased_vcf_ch,
            pvacseq_in_tsv_ch,
            params.pass,
            params.mutant,
            params.agg_rep_eval,
            params.down_seq_lengt,
            params.sample_tag,
            fusion_table_ch,
            params.flank_size,
            params.step_size,
            Channel.empty()
        )


    emit:
        pvacseq_out   = MINIGENIE_SW.pvacseq_out
        fusion_out    = MINIGENIE_SW.fusion_out
        minigenie_out = MINIGENIE_SW.minigenie_out
        versions      = MINIGENIE_SW.versions
}
