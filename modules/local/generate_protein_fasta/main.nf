process PVACSEQ_GENERATE_PROTEIN_FASTA {

    tag "$sample_name"
    label 'pvacseq'

    conda ""
    container 'griffithlab/pvactools'  
    
    input:
    tuple val(sample_name), val(sample_tag), path(vcf)
    path phased_vcf, optional: true
    path input_tsv, optional: true
    val pass_only
    val mutant_only
    val aggregate_report_evaluation
    val downstream_sequence_length
    val flank
    val step_size

    output:
    path "pvacseq_out_${sample_name}.fasta"
    path "cannonical_neoagenes_${sample_name}.fasta"

    script:
        def flags = []
        if (phased_vcf) flags << "-p ${phased_vcf}"
        if (input_tsv) flags << "--input-tsv ${input_tsv}"
        if (pass_only) flags << "--pass-only"
        if (mutant_only) flags << "--mutant-only"
        if (aggregate_report_evaluation) flags << "--aggregate-report-evaluation"
        flags << "--downstream-sequence-length ${downstream_sequence_length}"
        flags << "-s ${sample_tag ?: ''}"

        """
        pvacseq generate_protein_fasta \\
            ${flags.join(' ')} \\
            ${vcf} \\
            ${flank} \\
            pvacseq_out_${sample_name}.fasta &&
        
        python3 bin/sliding_window_on_fasta.py \\
            -f ${flank} \\
            -s ${step_size} \\
            -i pvacseq_out_${sample_name}.fasta \\
            -o cannonical_neoagenes_${sample_name}.fasta   
        """
}
