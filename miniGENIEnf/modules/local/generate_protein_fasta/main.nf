process PVACSEQ_GENERATE_PROTEIN_FASTA {

    tag "$sample_name"
    label 'pvacseq'

    conda ""
    container 'griffithlab/pvactools'  
    
    input:
    tuple val(sample_name), val(sample_tag), path(vcf)
    path phased_vcf, optional: true
    path input_tsv, optional: true
    val flank
    val step_size

    output:
    path "pvacseq_out_${sample_name}.fasta"
    path "cannonical_neoagenes_${sample_name}.fasta"

    script:
        def flags = []
        if (phased_vcf) flags << "-p ${phased_vcf}"
        if (input_tsv) flags << "--input-tsv ${input_tsv}"
        flags << "-s ${sample_tag ?: ''}"

        """
        pvacseq generate_protein_fasta \\
            ${flags.join(' ')} \\
            ${task.ext.args ?: ''} \\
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
