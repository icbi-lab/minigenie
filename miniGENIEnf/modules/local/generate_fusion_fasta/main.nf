process GENERATE_FUSION_FASTA {

    tag "$sample_name"
    label 'fusion_fasta'

    conda ""
    container ""

    input:
    tuple val(sample_name), path(fusions)

    output:
    path "fusion_out_${sample_name}.fasta", emit: fusion_fasta


    script:
    def flags = []
    flags << "-i ${fusions}"
    flags << "-o fusion_out_${sample_name}.fasta"


    """
    python3 bin/fusion_fasta.py \\
        ${flags.join(' ')}   \\
        ${task.ext.args ?: ''}        
    """
}