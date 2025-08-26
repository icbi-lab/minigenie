process generate_fusion_fasta {

    tag "$sample_name"
    label 'fusion_fasta'

    conda ""
    container ""

    input:
    tuple val(sample_name), path(fusions)
    val flank
    val step_size

    output:
    path "fusion_out_${sample_name}.fasta", emit: fusion_fasta


    script:
    def flags = []
    flags << "-i ${fusions}"
    flags << "-f ${flank}"
    flags << "-s ${step_size}"
    flags << "-o fusion_out_${sample_name}.fasta"


    """
    python3 bin/fusion_fasta.py \\
        ${flags.join(' ')}         
    """
}