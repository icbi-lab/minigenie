process MINIGENIE {

    tag "$sample_name"
    label 'minigenie'

    conda ""
    container ""

    input:
    tuple val(sample_name), path(fasta1), path(fasta2), optional: true


    output:
    path "${sample_name}_minigenes.tsv", emit: minigenes_tsv


    script:
    def flags = []
    
    flags << "-i1 ${fasta1}"
    if (fasta2) flags <<  "-i2 ${fasta2}"
    flags << "-o ${sample_name}_minigenes.tsv"


    """
    python3 bin/minigenie.py \\
        ${flags.join(' ')}   \\
        ${task.ext.args ?: ''}      
    """
}