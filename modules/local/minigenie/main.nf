process MINIGENIE {

    tag "$sample_name"
    label 'minigenie'

    conda ""
    container ""

    input:
    tuple val(sample_name), path(fasta1), path(fasta2), optional: true
    path barcodes
    path motives
    val insert_len
    val optimize_codon, optional: true
  

    output:
    path "${sample_name}_minigenes.tsv", emit: minigenes_tsv


    script:
    def flags = []
    
    flags << "-i1 ${fasta1}"
    if (fasta2) flags <<  "-i2 ${fasta2}"
    if (optimize_codon) flags << "-oc"
    flags << "-l ${insert_len}"
    flags << "-b ${barcodes}"
    flags << "-m ${motives}"
    flags << "-o ${sample_name}_minigenes.tsv"


    """
    python3 bin/minigenie.py \\
        ${flags.join(' ')}   \\
        ${task.ext.args ?: ''}      
    """
}