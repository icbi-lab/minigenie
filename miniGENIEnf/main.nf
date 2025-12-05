nextflow.enable.dsl=2

include { MINIGENIE } from './workflows/minigenie.nf'

params.pvacseq     = params.pvacseq     ?: 'data/pvacseq/*.fa'
params.fusion      = params.fusion      ?: 'data/fusion/*.fa'
params.samplesheet = params.samplesheet ?: 'assets/samplesheet.csv'

workflow {
  pvacseq_in_ch = Channel.fromPath(params.pvacseq, checkIfExists: true)
  fusion_in_ch  = Channel.fromPath(params.fusion,  checkIfExists: true)

  // samplesheet columns: sample,fasta1,fasta2,barcodes,motifs(or motives),insert_len,optimize_codon
  minigenie_in_ch = Channel
    .fromPath(params.samplesheet, checkIfExists: true)
    .splitCsv(header:true)
    .map { r ->
      tuple(
        r.sample,
        file(r.fasta1),
        r.fasta2 ? file(r.fasta2) : null,
        file(r.barcodes),
        file(r.motifs ?: r.motives),
        (r.insert_len as Integer),
        (r.optimize_codon?.toBoolean() ?: false)
      )
    }

  MINIGENIE(pvacseq_in_ch, fusion_in_ch, minigenie_in_ch)

  // demo: show outputs
  MINIGENIE.pvacseq_out.view   { "PVACSEQ:   $it" }
  MINIGENIE.fusion_out.view    { "FUSION:    $it" }
  MINIGENIE.minigenie_out.view { "MINIGENIE: $it" }
}
