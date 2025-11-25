nextflow.enable.dsl = 2

process cnv_call {
    publishDir "${params.outdir}/cnv_calls", mode: 'copy'
    input:
    tuple val(id), path("${id}.sorted.bam"), path("${id}.sorted.bam.bai")
    tuple path(reference), path("*fai")
    path("${reference.baseName}.dict")

    output:
    path("${id}.cnv_calls.txt")
    script:
    """
    
    """
}