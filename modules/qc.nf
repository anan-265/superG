nextflow.enable.dsl=2

process singleQC {
    publishDir "$params.outputFolder"
    input:
    path fastq
    output:
    path "*"
    script:
    """
    fastqc $fastq
    """
}