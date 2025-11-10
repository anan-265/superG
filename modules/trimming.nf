nextflow.enable.dsl=2

process seTrimming {
    publishDir "$params.outputFolder/trimming/se/"
    input:
    tuple val(id), path(reads), path(qc_file)
    output:
    val(id), path("${id}.trimmed.fastq.gz")
    script:
    """
    #!/bin/bash -xue
    INPUT_READS="${reads}"
    echo "\$INPUT_READS"
    """
}