// nextflow.enable.dsl=2

process singleQC {
    publishDir "$params.outputFolder/qc/singleEnd/"
    input:
    tuple val(id), path(reads)
    val threads
    output:
    path "${id}.fastqc_data.txt", emit: qc_text
    path "${id}.fastqc.zip", emit: qc_zip
    script:
    """
    fastqc ${reads[0]} -o ./ --threads $threads
    unzip -p ${id}_fastqc.zip "${id}_fastqc/fastqc_data.txt" > ${id}.fastqc_data.txt
    mv ${id}_fastqc.zip ${id}.fastqc.zip
    """
}