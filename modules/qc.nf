nextflow.enable.dsl=2

process singleQC {
    publishDir "$params.outputFolder/qc/singleEnd/"
    input:
    tuple val(id), path(reads)
    val threads
    val multiQC
    val QCData
    output:
    path "${id}.fastqc_data.txt", emit: qc_text
    path "${id}.fastqc.zip", emit: qc_zip, optional: true
    path "${id}.fastqc.html", emit: qc_html, optional: true
    script:
    """
    fastqc ${reads[0]} -o ./ --threads $threads
    unzip -p ${id}_fastqc.zip "${id}_fastqc/fastqc_data.txt" > ${id}.fastqc_data.txt
    if [[ "${multiQC}" == "true" || "${QCData}" == "data" || "${QCData}" == "all" ]]; then
        mv ${id}_fastqc.zip ${id}.fastqc.zip
    else
        rm ${id}_fastqc.zip
    fi
    if [[ "${QCData}" == "html" || "${QCData}" == "all" ]]; then
        mv ${id}_fastqc.html ${id}.fastqc.html
    else
        if [[ "${QCData}" == "none" ]]; then
            echo "Deleting QC HTML Report"
        else
            echo "Warning: Invalid option: QCData= ${QCData}. Deleting HTML"
        fi
        rm ${id}_fastqc.html
    fi
    """
}

process pairQC {
    publishDir "$params.outputFolder/qc/singleEnd"
    input:
    tuple val(id), path(reads)
    val threads
    val multiQC
    val QCData
    output:
    tuple val(id), (path ("${id}.1.fastqc_data.txt"), path ("${id}.2.fastqc_data.txt")),emit: qc_textPE
    tuple val(id), (path ("${id}.1.fastqc.zip"), path ("${id}.2.fastqc.zip")),emit: qc_zipPE, optional: true
    tuple val(id), (path ("${id}.1.fastqc.html"), path ("${id}.2.fastqc.html")),emit: qc_htmlPE, optional: true
    script:
    """
    
}