nextflow.enable.dsl=2

process singleQC {
    
    conda "bioconda::fastqc"
    
    publishDir "$params.outputFolder/qc/singleEnd/", mode: 'copy'
    input:
    tuple val(id), path(reads)
    val threads
    val multiQC
    val QCData
    output:
    tuple val(id), path ("${id}.fastqc_data.txt"), emit: qc_text
    tuple val(id), path ("${id}_fastqc.zip"), emit: qc_zip, optional: true
    tuple val(id), path ("${id}.fastqc.html"), emit: qc_html, optional: true
    script:
    """
    fastqc ${reads[0]} -o ./ --threads $threads
    unzip -p ${id}_fastqc.zip "${id}_fastqc/fastqc_data.txt" > ${id}.fastqc_data.txt
    if [[ "${multiQC}" == "true" || "${QCData}" == "data" || "${QCData}" == "all" ]]; then
        #mv ${id}_fastqc.zip ${id}_fastqc.zip
        echo "Keeping fastqc files"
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
    
    conda "bioconda::fastqc"

    publishDir "$params.outputFolder/qc/pairEnd", mode: 'copy'
    input:
    tuple val(id), path(reads)
    val threads
    val multiQC
    val QCData
    output:
    tuple val(id), path ("${id}.1.fastqc_data.txt"), path ("${id}.2.fastqc_data.txt"),emit: qc_textPE
    tuple val(id), path ("${id}.1_fastqc.zip"), path ("${id}.2_fastqc.zip"),emit: qc_zipPE, optional: true
    tuple val(id), path ("${id}.1.fastqc.html"), path ("${id}.2.fastqc.html"),emit: qc_htmlPE, optional: true
    script:
    """
    FORWARD="${reads[0].simpleName}"
    REVERSE="${reads[1].simpleName}"
    
    fastqc ${reads[0]} -o ./ --threads $threads
    unzip -p \${FORWARD}_fastqc.zip "\${FORWARD}_fastqc/fastqc_data.txt" > ${id}.1.fastqc_data.txt
    
    fastqc ${reads[1]} -o ./ --threads $threads
    unzip -p \${REVERSE}_fastqc.zip "\${REVERSE}_fastqc/fastqc_data.txt" > ${id}.2.fastqc_data.txt

    if [[ "${multiQC}" == "true" || "${QCData}" == "data" || "${QCData}" == "all" ]]; then
        mv \${FORWARD}_fastqc.zip ${id}.1_fastqc.zip
        mv \${REVERSE}_fastqc.zip ${id}.2_fastqc.zip
        echo "Keeping fastqc files"
    else
        rm \${FORWARD}_fastqc.zip
        rm \${REVERSE}_fastqc.zip
    fi
    if [[ "${QCData}" == "html" || "${QCData}" == "all" ]]; then
        mv \${FORWARD}_fastqc.html ${id}.1.fastqc.html
        mv \${REVERSE}_fastqc.html ${id}.2.fastqc.html
    else
        if [[ "${QCData}" == "none" ]]; then
            echo "Deleting QC HTML Report"
        else
            echo "Warning: Invalid option: QCData= ${QCData}. Deleting HTML"
        fi
        rm \${FORWARD}_fastqc.html
        rm \${REVERSE}_fastqc.html
    fi
    """
}

process multiQC {

    conda "bioconda::multiqc"

    publishDir "$params.outputFolder/multiQC/", mode: 'copy'
    input:
    path(QC)
    output:
    path "*.html"
    script:
    """
    ls
    multiqc .
    """
}


workflow QC {

    take:
    singles
    pairs
    
    main:
    //Workflow starts
    SEQC = singleQC(singles,params.threads,params.multiQC,params.QCData)
    // SEQC.qc_text.view { "QC text: $it" }
    // SEQC.qc_zip.view { "QC zip: $it" }
    // SEQC.qc_html.view { "QC html: $it" }

    qc_zip = SEQC.qc_zip
    qc_text = SEQC.qc_text
    PEQC = pairQC(pairs,params.threads,params.multiQC,params.QCData)
    // PEQC.qc_textPE.view { "QC text: $it" }
    // PEQC.qc_zipPE.view { "QC zip: $it" }
    // PEQC.qc_htmlPE.view { "QC html: $it" }
    qc_textPE = PEQC.qc_textPE.map {id, file1, file2 -> [id, [file1, file2]]}
    // qc_textPE.view()
    qc_zipPE = PEQC.qc_zipPE.map { id, file1, file2 -> [ id, [file1, file2] ]}
    // qc_zipPE.view()
    
    //Consolidation for multiQC-pretrimmed

    emit:
    qc_text
    qc_textPE
    qc_zip
    qc_zipPE
}