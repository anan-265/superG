nextflow.enable.dsl=2

//Parameters declaration
params.in = ''
params.inputFolder = params.in
params.out = ''
params.outputFolder = params.out
params.t = 1
params.threads = params.t
params.a = false
params.assembled=params.a
params.mqc = false
params.multiQC = params.mqc
params.qc = 'none'
params.QCData = params.qc

//Imports of processes
include {singleQC} from './modules/qc.nf'
include {pairQC} from './modules/qc.nf'
include {multiQC} from './modules/qc.nf'

//Workflow declaration
workflow {

    //Parsing of paired end files
    pairsR12 = channel.fromFilePairs("$params.inputFolder/*_{R1,R2}.fastq*")
    pairsFR = channel.fromFilePairs("$params.inputFolder/*_{F,R}.fastq*")
    pairs12 = channel.fromFilePairs("$params.inputFolder/*_{1,2}.fastq*")
    pairs = pairsR12.mix(pairsFR).mix(pairs12)
    // pairs.view()

    //Getting single ends
    allFiles = channel.fromPath("${params.inputFolder}/*")
    // allFiles.view()
    singles = allFiles.filter {file -> !file.name.matches(/.*(_R1|_R2|_F|_R|_1|_2)\.(fastq|fq).*/)}
    singles = singles.filter {file -> file.name.matches(/.*(fastq|fq).*/)}
    singles = singles.map {file -> [file.simpleName, [file]]}
    // singles.view()


    //Workflow starts
    SEQC = singleQC(singles,params.threads,params.multiQC,params.QCData)
    // SEQC.qc_text.view { "QC text: $it" }
    // SEQC.qc_zip.view { "QC zip: $it" }
    // SEQC.qc_html.view { "QC html: $it" }
    PEQC = pairQC(pairs,params.threads,params.multiQC,params.QCData)
    // PEQC.qc_textPE.view { "QC text: $it" }
    // PEQC.qc_zipPE.view { "QC zip: $it" }
    // PEQC.qc_htmlPE.view { "QC html: $it" }
    qc_textPE = PEQC.qc_textPE.map {id, file1, file2 -> [id, [file1, file2]]}
    // qc_textPE.view()
    qc_zipPE = PEQC.qc_zipPE.map { id, file1, file2 -> [ id, [file1, file2] ]}
    // qc_zipPE.view()
    
    //Consolidation for multiQC-pretrimmed
    if (params.multiQC) {
        se_pretrimmed_qc_zips = SEQC.qc_zip
        pe_pretrimmed_qc_zips = qc_zipPE.flatMap {id, files -> files}
        se_pretrimmed_qc_zips.mix(pe_pretrimmed_qc_zips).collect()
        .set { pretrimmed_zips }

        multiQC(pretrimmed_zips)
    }


}