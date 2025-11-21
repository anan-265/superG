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
params.amplicon = false
params.ref = ''
params.reference = params.ref

//Imports of processes
include {singleQC} from './modules/qc.nf'
include {pairQC} from './modules/qc.nf'
include {multiQC} from './modules/qc.nf'
include {seTrimming} from './modules/trimming.nf'
include {peTrimming} from './modules/trimming.nf'
include {indexing} from './modules/alignment.nf'
include {alignment} from './modules/alignment.nf'
include {sort_bam} from './modules/alignment.nf'
include {singleQC as singleQCTrimmed} from './modules/qc.nf'
include {pairQC as pairQCTrimmed} from './modules/qc.nf'

//Workflow declaration
workflow {

    //Parsing of paired end files
    pairsR12 = channel.fromFilePairs("$params.inputFolder/*_{R1,R2}.fastq*")
    pairsFR = channel.fromFilePairs("$params.inputFolder/*_{F,R}.fastq*")
    pairs12 = channel.fromFilePairs("$params.inputFolder/*_{1,2}.fastq*")
    pairs = pairsR12.mix(pairsFR).mix(pairs12)
    def pairs_for_trimming = pairs
    pairs.view()

    //Getting single ends
    allFiles = channel.fromPath("${params.inputFolder}/*")
    // allFiles.view()
    singles = allFiles.filter {file -> !file.name.matches(/.*(_R1|_R2|_F|_R|_1|_2)\.(fastq|fq).*/)}
    singles = singles.filter {file -> file.name.matches(/.*(fastq|fq).*/)}
    singles = singles.map {file -> [file.simpleName, [file]]}
    def singles_for_trimming = singles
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
    
    ch_for_trim_se = singles_for_trimming.join(SEQC.qc_text).map { id, read_list, qc_file ->[ id, read_list[0], qc_file ]}
    // ch_for_trim_se.view()
    
    ch_for_trim_pe = pairs_for_trimming.join(PEQC.qc_textPE).map { tuple -> 
        def id = tuple[0]
        def reads = tuple[1]
        def qc1 = tuple[2]
        def qc2 = tuple[3]
        [id, reads[0], reads[1], qc1, qc2]
    }
    //.map { id , reads, qc_file -> [id, reads[0], reads[1], qc_file[0], qc_file[1]]}
    // ch_fo_trim_pe.view()

    seTrimming(ch_for_trim_se, params.amplicon)
    peTrimming(ch_for_trim_pe, params.amplicon)

    ch_aligned_se = seTrimming.out.map { id, file -> [ id, [file] ] }

    ch_aligned_pe = peTrimming.out.map { id, f1, f2 -> [ id, [f1, f2] ] }

    ch_for_alignment = ch_aligned_se.mix(ch_aligned_pe)

    // ch_for_alignment.view()

    indexing(params.reference)

    alignment(ch_for_alignment,indexing.out)


    sortedCh = sort_bam(alignment.out)
    
    alignmentStats = sortedCh.align_stats

    ch_se_trimmed_for_qc = seTrimming.out.map { id, file -> [ "${id}_trimmed", [file] ]}

    ch_pe_trimmed_for_qc = peTrimming.out.map { id, r1, r2 -> [ "${id}_trimmed", [r1, r2] ] }

    // ch_se_trimmed_for_qc.view()
    ch_pe_trimmed_for_qc.view()

    SEQCTrimmed = singleQCTrimmed(ch_se_trimmed_for_qc,params.threads,params.multiQC,params.QCData)
    PEQCTrimmed = pairQCTrimmed(ch_pe_trimmed_for_qc,params.threads,params.multiQC,params.QCData)
    qc_zipPETrimmed = PEQCTrimmed.qc_zipPE.map { id, file1, file2 -> [ id, [file1, file2] ]}


    if (params.multiQC) {
        se_pretrimmed_qc_zips = SEQC.qc_zip.map {id, zip -> zip}
        pe_pretrimmed_qc_zips = qc_zipPE.flatMap {id, files -> files}
        se_pretrimmed_qc_zips.mix(pe_pretrimmed_qc_zips).collect()
        .set { pretrimmed_zips }

        se_trimmed_qc_zips = SEQCTrimmed.qc_zip.map {id, zip -> zip}
        pe_trimmed_qc_zips = qc_zipPETrimmed.flatMap {id, files -> files}
        se_trimmed_qc_zips.mix(pe_trimmed_qc_zips).collect()
        .set { trimmed_zips }

        allZips = pretrimmed_zips.mix(trimmed_zips)
        allQC = allZips.mix(alignmentStats).collect()

        multiQC(allQC)
    }

}