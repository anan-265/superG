nextflow.enable.dsl = 2

process cnv_call {
    publishDir "${params.outdir}/cnv_calls", mode: 'copy'
    input:
    tuple val(id), path(bam), path(bai), val (SEPEFlag)
    tuple path(reference), path(fai)
    path(picard_dict)
    val (ploidy)

    output:
    path("${id}.cnv_calls.txt")
    script:
    """
    generate_config() {
        local WIN=\$1
        echo "[general]" > config.txt
        echo "chrLenFile=${fai}" >> config.txt
        echo "ploidy=${ploidy}" >> config.txt
        echo "window=\$WIN" >> config.txt
        echo "printNA=FALSE" >> config.txt

        echo "[sample]" >> config.txt
        echo "mateFile=${bam}" >> config.txt
        echo "inputFormat=BAM" >> config.txt
        echo "mateOrientation=${SEPEFlag}" >> config.txt
    }
    cat config.txt
    """
}

workflow cnv {
    take:
    bam
    reference
    picard_dict
    ploidy
    ch_pe_ids
    platform
    main:
    ch_pe_ids = ch_pe_ids.map { id -> [id[0], true]}

    bam
        .join(ch_pe_ids, remainder: true)
        .branch { id, sortedbam, bai, is_pe ->
            
            PE: is_pe == true
                return [id, sortedbam, bai]
            
            SE: true
                return [id, sortedbam, bai]
        }
        .set { ch_bams_split }
    
    bam_pe = ch_bams_split.PE
    if (platform.toString().toUpperCase() == 'ILLUMINA' || platform.toString().toUpperCase() != 'SOLID') {
    bam_pe = bam_pe.map { id, sortedbam, bai -> [id, sortedbam, bai, 'FR']}
    }
    else if (platform.toString().toUpperCase() == 'SOLID') {
    bam_pe = bam_pe.map { id, sortedbam, bai -> [id, sortedbam, bai, 'FF']}
    }

    bam_se = ch_bams_split.SE
    bam_se = bam_se.map { id, sortedbam, bai -> [id, sortedbam, bai, '0']}

    allBams = bam_pe.mix(bam_se)

    CALLED_CNVS = cnv_call(allBams, reference, picard_dict, ploidy)



}