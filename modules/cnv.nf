nextflow.enable.dsl = 2

process cnv_call {
    conda "bioconda::control-freec=11.6 bioconda::samtools=1.16 conda-forge::r-base=4.2"
    publishDir "${params.outputFolder}/cnv_calls", mode: 'copy'
    input:
    tuple val(id), path(bam), path(bai), val (SEPEFlag)
    tuple path(reference), path(fai)
    path(picard_dict)
    val (ploidy)

    output:
    path("${id}_CNVs"), emit: cnvs, optional: true
    path("${id}.ratio.txt"), emit: ratio, optional: true
    path("${id}_summary.txt"), emit: summary
    script:
    """
    mkdir -p chromosomes
    awk '/^>/ {out="chromosomes/" substr(\$1,2) ".fa"; print > out} !/^>/ {print >> out}' ${reference}
    generate_config() {
        local WIN=\$1
        echo "[general]" > config.txt
        echo "chrLenFile=${fai}" >> config.txt
        echo "ploidy=${ploidy}" >> config.txt
        echo "window=\$WIN" >> config.txt
        echo "printNA=FALSE" >> config.txt
        echo "chrFiles=chromosomes/" >> config.txt
        echo "outputDir=." >> config.txt

        echo "[sample]" >> config.txt
        echo "mateFile=${bam}" >> config.txt
        echo "inputFormat=BAM" >> config.txt
        echo "mateOrientation=${SEPEFlag}" >> config.txt
    }

    generate_config 1000

    echo "Attempt 1 - Running FREEC with window size 1000 (High Resolution)"

    if freec -conf config.txt; then
        echo "Attempt 1 Success." > "${id}_summary.txt"
    else
        echo "Attempt 1 Failed. Retrying with lower resolution of 10000" > "${id}_summary.txt"
        
        generate_config 10000
        
        if freec -conf config.txt; then
            echo "Attempt 2 Success." >> "${id}_summary.txt"
        else
            echo "Attempt 2 Failed. Retrying with lower resolution of 50000" >> "${id}_summary.txt"
            
            generate_config 50000
            
            if freec -conf config.txt; then
                echo "Attempt 3 Success." >> "${id}_summary.txt"
            else
                echo "Attempt 3 Failed. Exiting." >> "${id}_summary.txt"
            fi
        fi
    fi

    if [ -f "${bam}_CNVs" ]; then
        mv "${bam}_CNVs" "${id}_CNVs"
    fi
    
    if [ -f "${bam}_ratio.txt" ]; then
        mv "${bam}_ratio.txt" "${id}.ratio.txt"
    fi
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