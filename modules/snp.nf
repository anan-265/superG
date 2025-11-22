nextflow.enable.dsl=2

process freebayes {

    publishDir "$params.outputFolder/variants"
    
    conda "bioconda::freebayes=1.3.6" 

    input:
    tuple val(id), path(bam), path(bai)
    tuple path(ref), path(faidx) 

    output:
    tuple val(id), path("${id}.vcf"), emit: vcf

    script:
    """    
    freebayes \
        -f ${ref} \
        -p ${params.ploidy} \
        ${bam} > ${id}.vcf
    """
}

workflow variant_calling {
    take:
    ch_bams
    ch_faidx

    main:
    VCF = freebayes(ch_bams, ch_faidx)

    emit:
    vcf = VCF.vcf
}