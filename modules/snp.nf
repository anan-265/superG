nextflow.enable.dsl=2

process freebayes {

    publishDir "$params.outputFolder/variants/germline"
    
    conda "bioconda::freebayes=1.3.6" 

    input:
    tuple val(id), path(bam), path(bai)
    tuple path(ref), path("*fai"), path("${ref.baseName}.dict")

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

process mutect2 {

    publishDir "$params.outputFolder/variants/somatic_eukaryote"

    conda "bioconda::gatk4=4.4.0.0"

    input:
    tuple val(id), path(bam), path(bai)
    tuple path(ref), path(faidx)
    path(picard_dict)

    output:
    tuple val(id), path("${id}.vcf"), emit: vcf

    script:
    """
    gatk Mutect2 \
        -R ${ref} \
        -I ${bam} \
        -O ${id}.vcf
    """

}

process lofreq {
    publishDir "$params.outputFolder/variants/somatic_microbe"

    conda "bioconda::lofreq=2.1.5"

    input:
    tuple val(id), path(bam), path(bai)
    tuple path(ref), path(faidx)
    path(picard_dict)

    output:
    tuple val(id), path("${id}.vcf"), emit: vcf

    script:
    """
    lofreq call-parallel \
        --pp-threads ${params.threads} \
        -f ${ref} \
        -o ${id}.vcf \
        ${bam}
    """
}

workflow variant_calling {
    take:
    ch_bams
    ch_faidx
    ch_picard_dict

    main:
    // VCF = freebayes(ch_bams, ch_faidx)
    // VCF = mutect2(ch_bams, ch_faidx, ch_picard_dict)
    VCF = lofreq(ch_bams, ch_faidx, ch_picard_dict)

    emit:
    vcf = VCF.vcf
}