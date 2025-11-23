nextflow.enable.dsl = 2

process call_sv{
    
    conda "bioconda::delly=1.7.2 bioconda::bcftools=1.22"

    publishDir "$params.outputFolder/structural_variants", mode: 'copy'

    input:
    tuple val(id), path(bam), path("${id}.sorted.bam.bai")
    tuple path(reference), path("*fai")
    path("${reference.baseName}.dict")

    output:
    tuple val(id), path("${id}.sv.vcf"), emit: sv
    script:
    """
    delly call \
        -g ${reference} \
        -q 20 \
        -o ${id}.bcf \
        ${bam}

    bcftools view ${id}.bcf > ${id}.sv.vcf
    """
}

workflow get_structure_variants {
    take:
    bam
    faidx
    picard_dict
    ch_pe_ids

    main:
    ch_pe_bams_only = bam.join(ch_pe_ids)
    SV = call_sv(ch_pe_bams_only, faidx, picard_dict)
    emit:
    sv = SV.sv
}