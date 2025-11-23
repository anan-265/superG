nextflow.enable.dsl=2

process freebayes {

    publishDir "$params.outputFolder/variants/germline"
    
    conda "bioconda::freebayes=1.3.6" 

    input:
    tuple val(id), path(bam), path(bai)
    tuple path(ref), path(faidx)
    path(picard_dict)

    output:
    tuple val(id), path("${id}.germline.vcf"), val("germline"), emit: vcf

    script:
    """    
    freebayes \
        -f ${ref} \
        -p ${params.ploidy} \
        ${bam} > ${id}.germline.vcf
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
    tuple val(id), path("${id}.somatic.eukaryote.vcf"), val("somatic"), emit: vcf

    script:
    """
    gatk Mutect2 \
        -R ${ref} \
        -I ${bam} \
        -O ${id}.somatic.eukaryote.vcf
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
    tuple val(id), path("${id}.somatic.prokaryote.vcf"), val("somatic"), emit: vcf

    script:
    """
    lofreq call-parallel \
        --pp-threads ${params.threads} \
        -f ${ref} \
        -o ${id}.somatic.prokaryote.vcf \
        ${bam}
    """
}

process snpeff_db {
    conda "bioconda::snpeff=5.3"

    input:
    path(fasta)
    path(gff)

    output:
    path ("data"), emit: snpeff_db_dir
    script:
    """
    mkdir -p data
    mkdir -p data/custom_genome

    ln -s \$(realpath ${fasta}) data/custom_genome/sequences.fa
    ln -s \$(realpath ${gff}) data/custom_genome/genes.gff
    

    echo "data.dir = ./data" > snpeff.config
    echo "custom_genome.genome : Custom Genome" >> snpeff.config

    snpEff build -gff3 -noCheckCds -noCheckProtein -c snpeff.config -v custom_genome
    """
}

process annotateVariants {
    conda "bioconda::snpeff=5.3"

    publishDir "${params.outputFolder}/variants/${type}", mode: 'copy'

    input:
    tuple val(id), path (vcf), val(type)
    path(data)

    output:
    tuple val(id), path("*annotated.vcf"), path ("${id}.${type}.snpeff.html"), emit: annotated_variants
    script:
    """
    echo "data.dir = ./data" > snpeff.config
    echo "custom_genome.genome : Custom Genome" >> snpeff.config

    snpEff ann \
        -c snpeff.config \
        -v \
        custom_genome \
        ${vcf} > ${id}.${type}.annotated.vcf \
        -s ${id}.${type}.snpeff.html
    """

}

workflow variant_calling {
    take:
    ch_bams
    ch_faidx
    ch_picard_dict
    type
    ref_seq
    ref_gff

    main:
    germVCF = freebayes(ch_bams, ch_faidx, ch_picard_dict)
    germVariants = germVCF.vcf

    ch_bams_with_type = ch_bams.combine(type)

    ch_bams_with_type.branch {
        // Condition 1: It's a bug
        prokaryote: it[3] == 'prokaryote'
        // Condition 2: It's a eukaryote
        eukaryote:  it[3] == 'eukaryote'
    }.set { routed_inputs }

    ch_for_lofreq = routed_inputs.prokaryote.map { id, b, i, t -> [id, b, i] }
    ch_for_mutect = routed_inputs.eukaryote.map  { id, b, i, t -> [id, b, i] }

    somaticVCFlofreq = lofreq(ch_for_lofreq, ch_faidx, ch_picard_dict)
    somaticVCFmutect2 = mutect2(ch_for_mutect, ch_faidx, ch_picard_dict)

    somaticVariants = somaticVCFlofreq.vcf.mix(somaticVCFmutect2)

    allVariants = germVariants.mix(somaticVariants)



    SNPDB = snpeff_db(ref_seq, ref_gff)

    // germlineAnnotated = annotateGermline(germVariants, SNPDB.snpeff_db_dir)

    ANNOTATED = annotateVariants(allVariants, SNPDB.snpeff_db_dir)

    emit:
    germVariants
    somaticVariants
}