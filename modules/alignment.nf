nextflow.enable.dsl=2

process indexing {
    conda "bioconda::bwa-mem2=2.2.1"
    input:
    path(reference)
    output:
    tuple path (reference), path ("*.{0123,amb,ann,bwt.2bit.64,pac}")
    script:
    """
    bwa-mem2 index ${reference}
    """
}

process alignment {
    
    conda "bioconda::bwa-mem2=2.2.1 bioconda::samtools=1.16.1"

    input:
    tuple val(id), path(reads)
    tuple path(ref), path(idx)

    output:
    tuple val(id), path("${id}.bam")

    script:
    """
    
    bwa-mem2 mem \
        -t ${params.threads} \
        ${ref} \
        ${reads} | \
    samtools view -bS - > ${id}.bam
    """
}

process sort_bam {

    conda "bioconda::samtools=1.16.1"

    input:
    tuple val(id), path(bam)
    output:
    tuple val(id), path("${id}.sorted.bam"), path("${id}.sorted.bam.bai"), emit: align_sorted
    path "${id}.stats.txt", emit: align_stats
    script:
    """
    samtools sort -@ ${params.threads} -o ${id}.sorted.bam ${bam}

    samtools index ${id}.sorted.bam

    samtools stats ${id}.sorted.bam > ${id}.stats.txt
    """
}

workflow align {
    take:
    ch_for_alignment
    main:
    indexing(params.reference)

    alignment(ch_for_alignment,indexing.out)

    sortedCh = sort_bam(alignment.out)
    
    alignmentStats = sortedCh.align_stats
    emit: 
    alignmentStats
}