nextflow.enable.dsl=2

process indexing {
    conda "bioconda::bwa-mem2=2.2.1 bioconda::samtools=1.16.1 bioconda::picard=2.27.5"
    input:
    path(reference)
    output:
    tuple path (reference), path ("*.{0123,amb,ann,bwt.2bit.64,pac}"), emit:align_index
    tuple path(reference), path("*fai"), emit: samtools_faidx
    path("${reference.baseName}.dict"), emit: picard_dict
    script:
    """
    bwa-mem2 index ${reference}
    samtools faidx ${reference}
    picard CreateSequenceDictionary R=${reference} O=${reference.baseName}.dict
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
    RG="@RG\\tID:${id}\\tSM:${id}\\tPL:${params.platform}"

    bwa-mem2 mem \
        -t ${params.threads} \
        -R "\${RG}" \
        ${ref} \
        ${reads} | \
    samtools view -bS - > ${id}.bam
    """
}

process sort_bam {

    conda "bioconda::samtools=1.16.1 bioconda::picard=2.27.5"

    input:
    tuple val(id), path(bam)
    output:
    tuple val(id), path("${id}.sorted.bam"), path("${id}.sorted.bam.bai"), emit: align_sorted
    path "${id}.{stats,dup_metrics}.txt", emit: align_stats
    script:
    """
    samtools sort -@ ${params.threads} -o ${id}.temp.bam ${bam}

    picard MarkDuplicates I=${id}.temp.bam O=${id}.sorted.bam M=${id}.dup_metrics.txt ASSUME_SORTED=true REMOVE_DUPLICATES=false

    samtools index ${id}.sorted.bam

    samtools stats ${id}.sorted.bam > ${id}.stats.txt
    """
}

workflow align {
    take:
    refSeq
    ch_for_alignment
    main:
    INDEX = indexing(refSeq)
    align_index = INDEX.align_index
    samtools_faidx = INDEX.samtools_faidx
    picard_dict = INDEX.picard_dict


    alignment(ch_for_alignment,align_index)

    sortedCh = sort_bam(alignment.out)
    
    alignmentStats = sortedCh.align_stats
    align_sorted = sortedCh.align_sorted
    emit: 
    alignmentStats
    samtools_faidx
    align_sorted
    picard_dict
}