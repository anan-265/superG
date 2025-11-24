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

process visualise_sv {
    publishDir "$params.outputFolder/structural_variants", mode: 'copy'

    conda "bioconda::bcftools=1.16 conda-forge::r-base=4.2 conda-forge::r-circlize=0.4.15"

    input:
    tuple val(id), path(vcf)
    tuple path(ref), path(fai)

    output:
    path("${id}.sv.bed"), emit: bed
    path("${id}.circos.svg"), emit: plot
    script:
    """

    bcftools query -f '%CHROM\\t%POS\\t%INFO/END\\t%INFO/SVTYPE\\n' -i 'FILTER="PASS"' ${vcf} > ${id}.sv.bed

    cut -f 1,2 ${fai} > genome.lengths.txt

    Rscript -e "

    library(circlize);

    if (file.info('${id}.sv.bed')\\\$size == 0) {
        svg('${id}.circos.svg', width=10, height=10)
        plot(1, type='n', axes=FALSE, xlab='', ylab='')
        text(1, 1, 'No Structural Variants Found', cex=2)
        dev.off()
        quit()
    }

    genome_df <- read.table('genome.lengths.txt', header=FALSE)

    cytoband  <- data.frame(
        V1 = genome_df\\\$V1, 
        V2 = rep(0, nrow(genome_df)), 
        V3 = genome_df\\\$V2, 
        V4 = genome_df\\\$V1, 
        V5 = 'gneg'
    )

    sv_data <- (read.table('${id}.sv.bed', header=FALSE))

    svg('${id}.circos.svg', width=10, height=10)

    circos.par('track.height' = 0.1)
    circos.initializeWithIdeogram(cytoband, plotType = c('labels', 'axis', 'ideogram'))


    colnames(sv_data) <- c('chr', 'start', 'end', 'type')
        
    col_fun = function(type) {
        ifelse(type == 'DEL', '#E41A1C',
        ifelse(type == 'DUP', '#4DAF4A',
        ifelse(type == 'INV', '#377EB8', 
        '#FF7F00')))
    }
    circos.genomicTrack(sv_data, ylim = c(0, 1), panel.fun = function(region, value, ...) {
        circos.genomicRect(region, value, 
            ytop = 1, ybottom = 0,
            col = col_fun(value[[1]]), 
            border = NA, opacity = 0.6)
    })
    legend('bottomleft', 
        legend = c('Deletion', 'Duplication', 'Inversion', 'Insertion'),
        fill = c('#E41A1C', '#4DAF4A', '#377EB8', '#FF7F00'),
        title = 'SV Type')
        
    dev.off()    
    "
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
    SV_viz = visualise_sv(SV.sv, faidx)
    emit:
    sv = SV.sv
}