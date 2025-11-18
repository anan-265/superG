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