nextflow.enable.dsl=2


process get_reference {

    conda "conda-forge::ncbi-datasets-cli"

    input:
    val species_name

    output:
    
    path("reference.fasta"), emit: ref_seq
    path("annotation.gtf"), emit: ref_gtf
    env(DETECTED_TYPE), emit: type

    script:
    """
    
    datasets download taxonomy taxon "${species_name}"

    unzip -p ncbi_dataset.zip "ncbi_dataset/data/taxonomy_summary.tsv" > taxonomy_report.tsv

    rm ncbi_dataset.zip

    DOMAIN=\$(awk -F '\\t' 'NR==2 {print \$11}' taxonomy_report.tsv)

    echo "Detected Domain: \$DOMAIN"

    if [[ "\$DOMAIN" == "Bacteria" || "\$DOMAIN" == "Archaea" || "\$DOMAIN" == "Virus" ]]; then
        DETECTED_TYPE="prokaryote"
    else
        DETECTED_TYPE="eukaryote"
    fi
    
    echo "Pipeline Classification: \$DETECTED_TYPE"


    
    echo "Downloading Reference Genome for ${species_name}..."
    
    datasets download genome taxon "${species_name}" \
        --reference \
        --include genome,gtf \
        --filename download.zip

    unzip download.zip

    
    find ncbi_dataset/data -name "*_genomic.fna" -exec mv {} reference.fasta \\;
    find ncbi_dataset/data -name "*.gtf" -exec mv {} annotation.gtf \\;
    """
}

workflow get_species{
    main:
    REF = get_reference(params.species)
    ref_seq = REF.ref_seq
    ref_gtf = REF.ref_gtf
    type = REF.type
    emit:
    ref_seq
    ref_gtf
    type
}