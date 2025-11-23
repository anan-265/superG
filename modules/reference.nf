nextflow.enable.dsl=2


process get_reference {

    conda "conda-forge::ncbi-datasets-cli conda-forge::jq"

    input:
    val species_name

    output:
    
    path("reference.fasta"), emit: ref_seq
    path("annotation.gff"), emit: ref_gff
    env(DETECTED_TYPE), emit: type
    env(ACCESSION), emit: accession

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
    ACCESSION=\$(datasets summary genome taxon "${species_name}" --reference --assembly-source RefSeq | jq -r '.reports | sort_by(.accession) | .[0].accession')
    datasets download genome accession "\${ACCESSION}" --include genome,gff3,cds,protein --filename download.zip

    unzip download.zip

    
    find ncbi_dataset/data -name "*_genomic.fna" ! -name "*_cds_from_*" ! -name "*_rna_from_*" -exec mv {} reference.fasta \\;
    find ncbi_dataset/data -name "*.gff" -exec mv {} annotation.gff \\;


    """
}

workflow get_species{
    main:
    REF = get_reference(params.species)
    println("Accession ID chosen:")
    REF.accession.view()
    emit:
    ref_seq = REF.ref_seq
    ref_gff = REF.ref_gff
    type = REF.type
}