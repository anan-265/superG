nextflow.enable.dsl=2

process seTrimming {
    publishDir "$params.outputFolder/trimming/se/"
    input:
    tuple val(id), path(reads), path(qc_file)
    output:
    tuple val(id), path("${id}.trimmed.fastq.gz")
    script:
    """
    #!/bin/bash -xue
    INPUT_READS="${reads}"
    echo "\$INPUT_READS"
    INPUT_QC="${qc_file}"
    echo "\$INPUT_QC"

    basic_stats() {
    TOTAL_SEQUENCES=\$(awk '/Total Sequences/ {print \$3}' \$1)
    TOTAL_BASES=\$(awk '/Total Bases/ {print \$3}' \$1)
    SEQUENCE_LENGTH=\$(awk '/Sequence length/ {print \$3}' \$1)
    GC_PERCENT=\$(awk '/%GC/ {print \$2}' \$1)

    echo "TOTAL_SEQUENCES=\$TOTAL_SEQUENCES"
    echo "TOTAL_BASES=\$TOTAL_BASES"
    echo "SEQUENCE_LENGTH=\$SEQUENCE_LENGTH"
    echo "GC_PERCENT=\$GC_PERCENT"
    }    

    per_base_sequence_quality() {
    
    }

    basic_stats "\${INPUT_QC}"
    """
}