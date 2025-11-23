nextflow.enable.dsl=2

process seTrimming {

    conda "bioconda::fastp"
    
    publishDir "$params.outputFolder/trimming/se/"
    input:
    tuple val(id), path(reads), path(qc_file)
    val(ampliconFlag)
    output:
    tuple val(id), path("${id}_trimmed.fastq.gz")
    script:
    """
    #!/bin/bash -ue

    #Variable Declaration
    INPUT_READS="${reads}"
    #echo "\$INPUT_READS"
    INPUT_QC="${qc_file}"
    #echo "\$INPUT_QC"

    #Functions Declaration

    basic_stats() {
    local TOTAL_SEQUENCES=\$(awk '/Total Sequences/ {print \$3}' \$1)
    local TOTAL_BASES=\$(awk '/Total Bases/ {print \$3}' \$1)
    local SEQUENCE_LENGTH=\$(awk '/Sequence length/ {print \$3}' \$1)
    local GC_PERCENT=\$(awk '/%GC/ {print \$2}' \$1)

    echo "TOTAL_SEQUENCES=\$TOTAL_SEQUENCES"
    echo "TOTAL_BASES=\$TOTAL_BASES"
    echo "SEQUENCE_LENGTH=\$SEQUENCE_LENGTH"
    echo "GC_PERCENT=\$GC_PERCENT"
    }    

    per_base_sequence_quality() {
    awk '/>>Per base sequence quality/,/>>END_MODULE/' "\$1" | \\
    tail -n +3 | \\
    head -n -1 | \\
    awk '
    # This block runs for every line in the table
    {
        sum_mean += \$2
        sum_median += \$3
        sum_q1 += \$4
        sum_q3 += \$5
        sum_10th += \$6
        sum_90th += \$7
    }

    END {
        if (NR > 0) {
            avg_mean = sum_mean / NR
            avg_median = sum_median / NR
            avg_q1 = sum_q1 / NR
            avg_q3 = sum_q3 / NR
            avg_10th = sum_10th / NR
            avg_90th = sum_90th / NR
            floor_avg_q1 = int(avg_q1)
            
            print avg_mean, avg_median, avg_q1, floor_avg_q1, avg_q3, avg_10th, avg_90th
            }
        }'
    }

    per_sequence_quality_scores() {
    awk '/>>Per sequence quality scores/,/>>END_MODULE/' "\$1" | \\
    tail -n +3 | \\
    head -n -1 | \\
    awk '
    {
        sum_count += \$2
        sum_wgt_qual += \$1 * \$2
    }

    END {
        if (NR > 0) {
            avg_count = sum_count / NR
            avg_wgt_qual = sum_wgt_qual / sum_count
            print avg_count, avg_wgt_qual
            }
        }'
    }


    per_base_sequence_content() {
    awk '/>>Per base sequence content/,/>>END_MODULE/' "\$1" | \\
    tail -n +3 | \\
    head -n -1 | \\
    awk '
    {
        deviation = sqrt((\$2 - 25) * (\$2 - 25) + (\$3 - 25) * (\$3 - 25) + (\$4 - 25) * (\$4 - 25) + (\$5 - 25) * (\$5 - 25))
        print \$1"\\t"deviation"\\n"
    }
    ' 
    }

    per_base_n_content() {
    awk '/>>Per base N content/,/>>END_MODULE/' "\$1" | \\
    tail -n +3 | \\
    head -n -1 | \\
    awk '
    {
        n = split(\$1, a, "-")
        start = a[1]
        end = a[n]
        for (i = start; i <= end; i++) {
        print i"\\t"\$2
            }
    }
    ' | \
    sort -k 2,2n -k 1,1n | \
    awk '
    {
        n_counts[NR] = \$2
    }
    END {
    idx = int(NR * 0.95)
    if (idx == 0) {
            idx = 1
        }
    print n_counts[idx]
    }
    '
    }

    get_duplication_flag() {
    local DUP_STATUS=\$( \
        awk '/^>>Sequence Duplication Levels/' "\$1" | \
        awk '{print \$NF}' \
    )
    if [[ "${ampliconFlag}" == "true" ]]; then
        echo "" 
    elif [[ "\${DUP_STATUS}" == "fail" ]]; then
        echo "--dedup"
    else
        echo ""
    fi
    }

    get_adapter_trim_flag() {

    local STATUS=\$( \
    awk '/^>>Adapter Content/' "\$1" | \
    awk '{print \$NF}' \
    )
    if [[ "\${STATUS}" == "pass" ]]; then
    echo "--disable_adapter_trimming"
    else
    echo ""
    fi
    }

    #Declaration of functions that determine parameters of fastp

    get_deviation_clip_length() {

        local DEV_TABLE="\$1"
        local THRESHOLD=10
        local WINDOW_SIZE=3
        local CONSECUTIVE_STABLE=3

        # T=10, w=3, m=3 windowed rule
        echo "\${DEV_TABLE}" | awk -v T="\$THRESHOLD" -v W="\$WINDOW_SIZE" -v M="\$CONSECUTIVE_STABLE" '
        {
            D[\$1] = \$2
            if (\$1 > max_pos) max_pos = \$1
        }
        END {
            N = max_pos
            
            for (r = 1; r <= N - W - M + 2; r++) {
                
                all_windows_good = 1

                for (m_idx = 0; m_idx < M; m_idx++) {                   
                    i = r + m_idx
                    
                    window_sum = 0
                    for (w_idx = 0; w_idx < W; w_idx++) {
                        window_sum += D[i + w_idx]
                    }
                    window_mean = window_sum / W
                    
                    if (window_mean > T) {
                        all_windows_good = 0
                        break
                    }
                }
                
                if (all_windows_good == 1) {
                    print r - 1
                    exit
                }
            }
            

            last_bad_pos = 0
            for (i = 1; i <= N; i++) {
                if (D[i] > T) {
                    last_bad_pos = i
                }
            }
            print last_bad_pos
        }'
    }

    get_avg_qual_flag() {
        local AVG_QUAL=\$1
        local THRESHOLD=27
        local FILTER_VALUE=20

        local IS_HIGH_QUAL=\$(echo "\${AVG_QUAL} \${THRESHOLD}" | awk '\$1 > \$2 {print "true"}')

        if [[ "\$IS_HIGH_QUAL" == "true" ]]; then
            echo "--average_qual \${FILTER_VALUE}"
        else
            echo ""
        fi
    }

    get_n_clip_length() {
        local INPUT_FILE="\$1"
        local N_THRESHOLD="\$2"
        local CONSECUTIVE_STABLE=3

        local N_COUNT_TABLE=\$( \\
        awk '/>>Per base N content/,/>>END_MODULE/' "\$INPUT_FILE" | \\
        tail -n +3 | \\
        head -n -1 | \\
        awk '{
            n = split(\$1, a, "-");
            start = a[1];
            end = a[n];
            for (i = start; i <= end; i++) {
                print i"\\t"\$2;
            }
        }' \\
    )

    echo "\${N_COUNT_TABLE}" | awk -v T="\$N_THRESHOLD" -v M="\$CONSECUTIVE_STABLE" '
    BEGIN {
        stable_count = 0
        L = 0
        done = 0
    }
    {
        if (\$2 > T) { 
            stable_count = 0
            L = \$1
        } else {
            stable_count++
        }
        
        if (stable_count >= M) {
            print L
            done = 1
            exit
        }
    }
    END {
        if (done == 0) {
            print L
        }
    }'
    }

    #Functions execution and metrics extraction

    basic_stats "\${INPUT_QC}"

    read AVG_MEAN AVG_MEDIAN AVG_Q1 FLOOR_AVG_Q1 AVG_Q3 AVG_10P AVG_90P <<< \$(per_base_sequence_quality "\$INPUT_QC") 
    #echo "\$AVG_MEAN \$AVG_MEDIAN \$AVG_Q1 \$FLOOR_AVG_Q1 \$AVG_Q3 \$AVG_10P \$AVG_90P"

    read AVG_COUNT AVG_WGT_QUAL <<< \$(per_sequence_quality_scores "\$INPUT_QC")
    #echo "\$AVG_COUNT \$AVG_WGT_QUAL"

    deviation_table="\$(per_base_sequence_content "\$INPUT_QC")"
    DEV_TABLE="\$(echo "\${deviation_table}" | \\
    awk '
    {
        n = split(\$1, a, "-")
        upper_limit = a[n]
        print upper_limit"\\t"\$2
    }
    ')"

    N_THRESHOLD="\$(per_base_n_content "\$INPUT_QC")"
    #echo "\${N_THRESHOLD}"

    DEDUP_FLAG="\$(get_duplication_flag "\$INPUT_QC")"
    #echo "\${DEDUP_FLAG}"

    ADAPTER_FLAG="\$(get_adapter_trim_flag "\$INPUT_QC")"
    #echo "\${ADAPTER_FLAG}"

    #Declaration of fastp parameters
    if [ "\${FLOOR_AVG_Q1}" -gt 30 ]; then
        echo "Q1 Floor (\${FLOOR_AVG_Q1}) exceeds fastp limit. Capping at 30."
        FLOOR_AVG_Q1=30
    fi
    QUAL_AND_MEAN="--cut_right -M \${FLOOR_AVG_Q1} -q \${FLOOR_AVG_Q1}"

    AVG_QUAL_FLAG=\$(get_avg_qual_flag "\${AVG_WGT_QUAL}")
    #echo "\${AVG_QUAL_FLAG}"

    CLIP_LENGTH_DEV=\$(get_deviation_clip_length "\${DEV_TABLE}")
    
    #echo "Data-driven 5' (Deviation) clip length: \${CLIP_LENGTH_DEV}"

    CLIP_LENGTH_N=\$(get_n_clip_length "\$INPUT_QC" "\${N_THRESHOLD}")
    #echo "Data-driven 5' (N Content) clip length: \${CLIP_LENGTH_N}"
    
    MAX_CLIP=\$(echo "\${CLIP_LENGTH_DEV} \${CLIP_LENGTH_N}" | awk '\$1 > \$2 {print \$1} \$2 >= \$1 {print \$2}')
    #echo "\${MAX_CLIP}"
    L_clip="--trim_front1 \${MAX_CLIP}"
    #echo "\${L_clip}"
    
    #fastp command construction
    CMD="fastp -i \${INPUT_READS} -o ${id}_trimmed.fastq.gz \${DEDUP_FLAG} \${ADAPTER_FLAG} \${QUAL_AND_MEAN} \${AVG_QUAL_FLAG} \${L_clip} -w ${params.threads}"

    echo "Running Command: \${CMD}"

    \${CMD}

    echo "Command complete"

    """
}

process peTrimming {

    conda "bioconda::fastp"

    publishDir "$params.outputFolder/trimming/pe/"
    
    input:
    tuple val(id), path(reads1), path(reads2), path(qc_file1), path(qc_file2)
    val ampliconFlag
    
    output:
    tuple val(id), path("${id}_trimmed_1.fastq.gz"), path("${id}_trimmed_2.fastq.gz")

    script:
    """
    #!/bin/bash -ue

    #Variable Declaration
    INPUT_READS_1="${reads1}"
    INPUT_READS_2="${reads2}"
    echo "\$INPUT_READS_1"
    echo "\$INPUT_READS_2"
    INPUT_QC_1="${qc_file1}"
    INPUT_QC_2="${qc_file2}"
    echo "\$INPUT_QC_1"
    echo "\$INPUT_QC_2"

    #Functions Declaration

    basic_stats() {
    local TOTAL_SEQUENCES=\$(awk '/Total Sequences/ {print \$3}' \$1)
    local TOTAL_BASES=\$(awk '/Total Bases/ {print \$3}' \$1)
    local SEQUENCE_LENGTH=\$(awk '/Sequence length/ {print \$3}' \$1)
    local GC_PERCENT=\$(awk '/%GC/ {print \$2}' \$1)

    echo "TOTAL_SEQUENCES=\$TOTAL_SEQUENCES"
    echo "TOTAL_BASES=\$TOTAL_BASES"
    echo "SEQUENCE_LENGTH=\$SEQUENCE_LENGTH"
    echo "GC_PERCENT=\$GC_PERCENT"
    }    

    per_base_sequence_quality() {
    awk '/>>Per base sequence quality/,/>>END_MODULE/' "\$1" | \\
    tail -n +3 | \\
    head -n -1 | \\
    awk '
    # This block runs for every line in the table
    {
        sum_mean += \$2
        sum_median += \$3
        sum_q1 += \$4
        sum_q3 += \$5
        sum_10th += \$6
        sum_90th += \$7
    }

    END {
        if (NR > 0) {
            avg_mean = sum_mean / NR
            avg_median = sum_median / NR
            avg_q1 = sum_q1 / NR
            avg_q3 = sum_q3 / NR
            avg_10th = sum_10th / NR
            avg_90th = sum_90th / NR
            floor_avg_q1 = int(avg_q1)
            
            print avg_mean, avg_median, avg_q1, floor_avg_q1, avg_q3, avg_10th, avg_90th
            }
        }'
    }

    per_sequence_quality_scores() {
    awk '/>>Per sequence quality scores/,/>>END_MODULE/' "\$1" | \\
    tail -n +3 | \\
    head -n -1 | \\
    awk '
    {
        sum_count += \$2
        sum_wgt_qual += \$1 * \$2
    }

    END {
        if (NR > 0) {
            avg_count = sum_count / NR
            avg_wgt_qual = sum_wgt_qual / sum_count
            print avg_count, avg_wgt_qual
            }
        }'
    }


    per_base_sequence_content() {
    awk '/>>Per base sequence content/,/>>END_MODULE/' "\$1" | \\
    tail -n +3 | \\
    head -n -1 | \\
    awk '
    {
        deviation = sqrt((\$2 - 25) * (\$2 - 25) + (\$3 - 25) * (\$3 - 25) + (\$4 - 25) * (\$4 - 25) + (\$5 - 25) * (\$5 - 25))
        print \$1"\\t"deviation"\\n"
    }
    ' 
    }

    per_base_n_content() {
    awk '/>>Per base N content/,/>>END_MODULE/' "\$1" | \\
    tail -n +3 | \\
    head -n -1 | \\
    awk '
    {
        n = split(\$1, a, "-")
        start = a[1]
        end = a[n]
        for (i = start; i <= end; i++) {
        print i"\\t"\$2
            }
    }
    ' | \
    sort -k 2,2n -k 1,1n | \
    awk '
    {
        n_counts[NR] = \$2
    }
    END {
    idx = int(NR * 0.95)
    if (idx == 0) {
            idx = 1
        }
    print n_counts[idx]
    }
    '
    }

    get_duplication_flag() {
    local DUP_STATUS=\$( \
        awk '/^>>Sequence Duplication Levels/' "\$1" | \
        awk '{print \$NF}' \
    )
    if [[ "${ampliconFlag}" == "true" ]]; then
        echo "" 
    elif [[ "\${DUP_STATUS}" == "fail" ]]; then
        echo "--dedup"
    else
        echo ""
    fi
    }

    get_adapter_trim_flag() {

    local STATUS=\$( \
    awk '/^>>Adapter Content/' "\$1" | \
    awk '{print \$NF}' \
    )
    if [[ "\${STATUS}" == "pass" ]]; then
    echo "--disable_adapter_trimming"
    else
    echo ""
    fi
    }

    #Declaration of functions that determine parameters of fastp

    get_deviation_clip_length() {

        local DEV_TABLE="\$1"
        local THRESHOLD=10
        local WINDOW_SIZE=3
        local CONSECUTIVE_STABLE=3

        # T=10, w=3, m=3 windowed rule
        echo "\${DEV_TABLE}" | awk -v T="\$THRESHOLD" -v W="\$WINDOW_SIZE" -v M="\$CONSECUTIVE_STABLE" '
        {
            D[\$1] = \$2
            if (\$1 > max_pos) max_pos = \$1
        }
        END {
            N = max_pos
            
            for (r = 1; r <= N - W - M + 2; r++) {
                
                all_windows_good = 1

                for (m_idx = 0; m_idx < M; m_idx++) {                   
                    i = r + m_idx
                    
                    window_sum = 0
                    for (w_idx = 0; w_idx < W; w_idx++) {
                        window_sum += D[i + w_idx]
                    }
                    window_mean = window_sum / W
                    
                    if (window_mean > T) {
                        all_windows_good = 0
                        break
                    }
                }
                
                if (all_windows_good == 1) {
                    print r - 1
                    exit
                }
            }
            

            last_bad_pos = 0
            for (i = 1; i <= N; i++) {
                if (D[i] > T) {
                    last_bad_pos = i
                }
            }
            print last_bad_pos
        }'
    }

    get_avg_qual_flag() {
        local AVG_QUAL=\$1
        local THRESHOLD=27
        local FILTER_VALUE=20

        local IS_HIGH_QUAL=\$(echo "\${AVG_QUAL} \${THRESHOLD}" | awk '\$1 > \$2 {print "true"}')

        if [[ "\$IS_HIGH_QUAL" == "true" ]]; then
            echo "--average_qual \${FILTER_VALUE}"
        else
            echo ""
        fi
    }

    get_n_clip_length() {
        local INPUT_FILE="\$1"
        local N_THRESHOLD="\$2"
        local CONSECUTIVE_STABLE=3

        local N_COUNT_TABLE=\$( \\
        awk '/>>Per base N content/,/>>END_MODULE/' "\$INPUT_FILE" | \\
        tail -n +3 | \\
        head -n -1 | \\
        awk '{
            n = split(\$1, a, "-");
            start = a[1];
            end = a[n];
            for (i = start; i <= end; i++) {
                print i"\\t"\$2;
            }
        }' \\
    )

    echo "\${N_COUNT_TABLE}" | awk -v T="\$N_THRESHOLD" -v M="\$CONSECUTIVE_STABLE" '
    BEGIN {
        stable_count = 0
        L = 0
        done = 0
    }
    {
        if (\$2 > T) { 
            stable_count = 0
            L = \$1
        } else {
            stable_count++
        }
        
        if (stable_count >= M) {
            print L
            done = 1
            exit
        }
    }
    END {
        if (done == 0) {
            print L
        }
    }'
    }

    #Functions execution and metrics extraction

    basic_stats "\${INPUT_QC_1}"
    basic_stats "\${INPUT_QC_2}"

    read AVG_MEAN_1 AVG_MEDIAN_1 AVG_Q1_1 FLOOR_AVG_Q1_1 AVG_Q3_1 AVG_10P_1 AVG_90P_1 <<< \$(per_base_sequence_quality "\$INPUT_QC_1") 
    read AVG_MEAN_2 AVG_MEDIAN_2 AVG_Q1_2 FLOOR_AVG_Q1_2 AVG_Q3_2 AVG_10P_2 AVG_90P_2 <<< \$(per_base_sequence_quality "\$INPUT_QC_2") 
    echo "\$AVG_MEAN_1 \$AVG_MEDIAN_1 \$AVG_Q1_1 \$FLOOR_AVG_Q1_1 \$AVG_Q3_1 \$AVG_10P_1 \$AVG_90P_1"
    echo "\$AVG_MEAN_2 \$AVG_MEDIAN_2 \$AVG_Q1_2 \$FLOOR_AVG_Q1_2 \$AVG_Q3_2 \$AVG_10P_2 \$AVG_90P_2"

    read AVG_COUNT_1 AVG_WGT_QUAL_1 <<< \$(per_sequence_quality_scores "\$INPUT_QC_1")
    read AVG_COUNT_2 AVG_WGT_QUAL_2 <<< \$(per_sequence_quality_scores "\$INPUT_QC_2")
    echo "\$AVG_COUNT_1 \$AVG_WGT_QUAL_1"
    echo "\$AVG_COUNT_2 \$AVG_WGT_QUAL_2"

    deviation_table_1="\$(per_base_sequence_content "\$INPUT_QC_1")"
    DEV_TABLE_1="\$(echo "\${deviation_table_1}" | \\
    awk '
    {
        n = split(\$1, a, "-")
        upper_limit = a[n]
        print upper_limit"\\t"\$2
    }
    ')"

    deviation_table_2="\$(per_base_sequence_content "\$INPUT_QC_2")"
    DEV_TABLE_2="\$(echo "\${deviation_table_2}" | \\
    awk '
    {
        n = split(\$1, a, "-")
        upper_limit = a[n]
        print upper_limit"\\t"\$2
    }
    ')"

    N_THRESHOLD_1="\$(per_base_n_content "\$INPUT_QC_1")"
    N_THRESHOLD_2="\$(per_base_n_content "\$INPUT_QC_2")"
    echo "\${N_THRESHOLD_1}"
    echo "\${N_THRESHOLD_2}"

    DEDUP_FLAG_1="\$(get_duplication_flag "\$INPUT_QC_1")"
    DEDUP_FLAG_2="\$(get_duplication_flag "\$INPUT_QC_2")"
    echo "\${DEDUP_FLAG_1}"
    echo "\${DEDUP_FLAG_2}"

    ADAPTER_FLAG_1="\$(get_adapter_trim_flag "\$INPUT_QC_1")"
    ADAPTER_FLAG_2="\$(get_adapter_trim_flag "\$INPUT_QC_2")"
    echo "\${ADAPTER_FLAG_1}"
    echo "\${ADAPTER_FLAG_2}"

    #Declaration of fastp parameters

    #Finding minimum of FLOOR_AVG_Q1
    if [ "\${FLOOR_AVG_Q1_1}" -lt "\${FLOOR_AVG_Q1_2}" ]; then
        FLOOR_AVG_Q1="\${FLOOR_AVG_Q1_1}"
    else
        FLOOR_AVG_Q1="\${FLOOR_AVG_Q1_2}"
    fi

    #Capping FLOOR_AVG_Q1 to 30
    if [ "\${FLOOR_AVG_Q1}" -gt 30 ]; then
        echo "Q1 Floor (\${FLOOR_AVG_Q1}) exceeds fastp limit. Capping at 30."
        FLOOR_AVG_Q1=30
    fi
    QUAL_AND_MEAN="--cut_right -M \${FLOOR_AVG_Q1} -q \${FLOOR_AVG_Q1}"

    AVG_WGT_QUAL=\$(echo "\${AVG_WGT_QUAL_1} \${AVG_WGT_QUAL_2}" | awk '\$1 < \$2 {print \$1} \$2 <= \$1 {print \$2}')
    AVG_QUAL_FLAG=\$(get_avg_qual_flag "\${AVG_WGT_QUAL}")
    echo "\${AVG_QUAL_FLAG}"


    CLIP_LENGTH_DEV_1=\$(get_deviation_clip_length "\${DEV_TABLE_1}")
    
    echo "Data-driven 5' (Deviation) clip length: \${CLIP_LENGTH_DEV_1}"

    CLIP_LENGTH_N_1=\$(get_n_clip_length "\$INPUT_QC_1" "\${N_THRESHOLD_1}")
    echo "Data-driven 5' (N Content) clip length: \${CLIP_LENGTH_N_1}"
    
    
    L_clip_1="--trim_front1 \$(echo "\${CLIP_LENGTH_DEV_1} \${CLIP_LENGTH_N_1}" | awk '\$1 > \$2 {print \$1} \$2 >= \$1 {print \$2}')"
    echo "\${L_clip_1}"

    CLIP_LENGTH_DEV_2=\$(get_deviation_clip_length "\${DEV_TABLE_2}")
    
    echo "Data-driven 5' (Deviation) clip length: \${CLIP_LENGTH_DEV_2}"

    CLIP_LENGTH_N_2=\$(get_n_clip_length "\$INPUT_QC_2" "\${N_THRESHOLD_2}")
    echo "Data-driven 5' (N Content) clip length: \${CLIP_LENGTH_N_2}"
    
    
    L_clip_2="--trim_front2 \$(echo "\${CLIP_LENGTH_DEV_2} \${CLIP_LENGTH_N_2}" | awk '\$1 > \$2 {print \$1} \$2 >= \$1 {print \$2}')"
    echo "\${L_clip_2}"

    if [[ "\${DEDUP_FLAG_1}" == "--dedup" || "\${DEDUP_FLAG_2}" == "--dedup" ]]; then
        DEDUP_FLAG="--dedup"
    else
        DEDUP_FLAG=""
    fi
    echo "\${DEDUP_FLAG}"

    if [[ "\${ADAPTER_FLAG_1}" == "--disable_adapter_trimming" && "\${ADAPTER_FLAG_2}" == "--disable_adapter_trimming" ]]; then
        ADAPTER_FLAG="--disable_adapter_trimming"
    else
        ADAPTER_FLAG=""
    fi
    echo "\${ADAPTER_FLAG}"

    # 5. FINAL EXECUTION

    CMD="fastp --in1 \${INPUT_READS_1} --in2 \${INPUT_READS_2} \
          --out1 ${id}_trimmed_1.fastq.gz --out2 ${id}_trimmed_2.fastq.gz \
          -h ${id}.fastp_report.html -j ${id}.fastp_report.json \
          \${DEDUP_FLAG} \
          \${ADAPTER_FLAG} \
          \${QUAL_AND_MEAN} \
          \${AVG_QUAL_FLAG} \
          \${L_clip_1} \${L_clip_2} -w ${params.threads}"

    echo "Running fastp command:"
    echo "\${CMD}"
    
    # Run it
    \${CMD}

    echo "Command complete"

    """
}

workflow trimming {
    take:
    ch_for_trim_se
    ch_for_trim_pe
    main:
    seTrimming(ch_for_trim_se, params.amplicon)
    peTrimming(ch_for_trim_pe, params.amplicon)

    ch_se_trimmed_for_qc = seTrimming.out.map { id, file -> [ "${id}_trimmed", [file] ]}

    ch_pe_trimmed_for_qc = peTrimming.out.map { id, r1, r2 -> [ "${id}_trimmed", [r1, r2] ] }

    ch_aligned_se = seTrimming.out.map { id, file -> [ id, [file] ] }

    ch_aligned_pe = peTrimming.out.map { id, f1, f2 -> [ id, [f1, f2] ] }

    ch_for_alignment = ch_aligned_se.mix(ch_aligned_pe)
    emit:
    ch_for_alignment
    ch_se_trimmed_for_qc
    ch_pe_trimmed_for_qc
    ch_pe_ids = peTrimming.out.map { id, r1, r2 -> [id] }

}