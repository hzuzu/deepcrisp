#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process CUTADAPT_TRIM {
    tag "${well}"
    label 'medium_cpu'
    conda null

    publishDir "${params.output_dir}/working_temp/cutadapt", mode: 'copy', pattern: "*.log"

    input:
    tuple val(well), path(r1), path(r2)

    output:
    tuple val(well), path("${well}_R1.trimmed.fastq"), path("${well}_R2.trimmed.fastq"), emit: trimmed, optional: true
    path "*.log", emit: logs

    script:
    """
    ml cutadapt/5.2
    # Function to count lines (handles both gzipped and regular files)
    count_lines() {
        if [[ \$1 == *.gz ]]; then
            zcat "\$1" | wc -l
        else
            cat "\$1" | wc -l
        fi
    }

    # Check if files have actual reads (FASTQ has 4 lines per read)
    R1_LINES=\$(count_lines ${r1})
    R2_LINES=\$(count_lines ${r2})

    echo "[CUTADAPT] ${well}: R1 has \$R1_LINES lines, R2 has \$R2_LINES lines"

    if [ "\$R1_LINES" -lt 4 ] || [ "\$R2_LINES" -lt 4 ]; then
        echo "[CUTADAPT] WARNING: Input files for ${well} have no reads (R1: \$R1_LINES lines, R2: \$R2_LINES lines)" | tee ${well}_R1.trimmed.log
        echo "[CUTADAPT] WARNING: Skipping empty input" | tee -a ${well}_R1.trimmed.log
        touch ${well}_R1.trimmed.fastq
        touch ${well}_R2.trimmed.fastq
        touch ${well}_R2.trimmed.log
        exit 0
    fi

    echo "[CUTADAPT] Processing ${well}..."
    cutadapt -l 20 -j ${task.cpus} ${r1} > ${well}_R1.trimmed.fastq 2> ${well}_R1.trimmed.log
    cutadapt -l 20 -j ${task.cpus} ${r2} > ${well}_R2.trimmed.fastq 2> ${well}_R2.trimmed.log
    echo "[CUTADAPT] Completed ${well}"
    """
}
