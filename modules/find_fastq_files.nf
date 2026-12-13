#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process FIND_FASTQ_FILES {
    label 'low_cpu'

    publishDir "${params.output_dir}/working_temp/find_fastq", mode: 'copy'

    input:
    val fastq_dir
    val machine

    output:
    path "fastq_pairs.csv"

    script:
    """
    find_fastq_files.py ${fastq_dir} ${machine} fastq_pairs.csv
    """
}
