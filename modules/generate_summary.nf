#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process GENERATE_SUMMARY {
    label 'low_cpu'

    publishDir "${params.output_dir}", mode: 'copy'

    input:
    path flash_logs
    path bowtie_logs
    path fastq_files
    val flowcell

    output:
    path "*.csv"

    script:
    // Quote each collected path individually so filenames with spaces are safe.
    // Nextflow stages files into the work dir, but basenames may still contain spaces.
    def flash_args   = (flash_logs   instanceof List ? flash_logs   : [flash_logs])  .collect { "\"$it\"" }.join(' ')
    def bowtie_args  = (bowtie_logs  instanceof List ? bowtie_logs  : [bowtie_logs]) .collect { "\"$it\"" }.join(' ')
    def fastq_args   = (fastq_files  instanceof List ? fastq_files  : [fastq_files]) .collect { "\"$it\"" }.join(' ')
    """
    merge_summaries.py \\
        --flash_logs ${flash_args} \\
        --bowtie_logs ${bowtie_args} \\
        --fastq_files ${fastq_args} \\
        --flowcell ${flowcell} \\
        --output_dir .
    """
}
