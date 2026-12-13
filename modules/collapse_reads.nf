#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process COLLAPSE_READS {
    tag "${sample_name}"
    label 'low_cpu'
    conda null

    publishDir "${params.output_dir}/working_temp/fasta_collapsed", mode: 'copy'

    input:
    tuple val(well), val(sample_name), path(fastq)

    output:
    tuple val(well), val(sample_name), path("${sample_name}.collapsed.fasta_temp"), emit: collapsed, optional: true
    path "${sample_name}.fastx_collapser.log",                                       emit: log

    when:
    fastq.size() > 0

    script:
    """
    ml fastx-toolkit/0.0.14
    fastx_collapser -i ${fastq} > ${sample_name}.all_collapsed.fasta 2> ${sample_name}.fastx_collapser.log
    head -20 ${sample_name}.all_collapsed.fasta > ${sample_name}.collapsed.fasta_temp
    """
}
