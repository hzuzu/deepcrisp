#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process EXTRACT_MAPPED_READS {
    tag "${sample_name}"
    label 'low_cpu'
    conda null

    publishDir "${params.output_dir}/fastq",                      mode: 'copy', pattern: "*.fastq"
    publishDir "${params.output_dir}/working_temp/bowtie2/Align", mode: 'copy', pattern: "*.seqtk.log"

    input:
    tuple val(well), val(sample_name), path(merged_fastq), path(mapped_reads)

    output:
    tuple val(well), val(sample_name), path("${sample_name}.fastq"), emit: extracted, optional: true
    path "${sample_name}.seqtk.log",                                  emit: seqtk_log

    script:
    """
    ml seqtk/1.5
    if [ -s ${merged_fastq} ] && [ -s ${mapped_reads} ]; then
        seqtk subseq ${merged_fastq} ${mapped_reads} > ${sample_name}.fastq 2> ${sample_name}.seqtk.log
    else
        echo "Empty input files: skipping extraction" > ${sample_name}.seqtk.log
        touch ${sample_name}.fastq
    fi
    """
}
