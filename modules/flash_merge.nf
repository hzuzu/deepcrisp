#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process FLASH_MERGE {
    tag "${well}"
    label 'high_cpu'
    conda null

    publishDir "${params.output_dir}/working_temp/flash", mode: 'copy', pattern: "*.log"
    publishDir "${params.output_dir}/working_temp/flash", mode: 'copy', pattern: "*.extendedFrags.fastq", optional: true

    input:
    tuple val(well), path(r1), path(r2)

    output:
    tuple val(well), path("${well}.extendedFrags.fastq"), emit: merged, optional: true
    path "${well}.flash.log", emit: log

    script:
    """
    ml flash/1.2.11
    flash -t ${task.cpus} -o ${well} -M 300 ${r1} ${r2} > ${well}.flash.log 2>&1
    """
}
