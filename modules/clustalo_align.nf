#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process CLUSTALO_ALIGN {
    tag "${sample_name}"
    label 'medium_cpu'
    conda null

    publishDir "${params.output_dir}/working_temp/clustal_align", mode: 'copy'

    input:
    tuple val(well), val(sample_name), path(fasta)

    output:
    tuple val(well), val(sample_name), path("${sample_name}.aligned.fasta"), emit: aligned, optional: true
    path "${sample_name}.clustalo.log", emit: log

    when:
    fasta.size() > 0

    script:
    """
    ml clustal-omega/1.2.4
    clustalo -i ${fasta} -o ${sample_name}.aligned.fasta \\
        --force --outfmt=fa --dealign \\
        2> ${sample_name}.clustalo.log
    """
}
