#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process MVIEW_VISUALIZATION {
    tag "${sample_name}"
    label 'low_cpu'
    conda null

    publishDir "${params.output_dir}/top_10_Visualization", mode: 'copy'

    input:
    tuple val(well), val(sample_name), path(aligned)
    path colorfile

    output:
    path "${sample_name}.html",      emit: html, optional: true
    path "${sample_name}.mview.log", emit: log

    when:
    aligned.size() > 0

    script:
    """
    ml ${params.module_name}
    mview -in fasta -html head -width 160 -coloring any \\
        -colorfile ${colorfile} \\
        -css on -colormap DeepCrisp -coloring any ${aligned} \\
        > ${sample_name}.html 2> ${sample_name}.mview.log
    """
}
