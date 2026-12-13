#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process COMBINE_WITH_REFERENCE {
    tag "${sample_name}"
    label 'low_cpu'

    publishDir "${params.output_dir}/top_10_fasta", mode: 'copy'

    input:
    tuple val(well), val(sample_name), path(collapsed), path(ref_fasta)

    output:
    tuple val(well), val(sample_name), path("${sample_name}.fasta"), emit: combined, optional: true

    when:
    collapsed.size() > 0 && ref_fasta.size() > 0

    script:
    """
    cat ${ref_fasta} ${collapsed} > ${sample_name}.fasta
    """
}
