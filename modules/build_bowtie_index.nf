#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process BUILD_BOWTIE_INDEX {
    tag "${sample_name}"
    label 'low_cpu'
    conda null

    publishDir "${params.output_dir}/working_temp/bowtie2/index", mode: 'copy'

    input:
    tuple val(well), val(sample_name), val(ref_seq)

    output:
    tuple val(well), val(sample_name), path("${sample_name}.*.bt2"), emit: index
    tuple val(sample_name), path("${sample_name}.ref.fasta"), emit: ref_fasta

    script:
    """
    ml bowtie2/2.5.1
    echo ">${sample_name}" > ${sample_name}.ref.fasta
    echo "${ref_seq}" >> ${sample_name}.ref.fasta
    bowtie2-build -f ${sample_name}.ref.fasta -q ${sample_name}
    """
}
