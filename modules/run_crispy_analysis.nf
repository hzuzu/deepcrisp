#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
 * RUN_CRISPY_ANALYSIS
 * -------------------
 * Runs the CRISpy indel-detection analysis using the per-sample FASTQ files
 * produced by EXTRACT_MAPPED_READS.
 *
 * The `when:` guard ensures this process is silently skipped whenever
 * GENERATE_CRISPY_SAMPLESHEET produced an empty file (i.e. when the crispy
 * reference sheet is absent or no samples matched).
 */
process RUN_CRISPY_ANALYSIS {
    label 'medium_cpu'

    publishDir "${params.output_dir}/crispy_results", mode: 'copy'

    input:
    path crispy_sheet
    path fastq_files   // collected list from EXTRACT_MAPPED_READS — implicit dependency

    output:
    path "*/*", emit: results, optional: true

    // Skip silently when the samplesheet is empty (reference sheet was absent)
    when:
    crispy_sheet.size() > 0

    script:
    """
    # Stage FASTQs in a hidden directory so the */* output glob
    # does not accidentally publish them to crispy_results/fastq/
    mkdir -p .fastq_input
    cp ${fastq_files} .fastq_input/
    CRISpy.modified_parallel_HH.py \\
        -s ${crispy_sheet} \\
        -f .fastq_input \\
        -o .
    """
}
