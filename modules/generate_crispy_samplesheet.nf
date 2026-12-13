#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
 * GENERATE_CRISPY_SAMPLESHEET
 * ----------------------------
 * Merges the run's submission sheet with the CRISpy reference sheet
 * (params.crispy_reference_sheet)
 * to produce a CRISpy-compatible sample sheet.
 *
 * If the reference sheet is not set or does not exist, the script
 * exits cleanly (exit 0) and writes an empty CSV.  The downstream
 * RUN_CRISPY_ANALYSIS process will then be skipped automatically via its
 * `when:` guard (crispy_sheet.size() > 0).
 *
 * The module to load is driven by params.module_name so it is not hardcoded.
 */
process GENERATE_CRISPY_SAMPLESHEET {
    label 'low_cpu'

    publishDir "${params.output_dir}", mode: 'copy'

    input:
    path submission_sheet
    val  flowcell

    output:
    path "crispy_samplesheet_${flowcell}.csv", emit: crispy_sheet

    script:
    def ref_arg = params.crispy_reference_sheet ? "-r '${params.crispy_reference_sheet}'" : ''
    """
    crispy_sheet.py \\
        -s ${submission_sheet} \\
        ${ref_arg} \\
        -f ${flowcell} \\
        -o crispy_samplesheet_${flowcell}.csv
    """
}
