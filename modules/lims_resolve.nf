#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
 * LIMS_RESOLVE
 * ------------
 * Queries the LIMS REST API to resolve pipeline parameters from a order
 * order ID (flowcell ID, machine type, FASTQ directory path, and submission
 * sheet path).  Any parameter already provided by the user is passed through
 * unchanged; only missing values are looked up via LIMS.
 *
 * This process is always forced to run on the local executor so that it does
 * NOT consume a SLURM slot — LIMS queries are fast HTTP calls that complete
 * in seconds and do not need cluster resources.
 *
 * Input:
 *   order_id           - Order ID (e.g. ORDER-1234)
 *   flowcell_override  - pre-supplied flowcell ID, or empty string ''
 *   machine_override   - pre-supplied machine type, or empty string ''
 *   fastq_dir_override - pre-supplied FASTQ directory, or empty string ''
 *   ss_override        - pre-supplied submission sheet path, or empty string ''
 *
 * Output:
 *   resolved_params.json  - JSON file with keys: flowcell, machine,
 *                           fastq_dir, submission_sheet
 */

process LIMS_RESOLVE {

    // Always run locally — LIMS HTTP queries don't need a compute node
    executor 'local'
    label    'low_cpu'

    input:
    val order_id
    val flowcell_override
    val machine_override
    val fastq_dir_override
    val ss_override

    output:
    path "resolved_params.json", emit: json

    script:
    // Build optional override flags only when values are non-empty
    def fc_arg      = flowcell_override  ? "--flowcell '${flowcell_override}'"   : ''
    def mach_arg    = machine_override   ? "--machine '${machine_override}'"     : ''
    def fq_arg      = fastq_dir_override ? "--fastq_dir '${fastq_dir_override}'" : ''
    def ss_arg      = ss_override        ? "--submission_sheet '${ss_override}'" : ''
    // When run_copy=true, fastq_dir is the copy destination (doesn't exist yet)
    def copy_arg    = params.run_copy    ? "--run_copy"                           : ''
    def ssdir_arg   = params.submission_sheet_search_dir ? "--submission_sheet_dir '${params.submission_sheet_search_dir}'" : ''
    """
    lims_resolver.py \\
        --order_id             '${order_id}' \\
        --output               resolved_params.json \\
        ${ssdir_arg} \\
        ${fc_arg} \\
        ${mach_arg} \\
        ${fq_arg} \\
        ${ss_arg} \\
        ${copy_arg}
    """
}
