#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
 * GENERATE_REPORT
 * ---------------
 * Produces a single self-contained HTML summary report for the run.
 *
 * Depends on:
 *   merged_summary — Merged_summary.csv from GENERATE_SUMMARY
 *   combined_log   — combined log from COLLECT_LOGS (ordering dep: ensures
 *                    flash/cutadapt/bowtie/clustalo/mview are all done)
 *   crispy_signal  — 'done' when RUN_CRISPY_ANALYSIS finished, 'skipped'
 *                    when --run_crispy false (ordering dep only)
 *
 * The Python script also scans params.output_dir for visualisation HTML
 * files and CRISpy result subdirectories, so the report includes live links
 * to everything published by the pipeline.
 *
 * Output:
 *   {flowcell}_deep_crisp_report.html  — published to output_dir
 */

process GENERATE_REPORT {

    label 'low_cpu'

    publishDir "${params.output_dir}", mode: 'copy'

    input:
    path merged_summary
    path combined_log       // ordering dependency — not used directly in script
    val  flowcell
    val  machine
    val  crispy_signal      // ordering dependency — 'done' or 'skipped'

    output:
    path "${flowcell}_deep_crisp_report.html", emit: report

    script:
    """
    python3 '${projectDir}/bin/generate_report.py' \\
        --output_dir     '${params.output_dir}' \\
        --flowcell       '${flowcell}' \\
        --order_id       '${params.order_id}' \\
        --merged_summary '${merged_summary}' \\
        --machine        '${machine}' \\
        --run_by         '${workflow.userName}' \\
        --out            '${flowcell}_deep_crisp_report.html' \\
        --link_prefix    '${params.report_link_prefix ?: ''}'
    """
}
