#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process PARSE_SUBMISSION_SHEET {
    label 'low_cpu'

    input:
    path submission_sheet

    output:
    path "amplicons.csv"

    script:
    """
    parse_submission_sheet.py ${submission_sheet} amplicons.csv
    """
}
