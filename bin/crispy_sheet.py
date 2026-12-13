#!/usr/bin/env python3

"""
crispy_sheet.py
---------------
Generate a CRISpy-compatible sample sheet by merging the run's DeepCrisp
submission sheet with a CRISpy reference sheet (guide / amplicon definitions).

If the crispy_reference_sheet.csv is absent (e.g. the run has no CRISpy
samples) the script writes an EMPTY CSV and exits cleanly (exit 0).
The downstream Nextflow process (RUN_CRISPY_ANALYSIS) uses a `when:` guard
on file size, so it will be silently skipped for empty sheets.

author : hhassan
date   : 2023-07-14 (v2.0)
"""

import argparse
import logging
import os
import sys

import pandas as pd


DEFAULT_REFERENCE_SHEET = os.environ.get("DEEPCRISP_CRISPY_REFERENCE")


def parse_args():
    parser = argparse.ArgumentParser(
        description='Generate a CRISpy sample sheet from a DeepCrisp submission sheet',
        usage='%(prog)s -f <flowcell_id> -s <submission_sheet.csv> -o <output.csv>',
        epilog=(
            'Example:\n'
            '  %(prog)s -f SC2177408 -s submission.csv -r crispy_reference_sheet.csv '
            '-o crispy_samplesheet_SC2177408.csv'
        ),
        formatter_class=argparse.RawTextHelpFormatter
    )

    required = parser.add_argument_group('Required arguments')
    required.add_argument('-o', '--output_file',      metavar='OUTPUT_FILE',
                          required=True, help='Output file path (CSV)')
    required.add_argument('-s', '--submission_sheet', metavar='SUBMISSION_SHEET',
                          required=True, help='Path to DeepCrisp submission sheet (CSV)')

    # Re-order so required prints before optional
    req_group = parser._action_groups.pop()
    parser._action_groups.insert(1, req_group)

    parser.add_argument('-r', '--reference_sheet', metavar='REFERENCE_CSV',
                        default=DEFAULT_REFERENCE_SHEET,
                        help='CRISpy reference sheet (default: $DEEPCRISP_CRISPY_REFERENCE). '
                             'If missing, an empty samplesheet is written and CRISpy is skipped.')
    parser.add_argument('-f', '--flowcell', metavar='FLOWCELL_ID',
                        help='LIMS flowcell ID (used only for naming, optional)')

    for grp in parser._action_groups:
        if grp.title.lower() in ('options', 'optional arguments'):
            grp.title = 'Optional arguments'

    return parser.parse_args()


def write_empty(output_file, reason):
    """Write a zero-row CSV and exit cleanly so Nextflow skips CRISpy."""
    print(f"[CRISPY_SHEET] {reason}", flush=True)
    print(f"[CRISPY_SHEET] Writing empty samplesheet to {output_file} — "
          f"RUN_CRISPY_ANALYSIS will be skipped.", flush=True)
    # Write a completely empty file (0 bytes) so the Nextflow `when:` guard
    # (crispy_sheet.size() > 0) evaluates to False.
    open(output_file, 'w').close()
    sys.exit(0)


def main():
    args = parse_args()

    # ── Submission sheet ──────────────────────────────────────────────────────
    if not os.path.exists(args.submission_sheet):
        logging.error(f"Submission sheet not found: {args.submission_sheet}")
        sys.exit(1)

    submission_df = pd.read_csv(args.submission_sheet, dtype=str, header=0)

    required_columns = ['ID', 'ref_seq', 'Sample_Name']
    missing = [c for c in required_columns if c not in submission_df.columns]
    if missing:
        print(f"[CRISPY_SHEET] Column(s) missing from submission sheet: {missing}. "
              f"Please check the submission sheet format.", flush=True)
        sys.exit(1)

    print(f"[CRISPY_SHEET] Submission sheet loaded: {len(submission_df)} rows", flush=True)

    # ── Crispy reference sheet ────────────────────────────────────────────────
    if not args.reference_sheet or not os.path.exists(args.reference_sheet):
        write_empty(
            args.output_file,
            f"Crispy reference sheet not found ({args.reference_sheet or 'not set'}). "
            "Skipping CRISpy analysis."
        )

    try:
        master_df = pd.read_csv(args.reference_sheet, dtype=str, header=0)
    except Exception as exc:
        write_empty(
            args.output_file,
            f"Could not read crispy reference sheet: {exc}. Skipping CRISpy analysis."
        )

    print(f"[CRISPY_SHEET] Reference sheet loaded: {len(master_df)} rows", flush=True)

    # ── Inner join on ID + ref_seq ────────────────────────────────────────────
    crispy_df = master_df.merge(submission_df, on=['ID', 'ref_seq'], how='inner')

    if crispy_df.empty:
        write_empty(
            args.output_file,
            "No samples matched between submission sheet and crispy reference sheet "
            "(inner join on ID + ref_seq returned 0 rows). Skipping CRISpy analysis."
        )

    # ── Write output ──────────────────────────────────────────────────────────
    crispy_df.to_csv(args.output_file, index=False)
    print(f"[CRISPY_SHEET] CRISpy samplesheet saved to {args.output_file} "
          f"({len(crispy_df)} samples)", flush=True)


if __name__ == '__main__':
    main()
