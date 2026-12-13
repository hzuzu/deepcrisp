"""

script to  generate crispy samplesheet for samples just in deepcrisp sheet
author: hhassan
Date: 07/14/2023
Version: 2.0
"""

from collections import defaultdict
import logging
import os
import subprocess as sb
import sys
import pandas as pd
import subprocess as sb
import requests as re
import argparse
import lims_
import config as cfg
import re as regex

import argparse

def parse_args():
    """
    Parse command line arguments.

    Returns:
        argparse.Namespace: Parsed command line arguments.
    """
    parser = argparse.ArgumentParser(
        description='Generate a crispy samplesheet from a DeepCrisp submission sheet',
        usage='python %(prog)s -f <flowcell_id> -s <submission_sheet.csv> [-o <output_file.csv>]',
        epilog=(
            'Example usage:\n'
            '  python %(prog)s -f FC12345 -s submission.csv -o crispy_samplesheet_FC12345.csv'
        ),
        formatter_class=argparse.RawTextHelpFormatter
    )

    # Required arguments
    required = parser.add_argument_group('Required arguments')
    required.add_argument(
        '-o', '--output_file',
        metavar='OUTPUT_FILE',
        type=str,
        required=True,
        help='Output file name with path'
    )
    required.add_argument(
        '-s', '--submission_sheet',
        metavar='SUBMISSION_SHEET',
        type=str,
        required=True,
        help='Path to DeepCrisp submission sheet (CSV)'
    )

    # Re-insert required group so it prints before the optionals
    req_group = parser._action_groups.pop()
    parser._action_groups.insert(1, req_group)

    # Optional arguments (includes -h/--help)
    parser.add_argument(
        '-f', '--flowcell',
        metavar='FLOWCELL_ID',
        type=str,
        help='LIMS flow cell ID'
    )

    # Rename the default “options” section to “Optional arguments”
    for grp in parser._action_groups:
        if grp.title.lower() in ('options', 'optional arguments'):
            grp.title = 'Optional arguments'

    args = parser.parse_args()
    return parser, args 

if __name__ == "__main__":
    parser, args = parse_args()
    # Check if the submission sheet is provided
    if args.submission_sheet:
        submission_sheet = args.submission_sheet
    else:
        parser.print_usage()
        logging.error("Submission sheet not provided. Please provide a valid submission sheet path.")
        sys.exit(1)
    # Check if the output file is provided
    if args.output_file:
        output_file = args.output_file
    else:
        parser.print_usage()
        logging.error("Output file not provided. Please provide a valid output file path.")
        sys.exit(1)
    # Check if the flowcell ID is provided only used to write file name  
    if args.flowcell:
        flowcell_id = args.flowcell


    ## read crispy master sheet
    crispy_master_sheet_fh = cfg.CRISPY_REFERENCE
    if not os.path.exists(crispy_master_sheet_fh):
        print(f"Crispy master sheet file not found at {crispy_master_sheet_fh}")
        sys.exit(1)

    # Read the crispy master sheet
    try:
        crispy_master_sheet_df = pd.read_csv(crispy_master_sheet_fh, dtype=str, header=0)
    except Exception as e:
        print(f"Error reading crispy master sheet: {e}")
        sys.exit(1)

    # check if submission sheet exists
    submission_sheet_df = pd.read_csv(submission_sheet, dtype=str, header=0)


    # Check if the submission sheet has the required columns
    required_columns = ['ID', 'ref_seq', 'Sample_Name']
    for col in required_columns:
        if col in submission_sheet_df.columns:
            print(f"Column '{col}' found in submission sheet.")
        else:
            print(f"Column '{col}' not found in submission sheet. Please check the submission sheet format.")
            sys.exit(1)
    crispy_df = crispy_master_sheet_df.merge(
        submission_sheet_df,
        on=['ID', 'ref_seq'],
        how='inner'
    )

    crispy_df.to_csv(output_file, index=False)
    print(f"Crispy samplesheet saved to {output_file}")
