#!/usr/bin/env python3
"""
lims_resolver.py
----------------
Resolves DeepCrisp pipeline parameters from the LIMS REST API given a
Order ID.  Any parameter already provided on the command line is used
as-is and the corresponding LIMS query is skipped.

Outputs a JSON file consumed by the Nextflow LIMS_RESOLVE process.

Usage
-----
lims_resolver.py --order_id ORDER-1234 --output resolved_params.json

Optional overrides (skip the matching LIMS query):
  --flowcell          Flowcell ID
  --machine           Machine type (NextSeq_2000 | AVITI | MiSeq)
  --fastq_dir         Path to FASTQ directory
  --submission_sheet  Path to submission sheet CSV

author : hhassan
date   : 2024
"""

import argparse
import glob
import json
import os
import sys

# lims_.py lives next to this script in bin/ (reads LIMS_URL / LIMS_API_TOKEN)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lims_

# ------------------------------------------------------------------
# LIMS label  →  Nextflow / pipeline machine string
# ------------------------------------------------------------------
MACHINE_MAP = {
    'NextSeq 2000': 'NextSeq_2000',
    'NextSeq2000':  'NextSeq_2000',
    'AVITI':        'AVITI',
    'MiSeq i100':   'NextSeq_2000',   # MiSeq uses same _R1_001.fastq naming as NextSeq
    'MiSeq':        'NextSeq_2000',   # MiSeq uses same _R1_001.fastq naming as NextSeq
}

DEFAULT_SUBMISSION_SHEET_DIR = os.environ.get("DEEPCRISP_SUBMISSION_DIR")


# ------------------------------------------------------------------
def parse_args():
    parser = argparse.ArgumentParser(
        description='Resolve DeepCrisp pipeline parameters via the LIMS REST API',
        formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument('--order_id',  required=True,
                        help='Order ID (e.g. ORDER-1234)')
    parser.add_argument('--output',    required=True,
                        help='Output JSON file path')
    parser.add_argument('--flowcell',  default=None,
                        help='Override: skip LIMS query and use this flowcell ID')
    parser.add_argument('--machine',   default=None,
                        help='Override: skip LIMS query and use this machine type '
                             '(NextSeq_2000 | AVITI | MiSeq)')
    parser.add_argument('--fastq_dir', default=None,
                        help='Override: skip LIMS query and use this FASTQ directory')
    parser.add_argument('--submission_sheet', default=None,
                        help='Override: skip filesystem search and use this submission sheet')
    parser.add_argument('--submission_sheet_dir',
                        default=DEFAULT_SUBMISSION_SHEET_DIR,
                        help='Directory to search for submission sheets '
                             '(default: $DEEPCRISP_SUBMISSION_DIR)')
    parser.add_argument('--run_copy', action='store_true', default=False,
                        help='FASTQs will be copied into fastq_dir — skip existence check')
    return parser.parse_args()


# ------------------------------------------------------------------
def main():
    args = parse_args()
    resolved = {}

    print("=" * 60, flush=True)
    print(f"[LIMS] lims_resolver.py starting for {args.order_id}", flush=True)
    print("=" * 60, flush=True)

    # ----------------------------------------------------------
    # 1. Flowcell ID
    # ----------------------------------------------------------
    if args.flowcell:
        flowcell_id = args.flowcell
        print(f"[LIMS] Flowcell ID (provided): {flowcell_id}", flush=True)
    else:
        print(f"[LIMS] Querying LIMS: flowcell ID for {args.order_id} ...", flush=True)
        try:
            flowcell_id = lims_.flowcell_name(args.order_id)
            if not flowcell_id:
                raise ValueError("LIMS returned an empty flowcell ID")
            print(f"[LIMS] Flowcell ID resolved: {flowcell_id}", flush=True)
        except Exception as exc:
            print(f"[LIMS] ERROR: Could not resolve flowcell ID — {exc}", flush=True)
            sys.exit(1)

    resolved['flowcell'] = flowcell_id

    # ----------------------------------------------------------
    # 2. Machine type
    # ----------------------------------------------------------
    if args.machine:
        machine = args.machine
        print(f"[LIMS] Machine type (provided): {machine}", flush=True)
    else:
        print(f"[LIMS] Querying LIMS: machine type for flowcell {flowcell_id} ...", flush=True)
        try:
            machine_label = lims_.machine_type(flowcell_id)
            machine = MACHINE_MAP.get(machine_label)
            if machine is None:
                print(f"[LIMS] WARNING: Unknown machine label '{machine_label}'. "
                      f"Defaulting to NextSeq_2000", flush=True)
                machine = 'NextSeq_2000'
            else:
                print(f"[LIMS] Machine type resolved: '{machine_label}' → '{machine}'",
                      flush=True)
        except Exception as exc:
            print(f"[LIMS] WARNING: Could not resolve machine type — {exc}. "
                  f"Defaulting to NextSeq_2000.", flush=True)
            machine = 'NextSeq_2000'

    resolved['machine'] = machine

    # ----------------------------------------------------------
    # 3. FASTQ directory
    # ----------------------------------------------------------
    if args.fastq_dir:
        fastq_dir = args.fastq_dir
        print(f"[LIMS] FASTQ directory (provided): {fastq_dir}", flush=True)
    else:
        print(f"[LIMS] Querying LIMS: FASTQ path for flowcell {flowcell_id} ...", flush=True)
        try:
            fastq_dir = lims_.get_fastqPath(flowcell_id)
            if not fastq_dir:
                raise ValueError("LIMS returned an empty FASTQ path")
            print(f"[LIMS] FASTQ directory resolved: {fastq_dir}", flush=True)
        except Exception as exc:
            print(f"[LIMS] ERROR: Could not resolve FASTQ directory — {exc}", flush=True)
            sys.exit(1)

    if args.run_copy:
        # fastq_dir is the copy destination — it doesn't exist yet, COPY_FASTQS will create it
        print(f"[LIMS] FASTQ directory is copy destination (--run_copy) — skipping existence check",
              flush=True)
    elif not os.path.isdir(fastq_dir):
        print(f"[LIMS] ERROR: FASTQ directory does not exist or is not a directory: "
              f"{fastq_dir}", flush=True)
        sys.exit(1)

    resolved['fastq_dir'] = fastq_dir

    # ----------------------------------------------------------
    # 4. Submission sheet
    # ----------------------------------------------------------
    if args.submission_sheet:
        submission_sheet = args.submission_sheet
        print(f"[LIMS] Submission sheet (provided): {submission_sheet}", flush=True)
    else:
        if not args.submission_sheet_dir:
            print("[LIMS] ERROR: no submission sheet given and no search directory set. "
                  "Pass --submission_sheet or --submission_sheet_search_dir.", flush=True)
            sys.exit(1)
        print(f"[LIMS] Auto-discovering submission sheet for {args.order_id} ...", flush=True)
        pattern = os.path.join(
            args.submission_sheet_dir,
            f"DeepSeqSubmission_*{args.order_id}*.csv"
        )
        print(f"[LIMS] Search pattern: {pattern}", flush=True)
        matches = glob.glob(pattern)
        print(f"[LIMS] Matches found: {matches}", flush=True)

        if len(matches) == 0:
            print(f"[LIMS] ERROR: No submission sheet found for {args.order_id} "
                  f"in {args.submission_sheet_dir}", flush=True)
            print(f"[LIMS] Tip: supply --submission_sheet explicitly.", flush=True)
            sys.exit(1)

        if len(matches) > 1:
            print(f"[LIMS] ERROR: Multiple submission sheets found — cannot auto-select:",
                  flush=True)
            for m in matches:
                print(f"[LIMS]   {m}", flush=True)
            print(f"[LIMS] Tip: supply --submission_sheet explicitly.", flush=True)
            sys.exit(1)

        submission_sheet = matches[0]

        if not os.path.exists(submission_sheet):
            print(f"[LIMS] ERROR: Submission sheet does not exist: {submission_sheet}",
                  flush=True)
            sys.exit(1)

        if os.path.getsize(submission_sheet) == 0:
            print(f"[LIMS] ERROR: Submission sheet is empty: {submission_sheet}", flush=True)
            sys.exit(1)

        print(f"[LIMS] Submission sheet resolved: {submission_sheet}", flush=True)

    resolved['submission_sheet'] = submission_sheet

    # ----------------------------------------------------------
    # Write JSON output
    # ----------------------------------------------------------
    with open(args.output, 'w') as fh:
        json.dump(resolved, fh, indent=2)

    print("", flush=True)
    print(f"[LIMS] Resolved parameters written to: {args.output}", flush=True)
    print(f"[LIMS]   flowcell         : {resolved['flowcell']}", flush=True)
    print(f"[LIMS]   machine          : {resolved['machine']}", flush=True)
    print(f"[LIMS]   fastq_dir        : {resolved['fastq_dir']}", flush=True)
    print(f"[LIMS]   submission_sheet : {resolved['submission_sheet']}", flush=True)
    print("=" * 60, flush=True)
    print("[LIMS] COMPLETED SUCCESSFULLY", flush=True)
    print("=" * 60, flush=True)


if __name__ == '__main__':
    main()
