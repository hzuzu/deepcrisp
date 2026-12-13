#!/usr/bin/env python3

import pandas as pd
import sys
from pathlib import Path

def parse_submission_sheet(input_file, output_file):
    """
    Parse submission sheet and extract amplicon information.
    
    Args:
        input_file: Path to input CSV file
        output_file: Path to output CSV file
    """
    print(f"[PARSE] Starting to parse submission sheet: {input_file}", flush=True)
    
    print(f"[PARSE] Reading CSV file...", flush=True)
    sample_sheet_df = pd.read_csv(input_file, dtype=str)
    print(f"[PARSE] Successfully read {len(sample_sheet_df)} rows", flush=True)
    
    print(f"[PARSE] Processing rows...", flush=True)
    output_rows = []
    for index, row in sample_sheet_df.iterrows():
        if row['Well'] != "" and pd.notna(row['Well']):
            output_rows.append({
                'Well': row['Well'],
                'Sample_Name': str(row['Sample_Name']),
                'ref_seq': str(row['ref_seq']).upper()
            })
    
    print(f"[PARSE] Processed {len(output_rows)} valid samples", flush=True)
    
    print(f"[PARSE] Creating output DataFrame...", flush=True)
    output_df = pd.DataFrame(output_rows)
    
    print(f"[PARSE] Writing to {output_file}...", flush=True)
    output_df.to_csv(output_file, index=False)
    
    print(f"[PARSE] SUCCESS! Output written to {output_file}", flush=True)
    print(f"[PARSE] Total samples: {len(output_rows)}", flush=True)

if __name__ == "__main__":
    print("=" * 60, flush=True)
    print("[PARSE] parse_submission_sheet.py starting", flush=True)
    print("=" * 60, flush=True)
    
    if len(sys.argv) != 3:
        print("[PARSE] ERROR: Wrong number of arguments!", flush=True)
        print(f"[PARSE] Usage: {sys.argv[0]} <input_file> <output_file>", flush=True)
        sys.exit(1)
    
    input_file = sys.argv[1]
    output_file = sys.argv[2]
    
    print(f"[PARSE] Input file:  {input_file}", flush=True)
    print(f"[PARSE] Output file: {output_file}", flush=True)
    
    try:
        parse_submission_sheet(input_file, output_file)
        print("=" * 60, flush=True)
        print("[PARSE] COMPLETED SUCCESSFULLY", flush=True)
        print("=" * 60, flush=True)
    except Exception as e:
        print("=" * 60, flush=True)
        print(f"[PARSE] ERROR: {e}", flush=True)
        print("=" * 60, flush=True)
        import traceback
        traceback.print_exc()
        sys.exit(1)