#!/usr/bin/env python3

import os
import pandas as pd
import sys
from pathlib import Path

# Machine-specific FASTQ file naming patterns (consolidates duplicate logic)
MACHINE_CONFIG = {
    "NextSeq_2000": {
        "r1_suffix": "_R1_001.",
        "r2_suffix": "_R2_001.",
        "file_endings": ("_001.fastq", "_001.fastq.gz"),
        "r1_check": "_R1_001.",
    },
    "AVITI": {
        "r1_suffix": "_R1.",
        "r2_suffix": "_R2.",
        "file_endings": ("_R1.fastq", "_R1.fastq.gz"),
        "r1_check": "_R1.",
    },
    "MiSeq": {
        "r1_suffix": "_R1_001.",
        "r2_suffix": "_R2_001.",
        "file_endings": ("_001.fastq", "_001.fastq.gz"),
        "r1_check": "_R1_001.",
    },
}

def find_fastq_files(fastq_dir, machine, output_file):
    """
    Find FASTQ file pairs in the specified directory.
    
    Args:
        fastq_dir: Directory containing FASTQ files
        machine: Machine type (NextSeq_2000 or AVITI)
        output_file: Path to output CSV file
    """
    print(f"[FIND] Starting FASTQ file search", flush=True)
    print(f"[FIND] Directory: {fastq_dir}", flush=True)
    print(f"[FIND] Machine type: {machine}", flush=True)
    
    file_list = []
    file_count = 0
    dir_count = 0
    r1_found = 0
    pairs_found = 0
    
    print(f"[FIND] Walking directory tree...", flush=True)

    # Validate machine type before lookup to give a clear error instead of KeyError
    if machine not in MACHINE_CONFIG:
        valid = ', '.join(sorted(MACHINE_CONFIG.keys()))
        sys.stderr.write(
            f"[FIND] ERROR: Unknown machine type '{machine}'.\n"
            f"[FIND]   Supported types: {valid}\n"
        )
        sys.exit(1)

    # Get machine-specific config (consolidated from duplicate if/elif blocks)
    config = MACHINE_CONFIG[machine]

    for root, dirs, files in os.walk(fastq_dir):
        dir_count += 1
        if dir_count % 10 == 0:
            print(f"[FIND] Scanned {dir_count} directories, found {pairs_found} pairs so far...", flush=True)

        for file in files:
            file_count += 1

            # Single code path: machine differences are data (config), not code logic
            if file.endswith(config["file_endings"]) and config["r1_check"] in file:
                r1_found += 1
                sample_name = "-".join(file.split('-')[1:3])
                r1_path = os.path.join(root, file)
                r2_path = os.path.join(root, file.replace(config["r1_suffix"], config["r2_suffix"]))

                if os.path.exists(r2_path):
                    pairs_found += 1
                    file_list.append({
                        'Well': sample_name,
                        'R1': r1_path,
                        'R2': r2_path
                    })
                    print(f"[FIND] Found pair #{pairs_found}: {sample_name}", flush=True)
                else:
                    print(f"[FIND] WARNING: R1 found but R2 missing: {file}", flush=True)
    
    print(f"[FIND] Directory scan complete!", flush=True)
    print(f"[FIND] Statistics:", flush=True)
    print(f"[FIND]   - Total directories scanned: {dir_count}", flush=True)
    print(f"[FIND]   - Total files examined: {file_count}", flush=True)
    print(f"[FIND]   - R1 files found: {r1_found}", flush=True)
    print(f"[FIND]   - Complete pairs found: {pairs_found}", flush=True)
    
    if pairs_found == 0:
        print(f"[FIND] WARNING: No FASTQ pairs found!", flush=True)
        print(f"[FIND] Check that:", flush=True)
        print(f"[FIND]   1. Files exist in {fastq_dir}", flush=True)
        print(f"[FIND]   2. Machine type '{machine}' is correct", flush=True)
        print(f"[FIND]   3. File naming matches expected pattern", flush=True)
    
    print(f"[FIND] Creating DataFrame with {len(file_list)} pairs...", flush=True)
    df = pd.DataFrame(file_list)
    
    print(f"[FIND] Writing to {output_file}...", flush=True)
    df.to_csv(output_file, index=False)
    
    print(f"[FIND] SUCCESS! Output written to {output_file}", flush=True)
    print(f"[FIND] Total FASTQ pairs: {len(file_list)}", flush=True)

if __name__ == "__main__":
    print("=" * 60, flush=True)
    print("[FIND] find_fastq_files.py starting", flush=True)
    print("=" * 60, flush=True)
    
    if len(sys.argv) != 4:
        print("[FIND] ERROR: Wrong number of arguments!", flush=True)
        print(f"[FIND] Usage: {sys.argv[0]} <fastq_dir> <machine> <output_file>", flush=True)
        print(f"[FIND] Got {len(sys.argv)} arguments: {sys.argv}", flush=True)
        sys.exit(1)
    
    fastq_dir = sys.argv[1]
    machine = sys.argv[2]
    output_file = sys.argv[3]
    
    print(f"[FIND] Arguments:", flush=True)
    print(f"[FIND]   FASTQ directory: {fastq_dir}", flush=True)
    print(f"[FIND]   Machine type:    {machine}", flush=True)
    print(f"[FIND]   Output file:     {output_file}", flush=True)
    
    # Verify directory exists
    if not os.path.exists(fastq_dir):
        print(f"[FIND] ERROR: Directory does not exist: {fastq_dir}", flush=True)
        sys.exit(1)
    
    if not os.path.isdir(fastq_dir):
        print(f"[FIND] ERROR: Path is not a directory: {fastq_dir}", flush=True)
        sys.exit(1)
    
    print(f"[FIND] Directory exists and is accessible", flush=True)
    
    try:
        find_fastq_files(fastq_dir, machine, output_file)
        print("=" * 60, flush=True)
        print("[FIND] COMPLETED SUCCESSFULLY", flush=True)
        print("=" * 60, flush=True)
    except Exception as e:
        print("=" * 60, flush=True)
        print(f"[FIND] ERROR: {e}", flush=True)
        print("=" * 60, flush=True)
        import traceback
        traceback.print_exc()
        sys.exit(1)