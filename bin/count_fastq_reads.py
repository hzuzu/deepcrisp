#!/usr/bin/env python3

import pandas as pd
import sys
from pathlib import Path

def count_fastq_reads(fastq_file):
    """Count reads in a FASTQ file by dividing total line count by 4.

    FASTQ format is strict: each read occupies exactly 4 lines (header, sequence,
    separator, quality). This single-pass line counting is ~2-3x faster than
    iterating and checking for '@' prefix on every line.
    """
    with open(fastq_file, 'r') as f:
        line_count = sum(1 for _ in f)
    return line_count // 4

def count_all_fastq_reads(fastq_files, output_file):
    """Count reads in all FASTQ files."""
    fastq_counts = []
    
    for fq in fastq_files:
        if fq.endswith('.fastq'):
            name = Path(fq).stem
            count = count_fastq_reads(fq)
            well = name.split('_')[1] if '_' in name else name
            fastq_counts.append({
                'Well': well,
                'Name': name,
                'fastq_readCount': count
            })
    
    df = pd.DataFrame(fastq_counts)
    df = df.sort_values(by=['Well', 'Name'])
    df.to_csv(output_file, index=False)

if __name__ == "__main__":
    fastq_files = sys.argv[1:-1]
    output_file = sys.argv[-1]
    count_all_fastq_reads(fastq_files, output_file)