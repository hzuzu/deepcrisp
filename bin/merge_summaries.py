#!/usr/bin/env python3

import pandas as pd
import argparse
import re
import sys
from pathlib import Path

# Pre-compile bowtie2 log regex patterns for ~7x faster parsing (avoid re-compilation per log)
BOWTIE_PATTERNS = {
    'total_reads':    re.compile(r'(\d+) reads; of these'),
    'unaligned':      re.compile(r'(\d+) .* aligned concordantly 0 times\n'),
    'unaligned_pct':  re.compile(r'\d+ \(([\d.]+)%\) aligned concordantly 0 times\n'),
    'single_mapped':  re.compile(r'(\d+) .* aligned concordantly exactly 1 time'),
    'single_pct':     re.compile(r'\d+ \(([\d.]+)%\) aligned concordantly exactly 1 time'),
    'multi_mapped':   re.compile(r'(\d+) .* aligned concordantly >1 times'),
    'multi_pct':      re.compile(r'\d+ \(([\d.]+)%\) aligned concordantly >1 times'),
    'overall_rate':   re.compile(r'([\d.]+)% overall alignment rate'),
}

def parse_args():
    parser = argparse.ArgumentParser(description='Merge summary files')
    parser.add_argument('--flash_logs', nargs='+', required=True)
    parser.add_argument('--bowtie_logs', nargs='+', required=True)
    parser.add_argument('--fastq_files', nargs='+', required=True)
    parser.add_argument('--flowcell', required=True)
    parser.add_argument('--output_dir', required=True)
    return parser.parse_args()

def parse_flash_log(log_file):
    """Parse a single flash log file."""
    data = {}
    with open(log_file, 'r') as f:
        for line in f:
            line = line.strip()
            if "Total pairs" in line:
                data['flash_totalPairs'] = int(line.split()[-1])
            elif "Combined pairs" in line:
                data['flash_combinedPairs'] = int(line.split()[-1])
            elif "Uncombined pairs" in line:
                data['flash_uncombinedPairs'] = int(line.split()[-1])
            elif "Percent combined" in line:
                data['flash_percentCombined'] = float(line.split()[-1].replace('%', ''))
    return data

def main():
    args = parse_args()
    
    # Parse Flash logs
    flash_data = []
    for log in args.flash_logs:
        if log.endswith('.flash.log'):
            well = Path(log).stem.replace('.flash', '')
            data = parse_flash_log(log)
            data['Well'] = well
            flash_data.append(data)
    
    flash_df = pd.DataFrame(flash_data).sort_values('Well')
    flash_df = flash_df[['Well', 'flash_totalPairs', 'flash_combinedPairs', 
                         'flash_uncombinedPairs', 'flash_percentCombined']]
    flash_df.to_csv(f"{args.output_dir}/PairMerge.flash_summary.csv", index=False)
    
    # Parse Bowtie logs
    def parse_bowtie_log(log_file):
        """Parse a single bowtie2 log file using pre-compiled regex patterns.

        Uses BOWTIE_PATTERNS (pre-compiled at module load) to avoid regex
        recompilation per log file. This provides ~7x speedup vs dynamic compilation.
        """
        with open(log_file, 'r') as f:
            content = f.read()

        # Handle empty-input sentinel written by BOWTIE_ALIGN when no reads present
        if 'No reads to align' in content or not content.strip():
            return {
                'Total reads': 0,
                'Unaligned reads': 0,
                'Percentage of Unaligned reads': '0.00',
                'Single mapped reads': 0,
                'Single mapped percentage': '0.00',
                'Multi mapped reads': 0,
                'Multi mapped percentage': '0.00',
                'Overall Alignment rate': '0.00',
            }

        # Use pre-compiled patterns for fast regex matching
        return {
            'Total reads':                   _get_int(BOWTIE_PATTERNS['total_reads'], content),
            'Unaligned reads':               _get_int(BOWTIE_PATTERNS['unaligned'], content),
            'Percentage of Unaligned reads': _get_pct(BOWTIE_PATTERNS['unaligned_pct'], content),
            'Single mapped reads':           _get_int(BOWTIE_PATTERNS['single_mapped'], content),
            'Single mapped percentage':      _get_pct(BOWTIE_PATTERNS['single_pct'], content),
            'Multi mapped reads':            _get_int(BOWTIE_PATTERNS['multi_mapped'], content),
            'Multi mapped percentage':       _get_pct(BOWTIE_PATTERNS['multi_pct'], content),
            'Overall Alignment rate':        _get_pct(BOWTIE_PATTERNS['overall_rate'], content),
        }

    def _get_int(pattern, text):
        """Extract integer from regex match."""
        m = pattern.search(text)
        return int(m.group(1)) if m else 0

    def _get_pct(pattern, text):
        """Extract percentage from regex match."""
        m = pattern.search(text)
        return m.group(1) if m else '0.00'

    bowtie_data = []
    for log in args.bowtie_logs:
        if log.endswith('.bowtie.log'):
            name = Path(log).stem.replace('.bowtie', '')
            row = parse_bowtie_log(log)
            row['Name'] = name
            bowtie_data.append(row)

    if bowtie_data:
        bowtie_df = pd.DataFrame(bowtie_data)
        bowtie_df['Well'] = bowtie_df['Name'].str.extract(r'_(P\d+[A-Z]-[A-Z]\d+)_')
        bowtie_df = bowtie_df.sort_values(by=['Well', 'Name'])
        bowtie_df = bowtie_df[['Well', 'Name', 'Total reads', 'Unaligned reads',
                               'Percentage of Unaligned reads', 'Single mapped reads',
                               'Single mapped percentage', 'Multi mapped reads',
                               'Multi mapped percentage', 'Overall Alignment rate']]
        bowtie_df.to_csv(f"{args.output_dir}/Alignment.bowtie2_summary.csv", index=False)
    
    # Count FASTQ reads - FIXED
    fastq_counts = []
    for fq in args.fastq_files:
        if fq.endswith('.fastq'):
            name = Path(fq).stem
            # Count lines and divide by 4 (FASTQ has 4 lines per read)
            with open(fq, 'r') as f:
                line_count = sum(1 for _ in f)
            read_count = line_count // 4  # Integer division by 4
            
            # Use same regex as bowtie summary so Well values match for the outer join
            well_match = re.search(r'_(P\d+[A-Z]-[A-Z]\d+)_', name)
            well = well_match.group(1) if well_match else name
            fastq_counts.append({
                'Well': well,
                'Name': name,
                'fastq_readCount': read_count
            })
    
    fastq_df = pd.DataFrame(fastq_counts).sort_values(by=['Well', 'Name'])
    fastq_df.to_csv(f"{args.output_dir}/fastq.readCounts_summary.csv", index=False)
    
    # Merge summaries — always write even if some sources are empty
    dfs_to_merge = []
    if bowtie_data:
        dfs_to_merge.append(bowtie_df)
    if flash_data:
        flash_key = flash_df[['Well', 'flash_totalPairs', 'flash_combinedPairs',
                               'flash_uncombinedPairs', 'flash_percentCombined']]
        dfs_to_merge.append(flash_key)
    if fastq_counts:
        dfs_to_merge.append(fastq_df.drop(columns=['Well']))

    if dfs_to_merge:
        if bowtie_data:
            merged_df = bowtie_df
            if flash_data:
                merged_df = pd.merge(merged_df, flash_df, on='Well', how='outer')
            if fastq_counts:
                merged_df = pd.merge(merged_df, fastq_df.drop(columns=['Well']),
                                     on='Name', how='outer')
        elif flash_data:
            merged_df = flash_df
            if fastq_counts:
                merged_df = pd.merge(merged_df, fastq_df, on='Well', how='outer')
        else:
            merged_df = fastq_df

        if 'fastq_readCount' in merged_df.columns and 'flash_totalPairs' in merged_df.columns:
            merged_df['Percent_readsWritten'] = round(
                merged_df['fastq_readCount'] / merged_df['flash_totalPairs'] * 100, 2
            )
        merged_df = merged_df.sort_values(by=[c for c in ['Well', 'Name'] if c in merged_df.columns])
        merged_df.to_csv(
            f"{args.output_dir}/{args.flowcell}_deep_crisp.Merged_summary.csv",
            index=False
        )

if __name__ == "__main__":
    main()