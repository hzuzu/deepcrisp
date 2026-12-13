#!/usr/bin/env python3

import pandas as pd
import sys
from pathlib import Path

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

def parse_all_flash_logs(log_files, output_file):
    """Parse all flash log files."""
    flash_data = []
    
    for log_file in log_files:
        if log_file.endswith('.flash.log'):
            well = Path(log_file).stem.replace('.flash', '')
            data = parse_flash_log(log_file)
            data['Well'] = well
            flash_data.append(data)
    
    df = pd.DataFrame(flash_data)
    df = df.sort_values('Well')
    df = df[['Well', 'flash_totalPairs', 'flash_combinedPairs', 
             'flash_uncombinedPairs', 'flash_percentCombined']]
    df.to_csv(output_file, index=False)

if __name__ == "__main__":
    log_files = sys.argv[1:-1]
    output_file = sys.argv[-1]
    parse_all_flash_logs(log_files, output_file)