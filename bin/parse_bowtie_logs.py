#!/usr/bin/env python3

import pandas as pd
import sys
from pathlib import Path

def parse_all_bowtie_logs(log_files, output_file):
    """Parse all bowtie2 log files."""
    bowtie_data = []
    
    for log_file in log_files:
        if log_file.endswith('.bowtie.log'):
            name = Path(log_file).stem.replace('.bowtie', '')
            
            with open(log_file, 'r') as f:
                temp_list = [name]
                for line in f:
                    parts = line.strip().split(' ')
                    temp_list.extend([parts[0], parts[1] if len(parts) > 1 else ''])
                bowtie_data.append(temp_list)
    
    if not bowtie_data:
        pd.DataFrame().to_csv(output_file, index=False)
        return
    
    col_names = ['Name', 'Total reads', 'na1', 'na2', 'na3', 'Unaligned reads',
                 'Percentage of Unaligned reads', 'Single mapped reads', 
                 'Single mapped percentage', 'Multi mapped reads',
                 'Multi mapped percentage', 'Overall Alignment rate', 'na4']
    
    df = pd.DataFrame(bowtie_data, columns=col_names)
    df = df.drop(['na1', 'na2', 'na3', 'na4'], axis=1)
    
    df['Percentage of Unaligned reads'] = df['Percentage of Unaligned reads'].str.replace(r'[\(\)]', '', regex=True)
    df['Multi mapped percentage'] = df['Multi mapped percentage'].str.replace(r'[\(\)]', '', regex=True)
    df['Single mapped percentage'] = df['Single mapped percentage'].str.replace(r'[\(\)]', '', regex=True)
    
    df.loc[df['Total reads'] == 'Unable', df.columns != 'Name'] = 0
    df['Well'] = df['Name'].str.extract(r'_([^_]+)_')
    df = df.sort_values(by=['Well', 'Name'])
    
    df = df[['Well', 'Name', 'Total reads', 'Unaligned reads', 
             'Percentage of Unaligned reads', 'Single mapped reads', 
             'Single mapped percentage', 'Multi mapped reads', 
             'Multi mapped percentage', 'Overall Alignment rate']]
    
    df.to_csv(output_file, index=False)

if __name__ == "__main__":
    log_files = sys.argv[1:-1]
    output_file = sys.argv[-1]
    parse_all_bowtie_logs(log_files, output_file)