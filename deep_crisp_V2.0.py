
"""

script to run Genome Engineering DeepSeq analysis pipeline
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


## logging config
def setup_logging(log_file):
    """
    Set up logging configuration.

    Args:
        log_file (str): Path to the log file.

    Returns:
        None
    """
    logging.basicConfig(filename=log_file,
                        filemode='w',
                        level=logging.DEBUG,
                        format='%(asctime)s --> %(message)s',
                        datefmt='%d-%b-%y %H:%M:%S')

def parse_args():
    """
    Parse command line arguments.

    Returns:
        argparse.Namespace: Parsed command line arguments.
    """
    parser = argparse.ArgumentParser(
        description="Script to analyze Targeted Deep-Seq data",
        usage="\npython %(prog)s -f <flowcell_id> -s <submission_sheet> -o <output_directory> -n <num_proc>",
        epilog="Example usage: python deep_crisp_V2.0.py  -f AAFHN7FM5 -s deep_seq.csv -o results/ -n 20",
        formatter_class=argparse.RawTextHelpFormatter
    )

    optional = parser._action_groups.pop() # Edited this line
    required_args = parser.add_argument_group('Required arguments')
    required_args.add_argument("-f", "--flowcell", type=str, help='LIMS flow Cell ID', required = True,  metavar='')
    required_args.add_argument("-s" , "--submission_sheet", type=str, help='Path of Deep seq submission sheet in csv format', required = True,  metavar='')
    required_args.add_argument("-o", "--output_dir", type=str, help="Path to the output results directory", metavar='')
    parser.add_argument("-n", "--num_proc", type=int, default=40, help="Number of processors to use (default: 40)")
    parser.add_argument("-d", "--fastq_dir", type=str, help="path to fastq directory")
    parser.add_argument("-t", "--machine",default='NextSeq', type=str, help="machine type [NextSeq_2000 or AVITI]", metavar='')
    parser._action_groups.append(optional) # added this line
    parser._optionals.title = "Optional Arguments"
    return parser.parse_args()

def create_dir(dir_main):
    """
    Create necessary directories inside the given path.

    Args:
        dir_main (str): Path to the main results directory.

    Returns:
        tuple: Paths to the created directories.
    """
    # Create main results directory if it does not exist
    #os.makedirs(dir_main,exist_ok=True)

    # Specify the directory names
    directories = ["working_temp/flash", "working_temp/cutadpt", "working_temp/bowtie2/index", "working_temp/bowtie2/Align", "fastq/", "top_10_fasta", "top_10_Visualization",
                   "working_temp/fasta_collapsed/", "working_temp/clustal_align/"]

    # Create the directories inside the given path
    for directory in directories:
        path = os.path.join(dir_main, directory)
        os.makedirs(path, exist_ok=True)
    flash_dir = os.path.join(dir_main,"working_temp/flash/")
    cutadpt_dir = os.path.join(dir_main,"working_temp/cutadpt/")
    bowtie2_index_dir = os.path.join(dir_main,"working_temp/bowtie2/index/")
    bowtie2_align_dir = os.path.join(dir_main,"working_temp/bowtie2/Align/")
    fasta_collapsed_dir = os.path.join(dir_main,"working_temp/fasta_collapsed/")
    clustal_align_dir = os.path.join(dir_main,"working_temp/clustal_align/")
    fastq_dir = os.path.join(dir_main,"fastq/")
    top_10_fasta_dir = os.path.join(dir_main,"top_10_fasta/")
    top_10_html_dir = os.path.join(dir_main,"top_10_Visualization/")
    return flash_dir, cutadpt_dir, bowtie2_index_dir, bowtie2_align_dir, fastq_dir, top_10_fasta_dir, top_10_html_dir, fasta_collapsed_dir, clustal_align_dir

def sample_sheet(input_sheet):
    """
    Read input sample sheet and return a pandas DataFrame.

    Args:
        input_sheet (str): Path to the input sample sheet in csv format.

    Returns:
        defaultdict: Dictionary of amplicons.
    """

    sample_sheet_d_df = pd.read_csv(input_sheet, dtype=str)
    # dict key is wellname, value is a list with sample name and amplicon seqeunce (ref_seq)
    amplicons_dict = defaultdict(list)
    for index, row in sample_sheet_d_df.iterrows():
        if row['Well'] != "":
            amplicons_dict[row['Well']].append([str(row['Sample_Name']), str(row['ref_seq']).upper()])

    return amplicons_dict


def fastq_paths(data_temp_path:str, machine:str):
    """
    Read the analysis directory containing the fastq files and return a dictionary of the fastq files for R1 and R2.

    Keys are well names and values are a dictionary with keys R1 and R2 and values are the path to the fastq files.

    Args:
        data_temp_path (str): Path to the analysis directory containing the fastq files.
        machine (str): Machine type [NextSeq_2000 or AVITI].

    Returns:
        defaultdict: Dictionary of fastq files.
    """
    file_list = defaultdict(dict)  # Use a simpler defaultdict definition
    
    for root, dirs, files in os.walk(data_temp_path):
        for file in files:
            if machine == "NextSeq_2000":
                if file.endswith(("_001.fastq", "_001.fastq.gz")):
                    sample_name = "-".join(file.split('-')[1:3])  # Get the sample name from the file name
                    if '_R1_001.' in file:
                        file_list[sample_name]['R1'] = os.path.join(root, file)
                        file_list[sample_name]['R2'] = os.path.join(root, file.replace('_R1_001.', '_R2_001.'))
                    elif '_R2_001.' in file:
                        file_list[sample_name]['R2'] = os.path.join(root, file)
                        file_list[sample_name]['R1'] = os.path.join(root, file.replace('_R2_001.', '_R1_001.'))
            elif machine == "AVITI":
                if file.endswith(("_R1.fastq", "_R1.fastq.gz")):
                    sample_name = "-".join(file.split('-')[1:3])  # Get the sample name from the file name
                    if '_R1.' in file:
                        file_list[sample_name]['R1'] = os.path.join(root, file)
                        file_list[sample_name]['R2'] = os.path.join(root, file.replace('_R1.', '_R2.'))
                    elif '_R2.' in file:
                        file_list[sample_name]['R2'] = os.path.join(root, file)
                        file_list[sample_name]['R1'] = os.path.join(root, file.replace('_R2.', '_R1.'))
            else:
                logging.error("Machine is unrecognized, specify the machine type used to run this order using '-s' option ")
                sys.exit(1)
    if len(file_list) == 0:
        logging.error("The fastq path returned no fastq files")

    # # change well names if they are P01, P02, etc to P1, P2, etc
    # updated_file_dict = {}
    # pattern = regex.compile(r'P0(\d)')
    # for key, value in file_list.items():
    #     new_key = pattern.sub(r'P\1', key)
    #     updated_file_dict[new_key] = value

    return file_list

def flash_trim(well, fastqs):
    """
    Run flash and use cutadpt to trim each fastq file to 20 bp.

    Args:
        well (str): Well name.
        fastqs (dict): Dictionary of fastq files.

    Returns:
        None
    """
    cmd_flash = f"flash -t {args.num_proc} -o {well} -d {os.path.join(flash_dir)} -M 300 {fastqs[well]['R1']} {fastqs[well]['R2']} > {os.path.join(flash_dir, well)}.flash.log"
    cmd_cutadpt1 = f"cutadapt -l 20 -j 0 {fastqs[well]['R1']} >{os.path.join(cutadpt_dir, well)}_R1.trimmed.fastq 2> {os.path.join(cutadpt_dir, well)}_R1.trimmed.log"
    cmd_cutadpt2 = f"cutadapt -l 20 -j 0 {fastqs[well]['R2']} >{os.path.join(cutadpt_dir, well)}_R2.trimmed.fastq 2> {os.path.join(cutadpt_dir, well)}_R2.trimmed.log"
    commands = [cmd_flash, cmd_cutadpt1, cmd_cutadpt2]
    # print(cmd_flash)
    for cmd in commands:
        sb.run(cmd, shell=True)
        # print(cmd)

def bowtie_samtools(amps, bowtie2_index_dir, bowtie2_align_dir):
    """
    Run bowtie2 and samtools to map reads to each amplicon and extract the mapped read headers.

    Args:
        amps (list): List of amplicons.
        bowtie2_index_dir (str): Path to the bowtie2 index directory.
        bowtie2_align_dir (str): Path to the bowtie2 alignment directory.

    Returns:
        None
    """
    for amp in amps:
        open(f"{os.path.join(bowtie2_index_dir, amp[0])}.ref.fasta", 'w+').writelines([f">{amp[0]}\n{amp[1]}\n"])
        index_cmd = f"bowtie2-build -f {os.path.join(bowtie2_index_dir, amp[0])}.ref.fasta -q {os.path.join(bowtie2_index_dir, amp[0])}" # index directory has to be created before running this command
        cmd_bowtie = f"bowtie2 -p {args.num_proc} -x {os.path.join(bowtie2_index_dir, amp[0])} -q --no-discordant --no-mixed --sam-no-qname-trunc --end-to-end -I {len(amp[1]) -100} -X {len(amp[1]) + 100} -1 {os.path.join(cutadpt_dir, well)}_R1.trimmed.fastq -2 {os.path.join(cutadpt_dir, well)}_R2.trimmed.fastq 2>{os.path.join(bowtie2_align_dir, amp[0])}.bowtie.log | samtools view -bS -o {os.path.join(bowtie2_align_dir, amp[0])}.bam"
        cmd_mapped_reads = f"samtools view -F 4 -@ {args.num_proc} {os.path.join(bowtie2_align_dir, amp[0])}.bam | grep -v '^@' | cut -f1 | awk -F ' ' '{{print $1}}' | sort | uniq > {os.path.join(bowtie2_align_dir, amp[0])}.mapped.reads.txt"
        commands = [index_cmd, cmd_bowtie, cmd_mapped_reads]
        for cmd in commands:
            # print(cmd)
            sb.run(cmd, shell=True)


def bowtie2_summary(result_dir):
    """
    Generate a summary of bowtie2 alignment results.

    Args:
        result_dir (str): Path to the result directory.

    Returns:
        pd.DataFrame: DataFrame containing the summary of bowtie2 alignment results.
    """
    parsed_rows = []

    for root, dirs, files in os.walk(os.path.join(result_dir, "working_temp/bowtie2/Align")):
        for filename in files:
            if filename.endswith('.bowtie.log'):
                file_path = os.path.join(root, filename)
                
                with open(file_path) as f:
                    temp_list = [filename.replace('.bowtie.log', '')]
                    
                    for line in f:
                        line = line.strip().split(' ')
                        temp_list.extend([line[0], line[1]])
                    
                    words = [w.replace('%', '') for w in temp_list]
                    parsed_rows.append(words)

    col_names = ['Name', 'Total reads','na1','na2', 'na3','Unaligned reads','Percentage of Unaligned reads',
    'Single mapped reads', 'Single mapped percentage', 'Multi mapped reads','Multi mapped percentage', 'Overall Alignment rate','na4']
    df_align = pd.DataFrame(parsed_rows, columns=col_names)
    df_align = df_align.drop(['na1','na2', 'na3','na4'], axis=1)
    # return df_align
    df_align['Percentage of Unaligned reads'] = df_align['Percentage of Unaligned reads'].str.replace(r'[\(\)]', '',regex=True)
    df_align['Multi mapped percentage'] = df_align['Multi mapped percentage'].str.replace(r'[\(\)]', '', regex=True)
    df_align['Single mapped percentage'] = df_align['Single mapped percentage'].str.replace(r'[\(\)]', '', regex=True)
    df_align.loc[df_align['Total reads'] == 'Unable', df_align.columns != 'Name'] = 0
    df_align['Well'] = df_align['Name'].str.extract(r'_([^_]+)_')
    df_sorted = df_align.sort_values(by=['Well','Name'])
    df_sorted = df_sorted[['Well', 'Name', 'Total reads','Unaligned reads', 'Percentage of Unaligned reads', 'Single mapped reads', 'Single mapped percentage',
                        'Multi mapped reads', 'Multi mapped percentage', 'Overall Alignment rate']]
    return df_sorted

# read and parse Flash log file
def parse_flash_log(flash_log_fh) -> dict():
    """
    Parse the flash log file and return the combined pairs and uncombined pairs
    """
    with open(flash_log_fh, 'r') as f:
        for lines in f:
            line = lines.strip()
            if "Total pairs" in line:
                total_pairs = int(line.split()[-1])
            elif "Combined pairs" in line:
                combined_pairs = int(line.split()[-1])
            elif "Uncombined pairs" in line:
                uncombined_pairs = int(line.split()[-1])
            elif "Percent combined" in line:
                percent_combined = float(line.split()[-1].replace('%', ''))
    return {'total_pairs': total_pairs, 'combined_pairs': combined_pairs, 'uncombined_pairs': uncombined_pairs, 'percent_combined': percent_combined}

def parse_flash_logs_all(flash_log_dir) -> pd.DataFrame():
    """
    Parse all flash log files in a directory and return a dataframe of the combined pairs and uncombined pairs
    """
    flash_log_dict = defaultdict(dict)
    for root, dirs, files in os.walk(flash_dir):
        for filename in files:
            if filename.endswith('.flash.log'):
                file_path = os.path.join(root, filename)
                flash_log_dict[filename.replace('.flash.log', '')] = parse_flash_log(file_path)
    # convert to a dataframe
    flash_log_df = pd.DataFrame(flash_log_dict).T.reset_index().rename(columns={'index': 'Well'})
    # flash_log_df.columns = ['Well', 'flash_totalPairs', 'flash_combinedPairs', 'flash_uncombinedPairs', 'flash_percentCombined']
    flash_log_df.rename(columns={'total_pairs': 'flash_totalPairs', 'combined_pairs': 'flash_combinedPairs', 'uncombined_pairs': 'flash_uncombinedPairs', 'percent_combined':'flash_percentCombined'}, inplace=True)
    flash_log_df = flash_log_df.sort_values(by='Well')
    flash_log_df = flash_log_df[['Well', 'flash_totalPairs', 'flash_combinedPairs', 'flash_uncombinedPairs', 'flash_percentCombined']]
    return flash_log_df

## final fastq read count summary
def fastq_readCount(fastq_fh):
    """
    Get the read count from a fastq file

    Parameters:
    fastq_fh (str): The file path of the fastq file.

    Returns:
    int: The number of reads in the fastq file.
    """
    read_count = 0
    with open(fastq_fh, 'r') as f:
        for lines in f:
            if lines.startswith('@'):
                read_count += 1
    return read_count

# read all fastq files in a directory and return a dictionary of the read counts
def fastq_readCounts_all(fastq_dir) -> pd.DataFrame():
    """
    Get the read counts from all fastq files in a directory
    """
    read_counts = defaultdict(int)
    for root, dirs, files in os.walk(fastq_dir):
        for filename in files:
            if filename.endswith('.fastq'):
                file_path = os.path.join(root, filename)
                read_counts[filename.replace('.fastq', '')] = fastq_readCount(file_path)
    # convert the dictionary to a dataframe
    fastq_read_df = pd.DataFrame.from_dict(read_counts, orient='index').reset_index().rename(columns={'index': 'Name', 0: 'fastq_readCount'})
    fastq_read_df['Well'] = fastq_read_df['Name'].str.extract(r'_([^_]+)_')
    fastq_read_df = fastq_read_df.sort_values(by='Name')
    fastq_read_df= fastq_read_df[['Well', 'Name', 'fastq_readCount']]
    fastq_read_df_sorted = fastq_read_df.sort_values(by=['Well','Name'])
    return fastq_read_df_sorted

def downstream(well, amps):

        for amp in amps:            
            if os.path.isfile(os.path.join(flash_dir, well) +  ".extendedFrags.fastq") and os.stat(os.path.join(flash_dir, well) +  ".extendedFrags.fastq").st_size != 0: 
                    cmd_extract =  f"seqtk subseq {os.path.join(flash_dir, well)}.extendedFrags.fastq {os.path.join(bowtie2_align_dir, amp[0])}.mapped.reads.txt > {os.path.join(fastq_dir, amp[0])}.fastq 2> {os.path.join(bowtie2_align_dir, amp[0])}.seqtk.log"
                    sb.run(cmd_extract, shell=True)
            else:
                logging.error(f"[cdm_extract] The fastq file from flash {os.path.join(flash_dir, well)}.extendedFrags.fastq, is missing or empty")
                continue
            if os.path.isfile(os.path.join(fastq_dir, amp[0]) + ".fastq") and os.stat(os.path.join(fastq_dir, amp[0]) + ".fastq").st_size != 0: 
                cmd_fastx_collapser = f"fastx_collapser -i {os.path.join(fastq_dir, amp[0])}.fastq | head -20 > {os.path.join(fasta_collapsed_dir, amp[0])}.collapsed.fasta_temp 2> {os.path.join(fasta_collapsed_dir, amp[0])}.fastx_collapser.log"
                sb.run(cmd_fastx_collapser, shell=True)
            else:
                logging.error(f"[cmd_fastx_collapser] The final fastq file {os.path.join(fastq_dir, amp[0])}.fastq , is missing or empty to collapse reads")
                continue
            if os.path.isfile(os.path.join(bowtie2_index_dir, amp[0]) + ".ref.fasta") and os.stat(os.path.join(bowtie2_index_dir, amp[0]) + ".ref.fasta").st_size != 0 and os.path.isfile(os.path.join(fasta_collapsed_dir, amp[0]) + ".collapsed.fasta_temp") and os.stat(os.path.join(fasta_collapsed_dir, amp[0]) + ".collapsed.fasta_temp").st_size != 0: 
                cmd_fasta_cat = f"cat {os.path.join(bowtie2_index_dir, amp[0])}.ref.fasta {os.path.join(fasta_collapsed_dir, amp[0])}.collapsed.fasta_temp > {os.path.join(top_10_fasta_dir, amp[0])}.fasta"
                sb.run(cmd_fasta_cat, shell=True)
            else:
                logging.error(f"[cmd_fasta_cat] The reference fasta {os.path.join(bowtie2_index_dir, amp[0])}.ref.fasta or The collapsed fasta {os.path.join(fasta_collapsed_dir, amp[0])}.collapsed.fasta_temp , is missing or empty")
                continue
            if os.path.isfile(os.path.join(top_10_fasta_dir, amp[0]) + ".fasta") and os.stat(os.path.join(top_10_fasta_dir, amp[0]) + ".fasta").st_size != 0: 
                cmd_clusalo = f"clustalo -i {os.path.join(top_10_fasta_dir, amp[0])}.fasta -o {os.path.join(clustalo_dir, amp[0])}.aligned.fasta --force --outfmt=fa --dealign 2> {os.path.join(clustalo_dir, amp[0])}.clustalo.log"
                sb.run(cmd_clusalo, shell=True)
            else:
                logging.error(f"[cmd_clusalo] The collapsed {os.path.join(top_10_fasta_dir, amp[0])}.fasta , is missing or empty")
                continue
            if os.path.isfile(os.path.join(clustalo_dir, amp[0]) + ".aligned.fasta") and os.stat(os.path.join(clustalo_dir, amp[0]) + ".aligned.fasta").st_size != 0: 
                cmd_mview = f"mview -in fasta -html head -width 160 -coloring any -colorfile {cfg.COLORFILE} -css on -colormap DeepCrisp -coloring any {os.path.join(clustalo_dir, amp[0])}.aligned.fasta > {os.path.join(mview_dir, amp[0])}.html 2> {os.path.join(mview_dir, amp[0])}.mview.log"
                sb.run(cmd_mview, shell=True)
            else:
                logging.error(f"cmd_mview {os.path.join(clustalo_dir, amp[0])}.aligned.fasta , is missing or empty")
                continue



if __name__ == "__main__":
    args = parse_args()

    # Parse arguments
    flowcell_id = args.flowcell
    # flowcell_id = 'SC2127967'
    input_sheet = args.submission_sheet
    result_dir = args.output_dir


    # Create directories
    flash_dir, cutadpt_dir, bowtie2_index_dir, bowtie2_align_dir, fastq_dir, top_10_fasta_dir, mview_dir, fasta_collapsed_dir, clustalo_dir = create_dir(result_dir)
    
    # # Create log file
    log_file = os.path.join(result_dir, f"{flowcell_id}_deep_crisp.log")
    # #Setup logging
    setup_logging(log_file) 
    logging.info("Starting Pipeline")

    # Log the arguments
    # logging.info(f"order-ID: {lims_.flowcellToOrderID(flowcell_id)}")
    logging.info(f"Flowcell ID: {flowcell_id}")
    logging.info(f"Submission sheet: {input_sheet}")
    logging.info(f"Output directory: {result_dir}")

    # command used
    logging.info(f"Command used: {' '.join(sys.argv)}")

    logging.info("Directories Created")

    # Get machine type
    if args.machine:
        if args.machine == 'NextSeq_2000':
            machineType = 'NextSeq_2000'
        elif args.machine == 'AVITI':
            machineType = args.machine
    else:
        try:
            machineType = lims_.get_machineType(flowcell_id)
        except:
            logging.error("Machine type not found")
            sys.exit(1)
    logging.info(f"Machine type: {machineType}")
    
    # Get fastq path
    if args.fastq_dir:
        data_path = os.path.join(args.fastq_dir)
    else:
        try:
            data_path = lims_.get_fastqPath(flowcell_id)
        except:
            logging.error("Flowcell not found")
            sys.exit(1)
    logging.info(f"Fastq path: {data_path}")

    # Read sample sheet
    try:
    # Dictionary exists and has values
        amplicons = sample_sheet(input_sheet) #dictionary of amplicons
    except:
        # Dictionary does not exist or is empty
        logging.error("Dictionary does not exist or is empty.")
        sys.exit(1)
    logging.info("Argument parsed and sample sheet read")
    logging.info("Starting analysis")
    fastqs = fastq_paths(data_path, machine=machineType)  #dictionary of fastq files with keys R1 and R2
    # print(fastqs.keys())


    for well,amps in amplicons.items():
        logging.info(f"\nPROCESSING Well: {well}")
        try:
            flash_trim(well, fastqs)    
        except:
            logging.error(f"Error in {well} {amps} in flash_trim")
            continue
        try:
            bowtie_samtools(amps, bowtie2_index_dir, bowtie2_align_dir)
        except:
            logging.error(f"Error in {well} {amps} in bowtie_samtools")
            continue
        try:
            downstream(well, amps)
        except:
            logging.error(f"Error in {well} {amps} or downstream")
            continue
    logging.info("Downstream analysis completed")

    # compute summary
    bowtie2_summary_df = bowtie2_summary(result_dir)
    flash_summary_df = parse_flash_logs_all(flash_dir)
    fastq_read_df = fastq_readCounts_all(fastq_dir)

    #remove 'Well' column from fastq_read_df before merge
    fastq_read_df_2 = fastq_read_df.drop(columns=['Well'])
    merged_summary_df = pd.merge(pd.merge(bowtie2_summary_df, flash_summary_df, on='Well', how='outer'), fastq_read_df_2, on='Name', how='outer')
    merged_summary_df['Percent_readsWritten'] = round(merged_summary_df['fastq_readCount'] / merged_summary_df['flash_totalPairs'] * 100,2)
    merged_summary_df_sorted = merged_summary_df.sort_values(by=['Well','Name'])

    #write summary files
    flash_summary_df.to_csv(os.path.join(result_dir, "PairMerge.flash_summary.csv"), index=False)
    bowtie2_summary_df.to_csv(os.path.join(result_dir, "Alignment.bowtie2_summary.csv"), index=False)
    fastq_read_df.to_csv(os.path.join(result_dir, "fastq.readCounts_summary.csv"), index=False)
    merged_summary_df_sorted.to_csv(os.path.join(result_dir, f"{flowcell_id}_deep_crisp.Merged_summary.csv"), index=False)
    logging.info("Summary files written")
    logging.info("Pipeline Completed")
    sys.exit(0)

