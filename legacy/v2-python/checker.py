
"""
Check script for deepscrisp
This script performs the following tasks:
1. Sets up logging to a specified log file.
2. Retrieves all order directories from the analysis path.
3. Retrieves all order directories from the fastq path, ensuring they contain a 'CopyComplete.txt' file.
4. Reads a list of completed orders from a specified file.
5. Identifies orders that are present in the fastq path but not in the list of completed orders.
6. For each missing order, checks if it is a targeted deep sequencing project.
7. If it is, finds the corresponding submission sheet and runs the deep_crisp analysis script.
8. Logs appropriate messages for each step and any errors encountered.
Dependencies:
- logging
- os
- re
- glob
- sys
- subprocess as sb
- lims_
Logging:
Logs are written to $DEEPCRISP_LOG_DIR/checker.log.
Paths:
- fastq_path: Path to the Genome Engineering analysis folder.
- analysis_path: Path to the analysis folder.
- orders_done.txt: File containing the list of completed orders.
Functions:
- None
Usage:
Run the script directly to perform the checks and analysis.
# 07/31/2023
# author : hhassan
"""
import logging
import os
import re
import glob
import sys
import subprocess as sb
import lims_
import config as cfg


# Set up logging

logging.basicConfig(filename=cfg.CHECKER_LOG,
                    filemode='a',
                    level=logging.DEBUG,
                    format='%(asctime)s -> %(message)s',
                    datefmt='%d-%b-%y %H:%M:%S')

fastq_path = cfg.FASTQ_ROOT
analysis_path = cfg.RESULTS_DIR


analysis_order_set = set()
# Get all the orders from the results folder
for name in os.listdir(analysis_path):
     if os.path.isdir(os.path.join(analysis_path, name)):
          if re.match(cfg.ORDER_ID_REGEX, name):
                analysis_order_set.add(re.search(cfg.ORDER_ID_REGEX, name).group())

#print(analysis_order_set)
# #Get all the orders from the FASTQ root folder
fastq_order_set = set()
for name in os.listdir(fastq_path):
     if name != "Log_Files":
            # print(name)
            if os.path.isdir(os.path.join(fastq_path, name)): # Get dir for each reasearcher
                for order_id in os.listdir(os.path.join(fastq_path, name)):
                    if not order_id.endswith('.html'): #Remove the archived links
                        fastq_path_tmp = glob.glob(f"{os.path.join(fastq_path, name, order_id)}/*")
                        if len(fastq_path_tmp) ==1 :
                            if os.path.exists(os.path.join(fastq_path_tmp[0], 'CopyComplete.txt')):
                                fastq_order_set.add(order_id)
                        else:
                            logging.error(f"More than one flowcell in {os.path.join(fastq_path, name, order_id)}, Run this manually")


                    

orders_done = set()
with open(cfg.DONE_FILE, 'a+') as f:
    f.seek(0)
    for lines in f:
        line = " ".join(lines.strip().split('\t'))
        # analysis_order_set.add(re.search(cfg.ORDER_ID_REGEX, name).group())
        if re.search(cfg.ORDER_ID_REGEX, line):
            orders_done.add(re.search(cfg.ORDER_ID_REGEX, line).group())

f.close()

# print(orders_done)
# print(analysis_order_set)



missing_orders_set = fastq_order_set - orders_done
# print(missing_orders_set)



if len(missing_orders_set) > 0:
    for order in missing_orders_set:
        if lims_.get_projectType(order) == 'Targeted Deep Sequencing.':
            submission_sheet_tmp = glob.glob(f"{cfg.SUBMISSION_DIR}/DeepSeqSubmission_*{order}*.csv")
            # print(submission_sheet_tmp)
            if len(submission_sheet_tmp) == 1:
                if (os.path.exists(submission_sheet_tmp[0])) and os.path.getsize(submission_sheet_tmp[0]) > 0:
                    sb.run(["python", f"{cfg.TOOLS_DIR}/run_deepcrisp.py", "-m", order])
                    logging.error(f"Submitted job for {order}, check {os.path.join(analysis_path)} for logs")
                else:
                    logging.error(f"Submission sheet found for {order} has issues, please specify the correct submission sheet using '-s' option")
                    continue
            else:
                logging.error(f"Submission sheet found for {order} is zero or multiple submission sheets are found, please specify the correct submission sheet using '-s' option")
                continue
        else:
            logging.error(f"{order} is not a targeted deep sequencing project")
            continue
else:
     logging.info("No New orders found")


