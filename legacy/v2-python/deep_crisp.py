#!/usr/bin/python3

############################
'''
This script generates and submits DeepCrisp scripts for running on a SLURM cluster.
Author: hhassan
Date: 07/06/2023
Usage:
    python run_deepcrisp.py -m <order ID> -s <submission sheet> -o <output directory>
Arguments:
    -m, --order_id (str, required): LIMS order ID.
    -s, --submission_sheet (str, optional): Path of Deep seq submission sheet in CSV format.
    -o, --output_dir (str, optional): Path to the output results directory.
    -d, --fastq_dir (str, optional): Path to fastq directory.
    -t, --machine (str, optional): Machine type [NextSeq or AVITI].
Description:
    This script performs the following steps:
    1. Parses command-line arguments.
    2. Logs the process to a specified log file.
    3. Extracts the flowcell ID for the given order.
    4. Determines the machine type based on the provided argument or LIMS data.
    5. Extracts the submission sheet for the given order.
    6. Sets the output directory.
    7. Constructs the command to run the DeepCrisp script.
    8. Writes a SLURM batch script to submit the job to SLURM.
    9. Creates necessary directories and submits the job using `sbatch`.
Functions:
    system_call(command: list) -> tuple:
        Executes a system command and returns the output and success status.
Logging:
    Logs are written to $DEEPCRISP_LOG_DIR/checker.log.
Example:
    python run_deepcrisp.py -m ORDER-XXXX -s /path/to/submission_sheet.csv -o /path/to/output_dir


# script to generate deepcrisp scripts for running on a SLURM cluster
# author: hhassan
# Date: 07/06/2023
# usage: 
# python 
'''
# ########################## 


#from subprocess import check_output, CalledProcessError, STDOUT, call
import subprocess as sb
import argparse
import os
import stat
import sys
import lims_
import config as cfg
import glob
import logging


def system_call(command: list) -> tuple:
    """ 
    params:
        command: list of strings, ex. `["ls", "-l"]`
    returns: output, success
    """
    try:
        output = sb.check_output(command, stderr=sb.STDOUT).decode()
        success = True
    except sb.CalledProcessError as e:
        output = e.output.decode()
        success = False
    return output, success



parser = argparse.ArgumentParser(usage = "\n python run_deepcrisp.py -m <order ID> -s <submission sheet> -o <output directory>",
                                 description="Trigger script to run deepcrisp on a SLURM cluster")
optional = parser._action_groups.pop() # Edited this line
required_args = parser.add_argument_group('Required arguments')
required_args.add_argument("-m" , "--order_id", help='LIMS order ID',type=str, required = True)
parser.add_argument("-s" , "--submission_sheet", type=str, help='Path of Deep seq submssion sheet in csv format', required = False)
parser.add_argument("-o", "--output_dir", type=str,required=False, help="Path to the output results directory")
parser.add_argument("-d", "--fastq_dir", type=str, help="path to fastq directory")
parser.add_argument("-t", "--machine", type=str, help="machine type [NextSeq or AVITI]", metavar='', default='NextSeq')
parser._action_groups.append(optional) # added this line
parser._optionals.title = "Optional Arguments"
args = parser.parse_args()


logging.basicConfig(filename=cfg.CHECKER_LOG,
                    filemode='a',
                    level=logging.DEBUG,
                    format='%(asctime)s -> %(message)s',
                    datefmt='%d-%b-%y %H:%M:%S')



# extract flowcell id for order
if args.order_id:
    name = args.order_id
    flowcell_id = lims_.flowcell_name(args.order_id)
else:
    logging.error("Could not find Order ID, make sure you have the correct 'ORDER-XXXX' order ID")
    sys.exit(1)

# Get machine type

if args.machine:
    if args.machine == 'NextSeq' or machineType_return == 'MiSeq':
        machineType = 'NextSeq_2000'
    elif args.machine == 'AVITI':
        machineType = args.machine
    else:
        logging.error("Machine type not found")
        sys.exit(1)
else:
    try:
        machineType_return = lims_.machine_type(flowcell_id)
        if machineType_return == 'NextSeq 2000' or machineType_return == 'MiSeq i100':
            machineType = 'NextSeq_2000'
        elif machineType_return == 'AVITI':
            machineType = machineType_return
    except:
        logging.error("Machine type not found")
        sys.exit(1)

# extract submission sheet for order
if args.submission_sheet:
    submission_sheet = args.submission_sheet
else:
    try:
        submission_sheet_tmp = glob.glob(f"{cfg.SUBMISSION_DIR}/DeepSeqSubmission_*{name}*.csv")
        if len(submission_sheet_tmp) == 1:
            submission_sheet = submission_sheet_tmp[0]
        else:
            logging.error(f"There are multiple matching submission sheets for {name}, please specify the correct submission sheet using '-s' option")
            sys.exit(1)
    except:
        logging.error(f"Could not find submission sheet for {name}, make sure you have the correct path to the submission sheet")
        sys.exit(1)


if args.output_dir:
    result_dir = args.output_dir
else:
    result_dir = cfg.RESULTS_DIR

if args.fastq_dir:
    python_script = f"python {cfg.TOOLS_DIR}/deep_crisp_V2.0.py -f {flowcell_id} -s {submission_sheet} -o {result_dir}/{name}_{flowcell_id}/Data -d {os.path.join(args.fastq_dir)}"
else:
    python_script = f"python {cfg.TOOLS_DIR}/deep_crisp_V2.0.py -f {flowcell_id} -s {submission_sheet} -o {result_dir}/{name}_{flowcell_id}/Data"

if machineType:
    python_script = python_script + f" -t {machineType}"

# check if crispy sheet exists
crispy_sheet_fh = cfg.CRISPY_REFERENCE
crispy_out_sheet = f"{result_dir}/{name}_{flowcell_id}/Data/crispy_results/crispy_{name}_{flowcell_id}.csv"
python_script_crispy_gen = python_script_crispy = ''
if crispy_sheet_fh and os.path.exists(crispy_sheet_fh):
    python_script_crispy_gen = f"python {cfg.TOOLS_DIR}/crispy_sheet.py -s {submission_sheet} -o {crispy_out_sheet}"
    python_script_crispy = f"python {cfg.TOOLS_DIR}/CRISpy.modified_parallel_HH.py -s {crispy_out_sheet} -o {result_dir}/{name}_{flowcell_id}/Data/crispy_results -f {result_dir}/{name}_{flowcell_id}/Data/fastq/ 2> {result_dir}/{name}_{flowcell_id}/Data/{flowcell_id}_crispy.log"
# print(python_script)

write_script = f"""#!/bin/bash
{cfg.slurm_header()}
#SBATCH --job-name={name}_deepcrisp
#SBATCH --cpus-per-task=50
#SBATCH --mem=100gb
#SBATCH --time=20:00:00
#SBATCH --output={name}_deepcrisp.%j.log

module purge
ml deepcrisp/1.0


cd {result_dir}/{name}_{flowcell_id}/Data

echo "{name}" >> {cfg.DONE_FILE}
cp {submission_sheet} {result_dir}/{name}_{flowcell_id}/Data
{python_script}

## crispy
{('cp ' + crispy_sheet_fh + ' ' + result_dir + '/' + name + '_' + flowcell_id + '/Data') if crispy_sheet_fh else ''}
{python_script_crispy_gen}
{python_script_crispy}
"""

# print(write_script)

# NOTE: Main changes:
#  1) Don’t hardcode /usr/local/bin/sbatch (maintenance may move it). Use shutil.which("sbatch") with fallbacks.
#  2) Don’t use shell=True + a single string command (more fragile). Use a list of args.
#  3) Don’t override PATH/env (cron/nextflow env differences are the root cause). Keep os.environ.
#  4) Better logging: record sbatch path + stdout/stderr clearly.
#
# make sure submission doesn’t depend on interactive defaults (see above session)
#   (set DEEPCRISP_SLURM_PARTITION / _ACCOUNT / _QOS)

import os
import stat
import sys
import shutil
import subprocess as sb
import logging

if not os.path.exists(os.path.join(result_dir, name + "_" + flowcell_id, "Data")):
    data_dir = os.path.join(result_dir, name + "_" + flowcell_id, "Data")
    os.makedirs(data_dir, exist_ok=True)
    os.makedirs(os.path.join(data_dir, "crispy_results"), exist_ok=True)

    script_path = os.path.join(data_dir, f"{name}_deepcrisp.sh")
    with open(script_path, "w") as f:
        f.write(write_script)

    os.chmod(script_path, stat.S_IRWXU | stat.S_IRWXG | stat.S_IXOTH)

    # CHANGED: locate sbatch dynamically (more robust across HPC maintenance/paths)
    sbatch_bin = shutil.which("sbatch")
    if not sbatch_bin:
        for p in ("/usr/bin/sbatch", "/usr/local/bin/sbatch", "/opt/slurm/bin/sbatch"):
            if os.path.exists(p):
                sbatch_bin = p
                break
    if not sbatch_bin:
        logging.error("sbatch not found. PATH=%s", os.environ.get("PATH"))
        sys.exit(1)

    # CHANGED: no shell=True; pass args as a list; keep environment unchanged
    result = sb.run(
        [sbatch_bin, script_path],
        capture_output=True,
        text=True,
        env=os.environ.copy(),
    )

    if result.returncode != 0:
        logging.error(f"sbatch failed for {name}")
        logging.error(f"Attempted command: {sbatch_bin} {script_path}")
        logging.error(f"STDERR: {result.stderr.strip()}")
        logging.error(f"STDOUT: {result.stdout.strip()}")
        sys.exit(1)
    else:
        logging.info(f"sbatch submitted successfully for {name}: {result.stdout.strip()}")
        logging.info(
            f"DeepCrisp script for {name} has been submitted to SLURM.\n"
            f"Submission sheet used: {submission_sheet}\n"
            f"Output directory: {result_dir}/{name}_{flowcell_id}/Data\n"
            f"Machine Type:{machineType}\n"
            f"Flowcell ID: {flowcell_id}"
        )

    if args.fastq_dir:
        logging.info(f"Custom Fastq directory used: {os.path.join(args.fastq_dir)}")

else:
    logging.error(
        f"Output directory {result_dir}/{name}_{flowcell_id} already exists, "
        "please specify a different output directory using -o option"
    )
    sys.exit(1)
