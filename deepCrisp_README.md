DeepCrisp Pipeline

Comprehensive documentation for the **DeepCrisp** pipeline, which automates analysis for Genome Engineering sequencing projects.

---

## Table of Contents

1. [Overview](#overview)  
2. [Pipeline Scripts](#pipeline-scripts)  
3. [Pipeline Architecture](#pipeline-architecture)  
4. [Running the Pipeline](#running-the-pipeline)  
5. [Common Issues](#common-issues)  
6. [Troubleshooting](#troubleshooting)  

---

## Overview

The **DeepCrisp** pipeline consists of three main modules:

1. **DeepCrisp main script**  
2. **Crispy sample sheet generation**  
3. **Crispy run**

The pipeline is designed with the assumption that there is **one flowcell per order**.  <br/>
However, when the sequencing of first flowcell fails, a second one may be generated.  <br/>
The pipeline automatically starts when there is a single flowcell per order, but it will **not run** if multiple flowcells are detected for the same order.

---

## Pipeline Scripts

- **Script location:** `$DEEPCRISP_TOOLS_DIR`
- **Output directory:**  `$DEEPCRISP_RESULTS_DIR` 
- **Orders completed:** `$DEEPCRISP_LOG_DIR/orders_done.txt` 
- **Sample sheet directory:**  `$DEEPCRISP_SUBMISSION_DIR` 
- **Log for order checking (cronjob log):**  `$DEEPCRISP_LOG_DIR/checker.log` 

---

## Pipeline Architecture

A **cron job** (`cron_run_deepcrisp.sh` → `checker.py`) scans `$DEEPCRISP_FASTQ_ROOT` for new flowcells.

It then checks `orders_done.txt` to determine whether analysis has already been completed for a given order.  
If the order is **not found** in `orders_done.txt`, the pipeline is triggered.

### Workflow Summary

The Python script **`run_deepcrisp.py`**:

1. Verifies that the sample sheet exists  
2. Retrieves **Order ID**, **Flowcell ID**, and **FASTQ path** from LIMS  
3. Confirms all paths and files exist  
4. Creates an output directory in the format:  
   ```
   {ORDER_ID}_{Flowcell_ID}
   ```
   e.g., `ORDER-1234_SC2127967`  

5. Generates a SLURM batch script in the `$DEEPCRISP_RESULTS_DIR` output directory
6. Automatically submits the job to SLURM  

---

## Running the Pipeline

### Simplest Way to Restart or Rerun

```bash
ssh <cluster-login-node>
ml deepcrisp

python $DEEPCRISP_TOOLS_DIR/run_deepcrisp.py -m <ORDER_ID>
```

This command will:

- Run both **DeepCrisp** and **Crispy**
- Communicate with LIMS  
- Create output directories and SLURM scripts  
- Automatically submit the SLURM job  

You can optionally specify custom FASTQ or output directories, but the script still queries LIMS for order details.

If the SLURM script does **not** submit automatically, you can manually submit it:

```bash
sbatch <ORDER_ID>_deepcrisp.sh
```

---

### Running the Main DeepCrisp Script Manually

You can manually run the main script `deep_crisp_V2.0.py` on an interactive session or local machine:

```bash
ml deepcrisp
python $DEEPCRISP_TOOLS_DIR/deep_crisp_V2.0.py \
  -f <flowcell_id> \
  -s <submission_sheet_path> \
  -o <{result_dir}/{name}_{flowcell_id}/Data> \
  -d <fastq_dir_path>
```

---

##  Common Issues

### 1. Human Errors in the Sample Sheet

If errors are found in the sample sheet, simply resubmit the SLURM script:

```bash
sbatch <ORDER_ID>_deepcrisp.sh
```

---

### 2. Data Not Yet Copied to the Analysis Folder (Urgent Analysis Needed)

If data isn’t yet available in `$DEEPCRISP_FASTQ_ROOT`, copy it from the instrument output folder and rerun:

```bash
ssh <cluster-login-node>
ml deepcrisp

python $DEEPCRISP_TOOLS_DIR/run_deepcrisp.py -m <ORDER_ID>
```

Alternatively, specify the directories explicitly:

```bash
ssh <cluster-login-node>
ml deepcrisp

python $DEEPCRISP_TOOLS_DIR/run_deepcrisp.py \
  -m <ORDER_ID> \
  -o <OUTPUT_DIR> \
  -d <FASTQ_DIR>
```

---

### 3. Missing LIMS Information from API

If the LIMS API is missing key information, this may require some temporary edits in the scripts  
In such cases, temporarily hard-code the missing fields directly in the relevant sections of the script.

---

### 4. AVITI vs. NextSeq

The GE team previously tested the **AVITI** sequencer.  
Because AVITI and NextSeq use different file naming conventions, both structures are already supported in the pipeline logic.

---

## Troubleshooting

### 1. Pipeline Did Not Kick Off

**Check the cron job log:**  
A timestamped log records each order’s detection and the actions taken.  
If timestamps are not recent, the issue is likely with the cron job.

If multiple flowcells exist and only one should be analyzed, you can run the DeepCrisp main script manually:

```bash
ml deepcrisp

mkdir -p $DEEPCRISP_RESULTS_DIR/{ORDER_ID}_{flowcell_id}/Data
python $DEEPCRISP_TOOLS_DIR/deep_crisp_V2.0.py \
  -f <flowcell_id> \
  -s <submission_sheet_path> \
  -o <{result_dir}/{name}_{flowcell_id}/Data> \
  -d <fastq_dir_path>
```

---

### 2. Verify Output and Logs

- Confirm that output directories were created  
- Check that the SLURM script exists  
- If the job failed, look for the log file:

  ```
  *deepcrisp*.log
  ```

  Located in the `Data` folder — this file contains **stderr** output and debugging details.

---

Doc written by Huzaifa Hassan <br/>
Date: 11/5/2025