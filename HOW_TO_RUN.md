# DeepCrisp Pipeline v3.0.0

Comprehensive documentation for the **DeepCrisp v3** Nextflow pipeline, which automates analysis of targeted deep-sequencing (CRISPR amplicon) projects.

---

## Table of Contents

1. [Overview](#overview)
2. [Pipeline Scripts](#pipeline-scripts)
3. [Pipeline Architecture](#pipeline-architecture)
4. [Running the Pipeline](#running-the-pipeline)
   - [Automatic Runs](#automatic-runs)
   - [Manual Run — New MiSeq Run](#manual-run--new-miseq-run-copy-fastqs--analyze)
   - [Manual Run — Analysis Only](#manual-run--analysis-only-fastqs-already-copied)
   - [Manual Run — LIMS Down](#manual-run--lims-down-copy-fastqs--analyze-no-lims)
   - [Resuming a Failed Run](#resuming-a-failed-run)
   - [Skipping CRISpy](#skipping-crispy)
5. [Common Issues](#common-issues)
   - [1. Human Errors in the Sample Sheet](#1-human-errors-in-the-sample-sheet)
   - [2. FASTQs Not Yet Copied](#2-fastqs-not-yet-copied)
   - [3. LIMS Down or Returning Errors](#3-lims-down-or-returning-errors)
   - [4. Duplicate Sample_Name in Submission Sheet](#4-duplicate-sample_name-in-submission-sheet)
   - [5. AVITI vs. MiSeq File Naming](#5-aviti-vs-miseq-file-naming)
6. [Troubleshooting](#troubleshooting)
   - [1. Pipeline Did Not Kick Off](#1-pipeline-did-not-kick-off)
   - [2. Pipeline Failed — Check Logs](#2-pipeline-failed--check-logs)
   - [3. Flowcell Already in Log but Needs Rerun](#3-flowcell-already-in-log-but-needs-rerun)
   - [4. Verify Output](#4-verify-output)

---

## Overview

The **DeepCrisp v3** pipeline is a Nextflow DSL2 rewrite of the original Python pipeline. It:

1. Copies FASTQs from the MiSeq instrument to the analysis directory
2. Resolves the submission sheet and machine type from LIMS
3. Aligns amplicon reads, collapses and visualizes editing outcomes
4. Optionally runs CRISpy indel quantification

The pipeline assumes **one flowcell per order**. It is triggered automatically by an hourly cron job and skips any flowcell already present in the checker log.

---

## Pipeline Scripts

Every site-specific location is a setting; nothing is hard-coded. The placeholders used below:

| Placeholder | Set with | Meaning |
|---|---|---|
| `/path/to/deepcrisp` | — | where you cloned this repository |
| `<results_root>` | `--results_root` | parent folder for per-run outputs (default `./results`) |
| `<submission_dir>` | `--submission_sheet_search_dir` | folder searched for `DeepSeqSubmission_*{order_id}*.csv` |
| `<miseq_root>` | `--miseq_root` / `DEEPCRISP_MISEQ_ROOT` | instrument output folder |
| `<analysis_root>` | LIMS / `--nanalysis_path` | where FASTQs are copied for analysis |
| `$DEEPCRISP_LOG_DIR` | environment | `checker.log`, `cron_logs/`, `work/` for automated runs |
| `<nf_log_dir>` | `--nf_log_dir` | archive of `.nextflow.log` files (optional) |
| `<orders_done_file>` | `--orders_done_file` | completion record (optional) |

LIMS access needs `LIMS_URL` and `LIMS_API_TOKEN` in the environment (see the README).

---

## Pipeline Architecture

A cron job (`scripts/checker.py`) runs every hour at `:26`. It scans `<miseq_root>` for new MiSeq runs (via `CopyComplete.txt`), queries LIMS for the order type, and launches the pipeline if the order type is "Targeted Deep Seq" and the flowcell has not been seen before.

Deduplication is based on the flowcell ID appearing in `checker.log` — if it's there, it's skipped.

### Workflow Stages

The Nextflow pipeline (`main.nf` → `workflows/deep_crisp.nf`):

1. Resolves submission sheet, machine type, and copy destination from LIMS (`LIMS_RESOLVE`)
2. Copies FASTQs from MiSeq instrument to analysis directory (`COPY_FASTQS`)
3. Parses submission sheet → one row per amplicon
4. Finds FASTQ pairs from the sequencing directory
5. Merges reads (`FLASH_MERGE`) and trims adapters (`CUTADAPT_TRIM`)
6. Builds Bowtie2 index per amplicon (`BUILD_BOWTIE_INDEX`)
7. Aligns reads (`BOWTIE_ALIGN`)
8. Extracts mapped reads (`EXTRACT_MAPPED_READS`)
9. Collapses reads (`COLLAPSE_READS`)
10. Combines collapsed reads with reference (`COMBINE_WITH_REFERENCE`)
11. Multiple sequence alignment + visualization (`CLUSTALO_ALIGN` → `MVIEW_VISUALIZATION`)
12. Generates merged summary CSV (`GENERATE_SUMMARY`)
13. Runs CRISpy indel analysis (`RUN_CRISPY_ANALYSIS`)
14. Generates HTML report (`GENERATE_REPORT`)

---

## Running the Pipeline

### Automatic Runs

The pipeline runs automatically — no manual intervention needed for new MiSeq runs. Monitor progress:

```bash
tail -f $DEEPCRISP_LOG_DIR/checker.log
```

---

### Manual Run — New MiSeq Run (copy FASTQs + analyze)

Use this when you need to trigger a run outside the cron schedule.

**What you need:**
- `ORDER-XXXX` — Order ID
- `SCXXXXXXX` — flowcell ID

`--fcpath`, `--nanalysis_path`, and `-w` are all auto-resolved. However, Nextflow writes `.nextflow/` and `.nextflow.log` to the **directory you run from** — always `cd` into a dedicated run directory first so these files are scoped per run and `-resume` works cleanly.

```bash
mkdir -p $DEEPCRISP_LOG_DIR/work/ORDER-XXXX_SCXXXXXXX
cd $DEEPCRISP_LOG_DIR/work/ORDER-XXXX_SCXXXXXXX

ml nextflow/25.04.2

nextflow run /path/to/deepcrisp/main.nf \
  --order_id ORDER-XXXX \
  --flowcell SCXXXXXXX
```

If auto-resolution fails or you want to override any of them:

```bash
mkdir -p $DEEPCRISP_LOG_DIR/work/ORDER-XXXX_SCXXXXXXX
cd $DEEPCRISP_LOG_DIR/work/ORDER-XXXX_SCXXXXXXX

ml nextflow/25.04.2

nextflow run /path/to/deepcrisp/main.nf \
  --order_id       ORDER-XXXX \
  --flowcell       SCXXXXXXX \
  --fcpath         <miseq_root>/YYYYMMDD_SHXXXXX_XXXX_ASCXXXXXXX-SC3 \
  --nanalysis_path <analysis_root>/<lab>/ORDER-XXXX/SCXXXXXXX
```

---

### Manual Run — Analysis Only (FASTQs already copied)

#### Option A — let LIMS resolve submission sheet and machine type

```bash
mkdir -p $DEEPCRISP_LOG_DIR/work/ORDER-XXXX_SCXXXXXXX
cd $DEEPCRISP_LOG_DIR/work/ORDER-XXXX_SCXXXXXXX

ml nextflow/25.04.2

nextflow run /path/to/deepcrisp/main.nf \
  --order_id  ORDER-XXXX \
  --flowcell  SCXXXXXXX \
  --run_copy  false \
  --fastq_dir <analysis_root>/<lab>/ORDER-XXXX/SCXXXXXXX
```

#### Option B — supply everything manually (no LIMS call)

```bash
mkdir -p $DEEPCRISP_LOG_DIR/work/ORDER-XXXX_SCXXXXXXX
cd $DEEPCRISP_LOG_DIR/work/ORDER-XXXX_SCXXXXXXX

ml nextflow/25.04.2

nextflow run /path/to/deepcrisp/main.nf \
  --order_id         ORDER-XXXX \
  --flowcell         SCXXXXXXX \
  --run_copy         false \
  --fastq_dir        <analysis_root>/<lab>/ORDER-XXXX/SCXXXXXXX \
  --submission_sheet <submission_dir>/DeepSeqSubmission_MM-DD-YYYY-ORDER-XXXX.csv \
  --machine          MiSeq
```

Accepted `--machine` values: `MiSeq` | `NextSeq_2000` | `AVITI`

---

### Manual Run — LIMS Down (copy FASTQs + analyze, no LIMS)

Use this when LIMS is returning errors (e.g. HTTP 500) but you still need to copy FASTQs and run analysis. Supply `--nanalysis_path` (copy destination) and `--submission_sheet` to bypass LIMS entirely.

```bash
mkdir -p $DEEPCRISP_LOG_DIR/work/ORDER-XXXX_SCXXXXXXX
cd $DEEPCRISP_LOG_DIR/work/ORDER-XXXX_SCXXXXXXX

ml nextflow/25.04.2

nextflow run /path/to/deepcrisp/main.nf \
  --order_id         ORDER-XXXX \
  --flowcell         SCXXXXXXX \
  --nanalysis_path   <analysis_root>/<lab>/ORDER-XXXX/SCXXXXXXX \
  --submission_sheet <submission_dir>/DeepSeqSubmission_MM-DD-YYYY-ORDER-XXXX.csv
```

- `--nanalysis_path` is the copy destination (normally resolved from LIMS). FASTQs are copied here and analysis reads from the same directory.
- `--machine` defaults to `NextSeq_2000` — only needed if the run is from an AVITI instrument.

---

### Resuming a Failed Run

`cd` into the original run directory so Nextflow finds the `.nextflow/` cache, then pass `-w` explicitly:

```bash
cd $DEEPCRISP_LOG_DIR/work/ORDER-XXXX_SCXXXXXXX

ml nextflow/25.04.2

nextflow run /path/to/deepcrisp/main.nf \
  -resume \
  -w $DEEPCRISP_LOG_DIR/work/ORDER-XXXX_SCXXXXXXX \
  --order_id ORDER-XXXX \
  --flowcell SCXXXXXXX \
  [... original parameters ...]
```

---

### Skipping CRISpy

```bash
nextflow run ... --run_crispy false
```

---

## Common Issues

### 1. Human Errors in the Sample Sheet

Correct the sample sheet and rerun manually using Option B above, supplying the corrected sheet via `--submission_sheet`.

---

### 2. FASTQs Not Yet Copied

If the cron job failed before copying FASTQs, run manually. LIMS will still resolve the copy destination automatically — only `--order_id` and `--flowcell` are required:

```bash
mkdir -p $DEEPCRISP_LOG_DIR/work/ORDER-XXXX_SCXXXXXXX
cd $DEEPCRISP_LOG_DIR/work/ORDER-XXXX_SCXXXXXXX

ml nextflow/25.04.2

nextflow run /path/to/deepcrisp/main.nf \
  --order_id ORDER-XXXX \
  --flowcell SCXXXXXXX
```

---

### 3. LIMS Down or Returning Errors

If LIMS returns HTTP 500 or is otherwise unreachable, the cron job logs the flowcell as seen and skips it permanently. Two steps needed:

**Step 1 — Remove the flowcell from the checker log so the cron can retry:**
```bash
# Check it's there
grep SCXXXXXXX $DEEPCRISP_LOG_DIR/checker.log

# Remove it (only if you plan to let cron retry — otherwise skip this)
sed -i '/SCXXXXXXX/d' $DEEPCRISP_LOG_DIR/checker.log
```

**Step 2 — Or just run manually** using the "LIMS Down" command above, bypassing LIMS entirely.

If LIMS is missing only the submission sheet or machine type (not fully down), supply them via `--submission_sheet` and `--machine` (Option B above).

---

### 4. Duplicate `Sample_Name` in Submission Sheet

If multiple rows share the same `Well`, `Sample_Name`, and `ID` but differ only in `ref_seq`, the pipeline will produce filename collisions in `GENERATE_SUMMARY` and fail. Each row must have a unique `Sample_Name`.

**Symptom:**
```
Process `DEEP_CRISP:GENERATE_SUMMARY` input file name collision
```

**Fix:** Ask the submitter to give each allele/reference a distinct `Sample_Name` (e.g. append `_allele1` / `_allele2`). Then rerun with the corrected sheet via `--submission_sheet`.

---

### 5. AVITI vs. MiSeq File Naming

AVITI uses `_R1.fastq[.gz]`; MiSeq and NextSeq_2000 use `_R1_001.fastq[.gz]`. Always pass `--machine` explicitly when running manually for AVITI runs.

---

## Troubleshooting

### 1. Pipeline Did Not Kick Off

Check the cron log for recent activity:

```bash
tail -20 $DEEPCRISP_LOG_DIR/checker.log
```

If the last timestamp is more than an hour old, the cron job may not be running. Check with:

```bash
crontab -l   # on the host that runs checker.py
```

---

### 2. Pipeline Failed — Check Logs

```bash
# Console output of the failed run
cat $DEEPCRISP_LOG_DIR/cron_logs/SCXXXXXXX_v3.nf.log

# Nextflow internal log
ls -t <nf_log_dir>/ | head -3
```

Then resume with `-resume` once the issue is fixed.

---

### 3. Flowcell Already in Log but Needs Rerun

The cron skips any flowcell already in `checker.log`. To force a rerun, trigger it manually (the manual run does not check the log).

---

### 4. Verify Output

```bash
ls <results_root>/ORDER-XXXX_SCXXXXXXX/Data/
cat <orders_done_file>
```

---

Doc written by Huzaifa Hassan
