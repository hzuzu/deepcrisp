# DeepCrisp Analysis Pipeline (v3.0.0)

![Version](https://img.shields.io/badge/version-3.0.0-blue)
![Nextflow](https://img.shields.io/badge/nextflow-25.04.2-brightgreen)
![Python](https://img.shields.io/badge/python-3.12-blue)
![HPC](https://img.shields.io/badge/HPC-SLURM-orange)
![Platform](https://img.shields.io/badge/platform-linux-lightgrey)

Nextflow DSL2 pipeline for CRISPR amplicon (targeted deep) sequencing. Given amplicon reads from genome-editing experiments, it merges and trims read pairs, aligns them to each reference amplicon, collapses identical sequences, builds multiple-sequence-alignment visualizations of the top editing outcomes, and optionally quantifies indels with CRISpy. It can also run unattended: an hourly checker finds new MiSeq runs, looks them up in LIMS, copies the FASTQs and launches the analysis.

v3 is a Nextflow port of the v2 Python pipeline, which is kept in [`legacy/v2-python/`](legacy/v2-python/) (tag `v2.0`).

> **Note:** DeepCrisp is an internal pipeline of the Stowers Institute for Medical Research. This repository is a cleaned-up copy: institute-specific paths, servers, credentials and contacts have been removed or turned into settings. Running it elsewhere will need some modification (for example the LIMS integration, file and folder layout, and HPC setup). For help adapting it, contact the author by [opening an issue](https://github.com/hzuzu/deepcrisp/issues).

![DeepCrisp workflow](docs/workflow.png)

---

## Table of Contents

1. [Requirements](#requirements)
2. [Configuration](#configuration)
3. [Usage](#usage)
4. [Parameters](#parameters)
5. [Inputs](#inputs)
6. [Architecture](#architecture)
7. [Project Structure](#project-structure)
8. [Outputs](#outputs)
9. [Credits](#credits)
10. [License](#license)

---

## Requirements

- Nextflow ≥ 25.04
- SLURM cluster (the `local` and `test` profiles run without one)
- Tools: flash, cutadapt, bowtie2, samtools, seqtk, fastx_toolkit, clustalo, mview. By default the alignment and visualization steps load them from an environment module (`--module_name`, default `deepcrisp/1.0`).
- Python 3 with pandas and requests. Point `--conda_env` at a conda environment, or have them on `PATH`.

---

## Configuration

Nothing site-specific is hard-coded. Set what you need on the command line, in a custom config (`-c site.config`), or in the environment.

**LIMS (optional).** Only needed when the pipeline should look up the FASTQ folder, submission sheet or machine type for you:

```bash
export LIMS_URL="https://lims.example.org/api/ngs"   # base URL of the NGS REST API
export LIMS_API_TOKEN="..."                          # never commit this
# export LIMS_TOKEN_HEADER="x-zan-apitoken"          # header name, if different
```

If you pass `--fastq_dir`, `--submission_sheet` and `--machine` with `--run_copy false`, LIMS is never contacted.

**Example `site.config`:**

```groovy
params {
    results_root                = "/data/deepcrisp/results"
    submission_sheet_search_dir = "/data/deepcrisp/submissions"
    crispy_reference_sheet      = "/data/deepcrisp/crispy_reference_sheet.csv"
    miseq_root                  = "/instruments/miseq"
    conda_env                   = "/opt/conda/envs/deepcrisp"
    notify_email                = "you@example.org"
}
```

---

## Usage

Only `--order_id` (the sequencing order ID) and `--flowcell` are required.

```bash
# FASTQs already on disk, no LIMS
nextflow run main.nf -c site.config \
  --order_id         ORDER-XXXX \
  --flowcell         SCXXXXXXX \
  --run_copy         false \
  --fastq_dir        /path/to/fastqs \
  --submission_sheet /path/to/DeepSeqSubmission_ORDER-XXXX.csv \
  --machine          MiSeq

# New MiSeq run: copy FASTQs, then analyze (LIMS resolves the rest)
nextflow run main.nf -c site.config --order_id ORDER-XXXX --flowcell SCXXXXXXX

# Resume a failed run
nextflow run main.nf -c site.config -resume [original params]
```

See [HOW_TO_RUN.md](HOW_TO_RUN.md) for every run mode, common issues and troubleshooting.

---

## Parameters

| Parameter | Default | Description |
|---|---|---|
| `--order_id` | **required** | Sequencing order ID |
| `--flowcell` | **required** | Flowcell ID |
| `--run_copy` | `true` | Copy FASTQs from the instrument before analysis |
| `--fcpath` | auto | Instrument run folder; searched for under `--miseq_root` |
| `--miseq_root` | — | Instrument output folder (needed only to auto-find `--fcpath`) |
| `--nanalysis_path` | from LIMS | FASTQ copy destination |
| `--fastq_dir` | from LIMS | FASTQ folder (analysis-only mode) |
| `--submission_sheet` | auto | Submission CSV; searched for in `--submission_sheet_search_dir` |
| `--submission_sheet_search_dir` | — | Folder holding `DeepSeqSubmission_*{order_id}*.csv` files |
| `--machine` | from LIMS | `MiSeq` \| `NextSeq_2000` \| `AVITI` |
| `--results_root` | `./results` | Parent folder for per-run outputs |
| `--output_dir` | `{results_root}/{order_id}_{flowcell}/Data` | Output folder for this run |
| `--run_crispy` | `true` | Run CRISpy indel analysis |
| `--crispy_reference_sheet` | — | CRISpy guide/amplicon definitions; CRISpy is skipped when unset |
| `--module_name` | `deepcrisp/1.0` | Environment module for the alignment/MSA tools |
| `--conda_env` | — | Conda environment for the Python steps |
| `--account` | — | SLURM account |
| `--notify_email` | — | Addresses for start/finish emails |
| `--nf_log_dir` | — | Folder to archive `.nextflow.log` after each run |
| `--orders_done_file` | — | File that records each finished order |
| `--report_link_prefix` | — | URL prefix for file links in the HTML report (default: relative links) |

---

## Inputs

**Submission sheet** (CSV), one row per amplicon. Required columns: `Well`, `Sample_Name`, `ref_seq` (plus `ID` for CRISpy). Each (`Well`, `Sample_Name`) pair must be unique.

**FASTQs**, paired-end, named by well. `MiSeq` / `NextSeq_2000` use `_R1_001.fastq[.gz]`; `AVITI` uses `_R1.fastq[.gz]`.

---

## Architecture

- **`main.nf`** validates inputs, resolves `--fcpath`, sends optional notification emails and calls the `DEEP_CRISP` workflow.
- **`LIMS_RESOLVE`** runs on the local executor (a few fast HTTP calls) and writes `{flowcell, machine, fastq_dir, submission_sheet}` as JSON. Values you pass yourself are used as-is.
- **Two paths.** With `--run_copy true`, `COPY_FASTQS` must finish before analysis starts. With `--run_copy false`, FASTQs are read in place.
- **Channel design.** `BOWTIE_ALIGN` and `EXTRACT_MAPPED_READS` use `.combine(by: …)` rather than `.join()`, so one index or merged FASTQ fans out to every amplicon in a well. A `.join()` would silently drop all but the first. The FASTQ channel is filtered to the wells in the submission sheet before processing.
- **`scripts/checker.py`** is the unattended trigger. Hourly, it looks for `Analysis/N/CopyComplete.txt` (written after BCLConvert finishes, not the earlier root-level file), asks LIMS for the order type, and launches the pipeline for "Targeted Deep Seq" orders. Flowcells already in its log are skipped. All of its settings come from environment variables (see the script header).

---

## Project Structure

```
.
├── main.nf                        # Entry point: validation, email, channel setup
├── nextflow.config                # Params, SLURM executor, resource labels, profiles
├── workflows/
│   └── deep_crisp.nf              # Main workflow (14 stages)
├── modules/                       # One process per .nf file
├── bin/                           # Python helpers (on the Nextflow PATH)
│   ├── lims_resolver.py           # LIMS API → resolved JSON
│   ├── lims_.py                   # LIMS HTTP helpers (reads LIMS_URL / LIMS_API_TOKEN)
│   ├── find_fastq_files.py        # Machine-aware FASTQ discovery
│   ├── parse_submission_sheet.py  # Submission CSV → amplicon rows
│   ├── merge_summaries.py         # FLASH / Bowtie2 / read-count logs → merged CSV
│   ├── generate_report.py         # HTML summary report
│   ├── crispy_sheet.py            # CRISpy samplesheet builder
│   └── CRISpy.modified_parallel_HH.py  # CRISpy indel analysis (adapted, see Credits)
├── assets/deep_crisp.txt          # mview colour map
├── scripts/checker.py             # Hourly cron trigger
└── docs/                          # Workflow diagram and the script that draws it
```

---

## Outputs

Written to `{results_root}/{order_id}_{flowcell}/Data/`:

| Output | Path |
|---|---|
| Merged summary | `{flowcell}_deep_crisp.Merged_summary.csv` |
| HTML report | `{flowcell}_deep_crisp_report.html` |
| Combined tool log | `{flowcell}_deep_crisp.log` |
| Alignment views | `top_10_Visualization/` |
| CRISpy results | `crispy_results/` |
| Mapped reads | `fastq/` |
| Nextflow reports | `working_temp/execution_reports/` |

---

## Credits

Written and maintained by Huzaifa Hassan. Thanks to Madelaine for ideas that shaped the v2 Python pipeline.

`bin/CRISpy.modified_parallel_HH.py` is adapted from [CRIS.py](https://github.com/patrickc01/CRIS.py) (Connelly & Pruett-Miller, *Sci Rep* 2019), via a parallel version by Ning.

---

## License

Copyright (C) 2019–2026 Huzaifa Hassan.

DeepCrisp is free software released under the [GNU General Public License v3.0](LICENSE). CRIS.py, which `bin/CRISpy.modified_parallel_HH.py` is adapted from, is also GPL-3.0.
