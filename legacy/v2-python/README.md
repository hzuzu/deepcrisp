
# DeepCrisp: A pipeline for demultiplexing pooled amplicons modified by the CRISPR-Cas system.
This is a pipeline for analyzing Deep sequenced Crispr data.
It was built for a genome-engineering service, for CRISPR amplicon data sequenced on Illumina NextSeq 2000, MiSeq i100 or Element AVITI.

It also includes [CRIS.py](https://github.com/patrickc01/CRIS.py), adapted for parallel use by Ning and later by Huzaifa Hassan.

> **Note:** DeepCrisp is an internal pipeline of the Stowers Institute for Medical Research. This repository is a cleaned-up copy: institute-specific paths, servers, credentials and contacts have been removed or turned into settings. Running it elsewhere will need some modification (for example the LIMS integration, file and folder layout, and HPC setup). For help adapting it, contact the author by [opening an issue](https://github.com/hzuzu/deepcrisp/issues).

v2 is kept here for reference; v3 (Nextflow) replaces it. Site settings (paths, LIMS address and token, SLURM options) are read from environment variables; see `config.py`.

## Getting started
This pipeline was developed using python 2.7 and has been updated to run on python 3.7
You will need:
1. Python packages mentioned below.
2. NGS tools mentioned below.


## Dependencies:
### Python packages:
* subprocess
* os
* shutil
* pandas
* argparse

### NGS Tools
* FASTX-Toolkit
* Bowtie 2
* Cutadapt
* SAMtools
* BamTools 
* seqtk
* Clustal Omega
* MView


On an HPC system these can be wrapped into an environment module, e.g. `deepcrisp/1.0`:

```bash
ml deepcrisp/1.0
```

## Usage

**To run it in interactive mode**

``` bash
python deep_crisp_V2.0.py -f <flowcell_id> -s <submission_sheet> -o <output_directory> -n <num_proc>

Script to analyze Targeted Deep-Seq data

Required arguments:
  -f , --flowcell       LIMS flow Cell ID
  -s , --submission_sheet
                        Path of Deep seq submission sheet in csv format
  -o , --output_dir     Path to the output results directory

Optional Arguments:
  -h, --help            show this help message and exit
  -n NUM_PROC, --num_proc NUM_PROC
                        Number of processors to use (default: 40)
  -d FASTQ_DIR, --fastq_dir FASTQ_DIR
                        path to fastq directory
  -t , --machine        machine type [NextSeq_2000 or AVITI]

Example usage: python deep_crisp_V2.0.py  -f AAFHN7FM5 -s deep_seq.csv -o results/ -n 20

```

**To run it in HPC cluster**


```bash
python run_deepcrisp.py --help
usage:
 python run_deepcrisp.py -m <order ID> -s <submission sheet> -o <output directory>

Trigger script to run deepcrisp on a SLURM cluster

Required arguments:
  -m ORDER_ID, --order_id ORDER_ID
                        LIMS order ID

Optional Arguments:
  -h, --help            show this help message and exit
  -s SUBMISSION_SHEET, --submission_sheet SUBMISSION_SHEET
                        Path of Deep seq submission sheet in csv format
  -o OUTPUT_DIR, --output_dir OUTPUT_DIR
                        Path to the output results directory
  -d FASTQ_DIR, --fastq_dir FASTQ_DIR
                        path to fastq directory
  -t , --machine        machine type [NextSeq or AVITI]

```


## Results
The analysis results will be in user specified output directory or 'results_DeepCrisp' folder. <br />
The files are named based on the column 'Sample Name' in the DeepSeqSubmission.csv submission sheet.<br /> <br />

Files:
* Alignment_summary.csv : A summary of Alignments of each amplicion to the well's fastq file

Folders in output directory:<br />
* fastqfiles -> Fastq files of reads aligned to amplicons.
* flash -> Results of Flash (Merging pared reads).
* top_10Sequences -> The top 10 most abundant sequences based on the number of occurrence in the sample. The reference amplicon sequence has been included for visualization purpose.
* MSA_ClustalO -> Results of Clustal Omega (Multiple sequence Alignment tool) from the top 10 sequences in each sample.
* MSA_Visualization -> Results of Mview (Multiple sequencing alignment visualization tools) from Clustal Omega


### Updates
* 03/19/2025
  * inlcuded miseq i100 as a machine type
* 03/01/2024:
  * Added a check to pick only project type 'Targeted Deep Sequencing.' from lims. 
  * The merging of paired reads to single read now considers only innies. The outies are ignored.
  * •	To align the 20bp trimmed reads to amplicons, the minimum distance threshold between the aligned pairs has been set to (reference amplicon length -100bp) and the maximum distance threshold has been increased to (reference amplicon length +100bp) from the bowtie2's default 500 bp setting.
  * Additional summary files have been added to the output directory:
    * PairMerge.flash_summary.csv : The summary of Flash (Merging paired reads).
    * Alignment.bowtie2_summary.csv : The alignment statistics of 20bp trimmed reads to reference amplicons.
    * fastq.readCounts_summary.csv : The summary of reads counts returned in fastq format at the end for each amplicon.
    * <flowcell_id>_deep_crisp.Merged_summary.csv : The merged summary of all the above mentioned files. 

* 02/19/2024:
  * The pipeline now automatically picks the machine type to parse the machine specific fastq files.
  * -t, --machine optional argument has been added to override the machine type. 

* 07/30/2025
  * Sample sheet input was changed to take columns by name instead of column order/number.
  * Additional script to generated a CRISPY sample sheet to run assays present in deepcrisp sample sheet. 
  * Cris.py script was edited:
    * Multiple sequences per assay are now supported.
    * The script now takes a sample sheet as input to parse the assay names and sequences.
    * Named arguments for sample sheet, fastq directory and output directory were added.

  

## License

Copyright (C) 2019–2026 Huzaifa Hassan. Released under the [GNU General Public License v3.0](LICENSE). CRIS.py, which `CRISpy.modified_parallel_HH.py` is adapted from, is also GPL-3.0.
