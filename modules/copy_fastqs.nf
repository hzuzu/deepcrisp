#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
 * COPY_FASTQS
 * -----------
 * Copies all *.fastq.gz files from a MiSeq instrument run directory
 * to the analysis destination (nanalysis_path).
 *
 * The source path uses a glob for the BCLConvert output subdirectory:
 *   {fcpath}/Analysis/<run_id>/Data/BCLConvert/fastq/
 *
 * Emits nanalysis_path as a value once the copy is complete, so downstream
 * processes can depend on this output as a completion signal.
 *
 * Input:
 *   fcpath         - MiSeq instrument run directory path
 *   nanalysis_path - Destination directory for copied FASTQs
 *
 * Output:
 *   done  - emits nanalysis_path string once copy completes
 */

process COPY_FASTQS {

    label 'low_cpu'

    input:
    val fcpath
    val nanalysis_path

    output:
    val nanalysis_path, emit: done

    script:
    """
    mkdir -p '${nanalysis_path}'

    # Resolve the BCLConvert fastq directory (handles Analysis/<id>/... glob)
    fastq_src=\$(find '${fcpath}/Analysis' -type d -name 'fastq' -path '*/BCLConvert/*' 2>/dev/null | head -1)

    if [[ -z "\$fastq_src" ]]; then
        echo "ERROR: Could not find BCLConvert fastq directory under ${fcpath}/Analysis/"
        exit 1
    fi

    n=\$(ls "\$fastq_src"/*.fastq.gz 2>/dev/null | wc -l)
    if [[ \$n -eq 0 ]]; then
        echo "ERROR: No .fastq.gz files found in \$fastq_src"
        exit 1
    fi

    echo "Copying \$n fastq.gz files: \$fastq_src → ${nanalysis_path}"
    cp "\$fastq_src"/*.fastq.gz '${nanalysis_path}/'
    echo "Copy complete: \$(ls '${nanalysis_path}'/*.fastq.gz | wc -l) files in destination"
    """
}
