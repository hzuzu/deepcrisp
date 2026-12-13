#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process BOWTIE_ALIGN {
    tag "${sample_name}"
    label 'medium_cpu'
    conda null

    publishDir "${params.output_dir}/working_temp/bowtie2/Align", mode: 'copy'

    input:
    tuple val(well), val(sample_name), path(index_files), path(r1_trimmed), path(r2_trimmed), val(ref_seq)

    output:
    tuple val(well), val(sample_name), path("${sample_name}.bam"), emit: bam, optional: true
    tuple val(well), val(sample_name), path("${sample_name}.mapped.reads.txt"), emit: mapped_reads, optional: true
    path "${sample_name}.bowtie.log", emit: log

    script:
    ref_len = ref_seq.length()
    min_insert = ref_len - 100
    max_insert = ref_len + 100
    index_base = sample_name
    """
    ml bowtie2/2.5.1
    ml samtools/1.20

    # Check input files
    R1_LINES=\$(wc -l < ${r1_trimmed})
    R2_LINES=\$(wc -l < ${r2_trimmed})

    if [ "\$R1_LINES" -lt 4 ] || [ "\$R2_LINES" -lt 4 ]; then
        echo "[BOWTIE] No reads to align" > ${sample_name}.bowtie.log
        touch ${sample_name}.bam
        touch ${sample_name}.mapped.reads.txt
        exit 0
    fi

    bowtie2 -p ${task.cpus} -x ${index_base} -q --no-discordant --no-mixed \\
        --sam-no-qname-trunc --end-to-end -I ${min_insert} -X ${max_insert} \\
        -1 ${r1_trimmed} -2 ${r2_trimmed} \\
        2>${sample_name}.bowtie.log | samtools view -bS -o ${sample_name}.bam

    # Extract mapped read names, handling case where BAM has no aligned reads
    MAPPED_COUNT=\$(samtools view -F 4 -@ ${task.cpus} ${sample_name}.bam | wc -l)

    if [ \$MAPPED_COUNT -eq 0 ]; then
        echo "[BOWTIE] No aligned reads found" >> ${sample_name}.bowtie.log
        touch ${sample_name}.mapped.reads.txt
    else
        samtools view -F 4 -@ ${task.cpus} ${sample_name}.bam | \\
            cut -f1 | sed 's/ .*//' | sort | uniq > ${sample_name}.mapped.reads.txt
    fi
    """
}
