#!/usr/bin/env nextflow

nextflow.enable.dsl=2

// Import modules
include { PARSE_SUBMISSION_SHEET }      from '../modules/parse_submission_sheet'
include { FIND_FASTQ_FILES }            from '../modules/find_fastq_files'
include { FLASH_MERGE }                 from '../modules/flash_merge'
include { CUTADAPT_TRIM }               from '../modules/cutadapt_trim'
include { BUILD_BOWTIE_INDEX }          from '../modules/build_bowtie_index'
include { BOWTIE_ALIGN }                from '../modules/bowtie_align'
include { EXTRACT_MAPPED_READS }        from '../modules/extract_mapped_reads'
include { COLLAPSE_READS }              from '../modules/collapse_reads'
include { COMBINE_WITH_REFERENCE }      from '../modules/combine_with_reference'
include { CLUSTALO_ALIGN }              from '../modules/clustalo_align'
include { MVIEW_VISUALIZATION }         from '../modules/mview_visualization'
include { GENERATE_SUMMARY }            from '../modules/generate_summary'
include { GENERATE_CRISPY_SAMPLESHEET } from '../modules/generate_crispy_samplesheet'
include { RUN_CRISPY_ANALYSIS }         from '../modules/run_crispy_analysis'
include { COLLECT_LOGS }                from '../modules/collect_logs'
include { GENERATE_REPORT }            from '../modules/generate_report'

/*
 * DEEP_CRISP workflow
 * -------------------
 * Accepts four channel inputs so that parameter values can be supplied either
 * directly from the command line (as Channel.value wrappers) or dynamically
 * from the LIMS_RESOLVE process output.
 *
 * take:
 *   flowcell_ch         - val channel carrying the flowcell ID string
 *   fastq_dir_ch        - val channel carrying the FASTQ directory path string
 *   machine_ch          - val channel carrying the machine type string
 *   submission_sheet_ch - path channel carrying the submission sheet file
 */
workflow DEEP_CRISP {

    take:
    flowcell_ch
    fastq_dir_ch
    machine_ch
    submission_sheet_ch

    main:

    // ============================================================
    // Stage 1: Parse Input Data
    // ============================================================

    // Parse submission sheet → one row per amplicon
    PARSE_SUBMISSION_SHEET(submission_sheet_ch)
    amplicons_ch = PARSE_SUBMISSION_SHEET.out
        .splitCsv(header: true)
        .map { row ->
            tuple(
                row.Well,
                row.Sample_Name,
                row.ref_seq
            )
        }

    // Discover FASTQ file pairs from the sequencer output directory
    FIND_FASTQ_FILES(fastq_dir_ch, machine_ch)
    all_fastq_ch = FIND_FASTQ_FILES.out
        .splitCsv(header: true)
        .map { row -> tuple(row.Well, file(row.R1), file(row.R2)) }

    // ============================================================
    // CRITICAL: Filter FASTQ to only wells present in submission sheet
    // ============================================================

    // Join FASTQ with amplicons on Well ID.
    // .unique() deduplicates (well, true) so multi-amplicon wells do not
    // produce duplicate FASTQ entries in the downstream channel.
    fastq_ch = all_fastq_ch
        .join(amplicons_ch.map { well, name, ref -> tuple(well, true) }.unique())
        .map { well, r1, r2, _ -> tuple(well, r1, r2) }


    // ============================================================
    // Stage 2: Read Processing (runs in parallel per well)
    // ============================================================

    FLASH_MERGE(fastq_ch)
    CUTADAPT_TRIM(fastq_ch)

    // ============================================================
    // Stage 3: Build Bowtie2 Indices (one per amplicon)
    // ============================================================

    BUILD_BOWTIE_INDEX(amplicons_ch)

    // ============================================================
    // Stage 4: Alignment
    // ============================================================

    // Combine index files with trimmed reads on (well, sample_name).
    // The amplicons_ch join brings ref_seq into the tuple so BOWTIE_ALIGN
    // can compute insert-size bounds without a separate lookup.
    align_input = BUILD_BOWTIE_INDEX.out.index
        .combine(CUTADAPT_TRIM.out.trimmed, by: 0)
        .combine(amplicons_ch, by: [0, 1])

    BOWTIE_ALIGN(align_input)

    // ============================================================
    // Stage 5: Extract Mapped Reads
    // ============================================================

    // .combine(by: 0) is intentional here (not .join()).
    // One merged FASTQ per well must fan out to ALL amplicons in that well.
    // .join() is 1-to-1 and would silently drop amplicons beyond the first.
    // .combine(by: 0) keeps the merged FASTQ alive to pair with every
    // matching amplicon sharing the same well key.
    extract_input = BOWTIE_ALIGN.out.mapped_reads
        .combine(FLASH_MERGE.out.merged, by: 0)
        .map { well, sample, mapped, merged -> tuple(well, sample, merged, mapped) }

    EXTRACT_MAPPED_READS(extract_input)

    // ============================================================
    // Stage 6: Collapse Reads
    // ============================================================

    COLLAPSE_READS(EXTRACT_MAPPED_READS.out.extracted)

    // ============================================================
    // Stage 7: Combine Collapsed Reads with Reference Sequence
    // ============================================================

    // Re-key on sample_name to join with ref_fasta (keyed by sample_name),
    // then restore well as first tuple element for downstream consistency.
    combine_input = COLLAPSE_READS.out.collapsed
        .map { well, sample, collapsed -> tuple(sample, well, collapsed) }
        .join(BUILD_BOWTIE_INDEX.out.ref_fasta, by: 0)
        .map { sample, well, collapsed, ref -> tuple(well, sample, collapsed, ref) }

    COMBINE_WITH_REFERENCE(combine_input)

    // ============================================================
    // Stage 8: Multiple Sequence Alignment + Visualization
    // ============================================================

    CLUSTALO_ALIGN(COMBINE_WITH_REFERENCE.out.combined)
    // Channel.fromPath(f).first() — creates a value channel (broadcasts to all
    // tasks) while still staging the file into each task's work directory.
    // Channel.fromPath(f) alone is a queue channel — consumed by exactly one
    // task, leaving all others without the colorfile.
    // Channel.value(file(f)) passes it as a val — not staged on compute nodes.
    MVIEW_VISUALIZATION(
        CLUSTALO_ALIGN.out.aligned,
        Channel.fromPath(params.mview_colorfile).first()
    )

    // ============================================================
    // Stage 9: Generate Summary CSVs
    // ============================================================

    GENERATE_SUMMARY(
        FLASH_MERGE.out.log.collect(),
        BOWTIE_ALIGN.out.log.collect(),
        EXTRACT_MAPPED_READS.out.extracted.map { it[2] }.collect(),
        flowcell_ch
    )

    // ============================================================
    // Stage 10: CRISpy Analysis
    // Skipped when --run_crispy false is passed.
    // Also skipped automatically when crispy_reference_sheet.csv
    // is absent (empty samplesheet triggers the when: guard).
    // ============================================================

    if (params.run_crispy) {
        GENERATE_CRISPY_SAMPLESHEET(
            submission_sheet_ch,
            flowcell_ch
        )

        RUN_CRISPY_ANALYSIS(
            GENERATE_CRISPY_SAMPLESHEET.out.crispy_sheet,
            EXTRACT_MAPPED_READS.out.extracted.map { it[2] }.collect()
        )
    }

    // ============================================================
    // Stage 11: Collect all per-process logs → one combined log file
    // ============================================================

    // cutadapt emits a list of files per task (R1 + R2 logs); flatten()
    // unpacks those lists so collect() receives individual file paths.
    COLLECT_LOGS(
        FLASH_MERGE.out.log.collect(),
        CUTADAPT_TRIM.out.logs.flatten().collect(),
        BOWTIE_ALIGN.out.log.collect(),
        CLUSTALO_ALIGN.out.log.collect(),
        MVIEW_VISUALIZATION.out.log.collect(),
        EXTRACT_MAPPED_READS.out.seqtk_log.collect(),
        flowcell_ch
    )

    // ============================================================
    // Stage 12: HTML Summary Report
    // Runs after COLLECT_LOGS (covers most stages) and after
    // CRISpy (if enabled) so all published files are in place.
    // ============================================================

    // Fail loudly if merge_summaries.py produced no Merged_summary CSV instead
    // of silently passing an empty channel to GENERATE_REPORT.
    merged_csv_ch = GENERATE_SUMMARY.out
        .flatten()
        .filter { it.name.contains('Merged_summary') }
        .ifEmpty { error "GENERATE_SUMMARY produced no Merged_summary CSV — check merge_summaries.py output and that at least one data source (bowtie/flash/fastq) parsed successfully" }

    if (params.run_crispy) {
        crispy_signal_ch = RUN_CRISPY_ANALYSIS.out.results
            .collect()
            .map { 'done' }
            .ifEmpty('done')
    } else {
        crispy_signal_ch = Channel.value('skipped')
    }

    GENERATE_REPORT(
        merged_csv_ch,
        COLLECT_LOGS.out.combined_log,
        flowcell_ch,
        machine_ch,
        crispy_signal_ch
    )
}
