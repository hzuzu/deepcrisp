#!/usr/bin/env nextflow

nextflow.enable.dsl=2

include { COPY_FASTQS  } from './modules/copy_fastqs'
include { LIMS_RESOLVE } from './modules/lims_resolve'
include { DEEP_CRISP   } from './workflows/deep_crisp'

// ──────────────────────────────────────────────────────────────────────────────
def pipelineMeta = [
    flowcell : params.flowcell,
    order_id : params.order_id
]

// ──────────────────────────────────────────────────────────────────────────────
def helpMessage() {
    log.info"""
    ╔═══════════════════════════════════════════════════════════════════════╗
    ║              DeepCrisp Analysis Pipeline  (v3.0.0)                    ║
    ║                       Genome Engineering                              ║
    ╚═══════════════════════════════════════════════════════════════════════╝

    Usage:
      nextflow run main.nf --order_id ORDER-XXXX --flowcell <ID> [options]

    ── Required ────────────────────────────────────────────────────────────
      --order_id              Order ID (e.g. ORDER-1234)
      --flowcell              Flowcell ID    (e.g. SC2177408)

    ── FASTQ copy from the MiSeq instrument ────────────────────────────────
      --run_copy              Copy FASTQs before analysis (default: true)
                              Pass --run_copy false to skip
      --fcpath                MiSeq instrument run path (auto-discovered if omitted)
                              Searched under --miseq_root by flowcell ID
                              e.g. <miseq_root>/20260226_SH00390_0053_ASC2177408-SC3
      --miseq_root            Instrument output directory to search for --fcpath
      --nanalysis_path        Copy destination (resolved from LIMS when omitted)
                              e.g. <analysis_root>/<lab>/<order_id>/<flowcell>

    ── Optional (resolved from LIMS when omitted) ──────────────────────────
      --submission_sheet      Submission sheet CSV    (auto-discovered if omitted)
      --fastq_dir             FASTQ directory path    (= nanalysis_path when run_copy true)
      --machine               Machine type            (looked up from LIMS if omitted)
                              Accepted values: NextSeq_2000 | AVITI | MiSeq

    ── Optional ────────────────────────────────────────────────────────────
      --output_dir            Output directory        (default: <results_root>/{order_id}_{flowcell}/Data)
      --results_root          Parent folder for per-run outputs (default: ./results)
      --module_name           HPC module to load      (default: deepcrisp/1.0)
      --account               SLURM account name
      --run_crispy            Run CRISpy indel analysis (default: true)
                              Pass --run_crispy false to skip

    ── LIMS / automation ───────────────────────────────────────────────────
      --submission_sheet_search_dir
                              Directory searched for submission sheets
      --orders_done_file      Path to the completion-tracking file (optional)
      --nf_log_dir            Folder to archive .nextflow.log after each run (optional)
      --notify_email          Comma-separated addresses for start/finish emails (optional)

    ── Other ───────────────────────────────────────────────────────────────
      --help                  Show this help message and exit
    """.stripIndent()
}

// ──────────────────────────────────────────────────────────────────────────────
if (params.help) {
    helpMessage()
    exit 0
}

// ──────────────────────────────────────────────────────────────────────────────
// Validation
// ──────────────────────────────────────────────────────────────────────────────
if (!params.order_id) {
    log.error "ERROR: --order_id is required"
    helpMessage(); exit 1
}
if (!params.flowcell) {
    log.error "ERROR: --flowcell is required"
    helpMessage(); exit 1
}

// ──────────────────────────────────────────────────────────────────────────────
// Derive output directory as a script-level variable so workflow.onComplete
// can capture it via Groovy closure scope (params.output_dir is unreliable
// in onComplete — it may be null even after assignment).
// ──────────────────────────────────────────────────────────────────────────────
def outputDir = params.output_dir ?: "${params.results_root}/${params.order_id}_${params.flowcell}/Data"
params.output_dir = outputDir   // also set params so publishDir in modules picks it up

// ──────────────────────────────────────────────────────────────────────────────
// Resolve fcpath from filesystem if not provided
// Searches params.miseq_root for a directory containing the flowcell ID.
// ──────────────────────────────────────────────────────────────────────────────
def fcpathResolved = params.fcpath ?: null
if (params.run_copy && !params.fcpath) {
    if (!params.miseq_root) {
        error "Cannot resolve fcpath: pass --fcpath, or --miseq_root to search for it (or --run_copy false)"
    }
    def miseqRoot  = file(params.miseq_root)
    def candidates = miseqRoot.listFiles()?.findAll { it.isDirectory() && it.name.contains(params.flowcell) }
    if (!candidates) {
        error "Cannot resolve fcpath: no directory containing '${params.flowcell}' found in ${params.miseq_root}"
    }
    fcpathResolved = candidates[0].toString()
    log.info "fcpath auto-resolved: ${fcpathResolved}"
}

// ──────────────────────────────────────────────────────────────────────────────
// Banner
// ──────────────────────────────────────────────────────────────────────────────
log.info ""
log.info "╔═══════════════════════════════════════════════════════════════════════╗"
log.info "║              DeepCrisp Analysis Pipeline  (v3.0.0)                    ║"
log.info "╚═══════════════════════════════════════════════════════════════════════╝"
log.info "Order ID          : ${params.order_id}"
log.info "Flowcell ID       : ${params.flowcell}"
log.info "FASTQ copy        : ${params.run_copy ? 'ENABLED' : 'DISABLED (--run_copy false)'}"
if (params.run_copy) {
    log.info "  MiSeq fcpath    : ${fcpathResolved ?: "(will auto-resolve from ${params.miseq_root})"}"
    log.info "  Copy dest       : ${params.nanalysis_path ?: '(will resolve from LIMS)'}"
}
log.info "Submission sheet  : ${params.submission_sheet ?: '(will auto-discover)'}"
log.info "Machine type      : ${params.machine ?: '(will resolve from LIMS)'}"
log.info "Output directory  : ${outputDir}"
log.info "Module            : ${params.module_name}"
if (params.account) log.info "SLURM account     : ${params.account}"
log.info "CRISpy analysis   : ${params.run_crispy ? 'ENABLED' : 'DISABLED (--run_crispy false)'}"
log.info "═══════════════════════════════════════════════════════════════════════"
log.info ""

// ──────────────────────────────────────────────────────────────────────────────
// Main workflow
// ──────────────────────────────────────────────────────────────────────────────
workflow {

    // ── Start email ───────────────────────────────────────────────────────────
    if (params.notify_email) { try {
        sendMail(
            to:      params.notify_email,
            subject: "STARTED: DeepCrisp Pipeline — ${params.order_id} / ${params.flowcell}",
            body:    """
DeepCrisp Pipeline STARTED
══════════════════════════════════════════════════════════════════════
Order ID         : ${params.order_id}
Flowcell         : ${params.flowcell}
FASTQ copy       : ${params.run_copy ? 'YES — ' + fcpathResolved : 'NO'}
Output directory : ${outputDir}
Started at       : ${new Date()}
══════════════════════════════════════════════════════════════════════
"""
        )
    } catch (Exception e) {
        log.warn "Start email skipped — no mail server configured: ${e.message}"
    } }

    flowcell_ch = Channel.value(params.flowcell)

    if (params.run_copy) {
        // ── FASTQ-copy path ────────────────────────────────────────────────────────
        // LIMS_RESOLVE runs first (executor='local', fast HTTP call) to resolve
        // nanalysis_path when --nanalysis_path is not supplied. If it is supplied,
        // it is passed as --fastq_dir and LIMS skips that lookup. COPY_FASTQS then
        // uses the resolved path, and DEEP_CRISP waits for copy to complete.

        LIMS_RESOLVE(
            params.order_id,
            params.flowcell,
            params.machine          ?: '',
            params.nanalysis_path   ?: '',   // passed as --fastq_dir; empty → LIMS resolves it
            params.submission_sheet ?: ''
        )

        resolved_ch = LIMS_RESOLVE.out.json
            .map { f -> new groovy.json.JsonSlurper().parse(f) }

        COPY_FASTQS(
            Channel.value(fcpathResolved),
            resolved_ch.map { it.fastq_dir }
        )

        // fastq_dir_ch is derived from COPY_FASTQS.out.done so DEEP_CRISP
        // cannot start until the copy completes.
        fastq_dir_ch        = COPY_FASTQS.out.done
        machine_ch          = resolved_ch.map { it.machine }
        submission_sheet_ch = resolved_ch.map { file(it.submission_sheet) }

    } else {
        // ── Analysis-only path (v1 behaviour) ──────────────────────────────────
        def needs_lims = (!params.fastq_dir || !params.submission_sheet)

        if (needs_lims) {
            LIMS_RESOLVE(
                params.order_id,
                params.flowcell,
                params.machine          ?: '',
                params.fastq_dir        ?: '',
                params.submission_sheet ?: ''
            )

            resolved_ch = LIMS_RESOLVE.out.json
                .map { f -> new groovy.json.JsonSlurper().parse(f) }

            fastq_dir_ch        = resolved_ch.map { it.fastq_dir }
            machine_ch          = resolved_ch.map { it.machine }
            submission_sheet_ch = resolved_ch.map { file(it.submission_sheet) }

        } else {
            fastq_dir_ch        = Channel.value(params.fastq_dir)
            machine_ch          = Channel.value(params.machine ?: 'NextSeq_2000')
            submission_sheet_ch = Channel.value(file(params.submission_sheet))
        }
    }

    DEEP_CRISP(flowcell_ch, fastq_dir_ch, machine_ch, submission_sheet_ch)
}

// ──────────────────────────────────────────────────────────────────────────────
// Completion handler
// ──────────────────────────────────────────────────────────────────────────────
workflow.onComplete {
    log.info ""
    log.info "═══════════════════════════════════════════════════════════════════════"
    log.info "Pipeline ${workflow.success ? 'completed: SUCCESS ✓' : 'FAILED ✗'}"
    log.info "Duration : ${workflow.duration}"
    log.info "═══════════════════════════════════════════════════════════════════════"
    log.info ""

    def logDir    = params.nf_log_dir ? file(params.nf_log_dir) : null
    def timestamp = new Date().format("yyyyMMdd_HHmmss")
    def orderId     = pipelineMeta.order_id
    def flowcell  = pipelineMeta.flowcell

    def nfLogSrc  = file("${workflow.launchDir}/.nextflow.log")
    def nfLogDest = file("${logDir}/${orderId}_${flowcell}_${timestamp}.nextflow.log")

    def logCopyStatus
    if (!logDir) {
        logCopyStatus = "Nextflow log copy  : not archived (--nf_log_dir not set)"
    } else if (logDir.exists()) {
        if (nfLogSrc.exists()) {
            nfLogSrc.copyTo(nfLogDest)
            log.info "Copied .nextflow.log → ${nfLogDest}"
            logCopyStatus = "Nextflow log copy  : ${nfLogDest}"
        } else {
            log.warn "Could not find .nextflow.log at ${nfLogSrc}"
            logCopyStatus = "Nextflow log copy  : NOT SAVED (source log not found)"
        }
    } else {
        log.warn "Pipeline log directory does not exist: ${logDir}"
        logCopyStatus = "Nextflow log copy  : NOT SAVED (log directory missing: ${logDir})"
    }

    if (params.order_id && params.orders_done_file) {
        def doneFile = file(params.orders_done_file)
        if (doneFile.parent.exists()) {
            def status = workflow.success ? 'SUCCESS' : 'FAILED'
            doneFile.append("${orderId}\t${timestamp}\t${status}\t${outputDir}\n")
            log.info "Recorded ${orderId} (${status}) in ${params.orders_done_file}"
        } else {
            log.warn "orders_done_file parent directory does not exist: ${doneFile.parent}"
        }
    }

    def status  = workflow.success ? 'SUCCESS' : 'FAILED'
    def subject = "${status}: DeepCrisp Pipeline — ${orderId} / ${flowcell}"
    def copyLine = params.run_copy
        ? "- FASTQs copied to  : ${params.nanalysis_path}"
        : "- FASTQs source     : ${params.fastq_dir ?: '(resolved from LIMS)'}"

    def bodyText = workflow.success ? """
DeepCrisp Pipeline SUCCESS
══════════════════════════════════════════════════════════════════════
Order ID         : ${orderId}
Flowcell         : ${flowcell}
Status           : SUCCESS
Completed at     : ${workflow.complete}
Duration         : ${workflow.duration}

FASTQs copied to : ${params.nanalysis_path ?: '(resolved from LIMS)'}
Output directory : ${outputDir}
Merged summary   : ${outputDir}/${flowcell}_deep_crisp.Merged_summary.csv
══════════════════════════════════════════════════════════════════════
""" : """
DeepCrisp Pipeline FAILED
══════════════════════════════════════════════════════════════════════
Order ID         : ${orderId}
Flowcell         : ${flowcell}
Status           : FAILED
Completed at     : ${workflow.complete}
Duration         : ${workflow.duration}

Error Message:
${workflow.errorMessage}

Submission sheet : ${params.submission_sheet ?: '(auto-discovered)'}
Work Directory   : ${workflow.workDir}
${logCopyStatus}
══════════════════════════════════════════════════════════════════════
"""

    if (params.notify_email) { try {
        sendMail(to: params.notify_email, subject: subject, body: bodyText)
        log.info "Email notification sent to ${params.notify_email}"
    } catch (Exception e) {
        log.warn "Email notification skipped — no mail server configured: ${e.message}"
    } }
}

// ──────────────────────────────────────────────────────────────────────────────
workflow.onError {
    log.error ""
    log.error "═══════════════════════════════════════════════════════════════════════"
    log.error "Pipeline FAILED: ${workflow.errorMessage}"
    log.error "═══════════════════════════════════════════════════════════════════════"
    log.error ""
}
