#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
 * COLLECT_LOGS
 * ------------
 * Gathers every per-process log file produced during the run and writes them
 * into a single, timestamped, human-readable log:
 *
 *   {output_dir}/{flowcell}_deep_crisp.log
 *
 * This mirrors the behaviour of the original deep_crisp_V2.0.py which wrote
 * all step output into {flowcell_id}_deep_crisp.log.
 *
 * Sections in the combined log
 * ─────────────────────────────
 *   1. Pipeline header (flowcell, date, user)
 *   2. FLASH pair-merge logs       (one entry per well)
 *   3. Cutadapt trimming logs      (R1 + R2 per well)
 *   4. Bowtie2 alignment logs      (one entry per amplicon)
 *   5. Clustal-Omega MSA logs      (one entry per amplicon)
 *
 * Inputs
 * ──────
 *   flash_logs    - collected list of *.flash.log files from FLASH_MERGE
 *   cutadapt_logs - collected + flattened *.trimmed.log files from CUTADAPT_TRIM
 *   bowtie_logs   - collected list of *.bowtie.log files from BOWTIE_ALIGN
 *   clustalo_logs - collected list of *.clustalo.log files from CLUSTALO_ALIGN
 *   flowcell      - flowcell ID string (used in the output filename)
 */

process COLLECT_LOGS {
    label 'low_cpu'

    publishDir "${params.output_dir}", mode: 'copy'

    input:
    path flash_logs
    path cutadapt_logs
    path bowtie_logs
    path clustalo_logs
    path mview_logs
    path seqtk_logs
    val  flowcell

    output:
    path "${flowcell}_deep_crisp.log", emit: combined_log

    script:
    """
    {
        # ── Header ────────────────────────────────────────────────────────────
        echo "╔══════════════════════════════════════════════════════════════════╗"
        echo "║           DeepCrisp Pipeline — Combined Run Log                 ║"
        echo "╚══════════════════════════════════════════════════════════════════╝"
        echo ""
        echo "  Flowcell  : ${flowcell}"
        echo "  Date/Time : \$(date '+%Y-%m-%d %H:%M:%S')"
        echo "  User      : \$(whoami)"
        echo "  Host      : \$(hostname)"
        echo ""

        # ── FLASH pair-merge ──────────────────────────────────────────────────
        echo "════════════════════════════════════════════════════════════════════"
        echo "  SECTION 1 — FLASH Pair Merge"
        echo "════════════════════════════════════════════════════════════════════"
        for f in \$(ls *.flash.log 2>/dev/null | sort); do
            echo ""
            echo "  ── \$f ──────────────────────────────────────────────────────────"
            cat "\$f"
        done
        echo ""

        # ── Cutadapt trimming ─────────────────────────────────────────────────
        echo "════════════════════════════════════════════════════════════════════"
        echo "  SECTION 2 — Cutadapt Trimming"
        echo "════════════════════════════════════════════════════════════════════"
        for f in \$(ls *.trimmed.log 2>/dev/null | sort); do
            echo ""
            echo "  ── \$f ──────────────────────────────────────────────────────────"
            cat "\$f"
        done
        echo ""

        # ── Bowtie2 alignment ─────────────────────────────────────────────────
        echo "════════════════════════════════════════════════════════════════════"
        echo "  SECTION 3 — Bowtie2 Alignment"
        echo "════════════════════════════════════════════════════════════════════"
        for f in \$(ls *.bowtie.log 2>/dev/null | sort); do
            echo ""
            echo "  ── \$f ──────────────────────────────────────────────────────────"
            cat "\$f"
        done
        echo ""

        # ── Clustal-Omega MSA ─────────────────────────────────────────────────
        echo "════════════════════════════════════════════════════════════════════"
        echo "  SECTION 4 — Clustal-Omega Multiple Sequence Alignment"
        echo "════════════════════════════════════════════════════════════════════"
        for f in \$(ls *.clustalo.log 2>/dev/null | sort); do
            echo ""
            echo "  ── \$f ──────────────────────────────────────────────────────────"
            cat "\$f"
        done
        echo ""

        # ── MView Visualization ───────────────────────────────────────────────
        echo "════════════════════════════════════════════════════════════════════"
        echo "  SECTION 5 — MView Visualization"
        echo "════════════════════════════════════════════════════════════════════"
        for f in \$(ls *.mview.log 2>/dev/null | sort); do
            echo ""
            echo "  ── \$f ──────────────────────────────────────────────────────────"
            cat "\$f"
        done
        echo ""

        # ── Seqtk Read Extraction ─────────────────────────────────────────────
        echo "════════════════════════════════════════════════════════════════════"
        echo "  SECTION 6 — Seqtk Read Extraction"
        echo "════════════════════════════════════════════════════════════════════"
        for f in \$(ls *.seqtk.log 2>/dev/null | sort); do
            echo ""
            echo "  ── \$f ──────────────────────────────────────────────────────────"
            cat "\$f"
        done
        echo ""

        # ── Footer ────────────────────────────────────────────────────────────
        echo "════════════════════════════════════════════════════════════════════"
        echo "  END OF LOG"
        echo "  Completed : \$(date '+%Y-%m-%d %H:%M:%S')"
        echo "════════════════════════════════════════════════════════════════════"

    } > ${flowcell}_deep_crisp.log
    """
}
