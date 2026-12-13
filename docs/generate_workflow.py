#!/usr/bin/env python3
"""
Generate DeepCrisp v3.0.0 workflow diagram.
Output: docs/workflow.png

Usage:
    python3 docs/generate_workflow.py
"""

import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

# ── Figure setup ──────────────────────────────────────────────────────────────
FIG_W, FIG_H = 18, 26
DPI = 160
fig, ax = plt.subplots(figsize=(FIG_W, FIG_H), dpi=DPI)
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis('off')
fig.patch.set_facecolor('#eef0f5')
ax.set_facecolor('#eef0f5')

# ── Colors ────────────────────────────────────────────────────────────────────
C = {
    'auto':  '#5b8dd9',   # blue       — CronJob / automation
    'lims':  '#4aab8e',   # teal       — LIMS
    'copy':  '#5aab6b',   # green      — Copy / setup
    'proc':  '#e8a63a',   # amber      — Read processing
    'align': '#7b68c8',   # purple     — Alignment
    'msa':   '#c4617a',   # rose       — MSA / visualization
    'out':   '#9b6fc8',   # violet     — Outputs
    'nonge': '#9daabb',   # steel-gray — Copy-only branch
    'final': '#1a1a2e',   # dark navy  — Final output path
}
TEXT_LIGHT = '#ffffff'
TEXT_DARK  = '#1a1a2e'
ARROW_COL  = '#6a7a9a'

# ── Box helper ────────────────────────────────────────────────────────────────
def box(cx, cy, w, h, color, title, subtitle='', radius=0.010):
    x, y = cx - w / 2, cy - h / 2
    # Shadow
    ax.add_patch(FancyBboxPatch(
        (x + 0.003, y - 0.003), w, h,
        boxstyle=f'round,pad=0,rounding_size={radius}',
        linewidth=0, facecolor='#00000020', zorder=2))
    # Box
    ax.add_patch(FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f'round,pad=0,rounding_size={radius}',
        linewidth=0, facecolor=color, zorder=3))
    if subtitle:
        ax.text(cx, cy + h * 0.18, title,
                ha='center', va='center', color=TEXT_LIGHT,
                fontsize=13, fontweight='bold', zorder=4)
        ax.text(cx, cy - h * 0.22, subtitle,
                ha='center', va='center', color=TEXT_LIGHT,
                fontsize=10, alpha=0.90, style='italic', zorder=4)
    else:
        ax.text(cx, cy, title,
                ha='center', va='center', color=TEXT_LIGHT,
                fontsize=13, fontweight='bold', zorder=4)


# ── Arrow helpers ─────────────────────────────────────────────────────────────
def arrow(x1, y1, x2, y2, color=ARROW_COL):
    ax.annotate('', xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle='->', color=color, lw=1.8,
                                connectionstyle='arc3,rad=0.0'), zorder=5)

def arrow_c(x1, y1, x2, y2, rad=0.2, color=ARROW_COL):
    ax.annotate('', xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle='->', color=color, lw=1.6,
                                connectionstyle=f'arc3,rad={rad}'), zorder=5)

def arrow_via(pts, color=ARROW_COL, lw=1.6):
    """Multi-segment arrow through waypoints; arrowhead on the final segment."""
    for i in range(len(pts) - 2):
        ax.plot([pts[i][0], pts[i+1][0]], [pts[i][1], pts[i+1][1]],
                color=color, lw=lw, zorder=5,
                solid_capstyle='round', solid_joinstyle='round')
    ax.annotate('', xy=pts[-1], xytext=pts[-2],
                arrowprops=dict(arrowstyle='->', color=color, lw=lw,
                                mutation_scale=12), zorder=5)


# ── Layout ────────────────────────────────────────────────────────────────────
BW    = 0.34    # main box width
BH    = 0.034   # box height (with subtitle)
PW    = 0.26    # parallel box width
CX    = 0.50    # main column x
LX    = 0.22    # left parallel x
RX    = 0.78    # right parallel x

def top(y):  return y + BH / 2
def bot(y):  return y - BH / 2

# Y positions (top-down)
Y = dict(
    cron     = 0.920,
    lims     = 0.860,
    branch   = 0.808,
    nonge    = 0.760,
    resolve  = 0.760,
    copy     = 0.700,
    parse    = 0.644,
    flash    = 0.584,
    btidx    = 0.584,
    cutadapt = 0.536,
    bowalign = 0.482,
    extract  = 0.430,
    collapse = 0.375,
    combine  = 0.320,
    clustalo = 0.262,
    mview    = 0.262,
    summary  = 0.200,
    crispy   = 0.200,
    logs     = 0.143,
    report   = 0.088,
    output   = 0.038,
)

# ── Boxes ─────────────────────────────────────────────────────────────────────

# Automation
box(CX,  Y['cron'],    BW, BH, C['auto'],
    'CronJob  (every hour, :26)',
    'polls instrument output · Analysis/N/CopyComplete.txt')

box(CX,  Y['lims'],    BW, BH, C['lims'],
    'LIMS Metadata Fetch',
    'flowcell ID → Order ID · order type · nanalysis_path')

# Copy-only branch
box(LX,  Y['nonge'],   PW, BH, C['nonge'],
    'FASTQ Copy Only',
    'FASTQs → nanalysis_path')

# Full-analysis path
box(RX,  Y['resolve'], PW, BH, C['lims'],
    'LIMS_RESOLVE',
    'submission sheet · machine · fastq_dir')

box(CX,  Y['copy'],    BW, BH, C['copy'],
    'COPY_FASTQs',
    'MiSeq BCLConvert/fastq → nanalysis_path')

box(CX,  Y['parse'],   BW, BH, C['copy'],
    'Parse Submission Sheet  ·  Find FASTQs',
    'one row per amplicon · machine-aware R1/R2 discovery')

# Parallel: FLASH (left) | BOWTIE INDEX (right)
box(LX,  Y['flash'],   PW, BH, C['proc'],
    'FLASH_MERGE',
    'paired-end merge · per well')

box(RX,  Y['btidx'],   PW, BH, C['align'],
    'BUILD_BOWTIE_INDEX',
    'per amplicon · ref.fasta')

box(LX,  Y['cutadapt'],PW, BH, C['proc'],
    'CUTADAPT_TRIM',
    'adapter trim · per well')

# Alignment
box(CX,  Y['bowalign'],BW, BH, C['align'],
    'BOWTIE_ALIGN',
    'per amplicon · .combine(by:[0,1]) fan-out')

box(CX,  Y['extract'], BW, BH, C['align'],
    'EXTRACT_MAPPED_READS',
    'merged FASTQ → mapped reads · per well')

box(CX,  Y['collapse'],BW, BH, C['proc'],
    'COLLAPSE_READS',
    'identical sequences · per amplicon')

box(CX,  Y['combine'], BW, BH, C['proc'],
    'COMBINE_WITH_REFERENCE',
    'top-10 sequences + reference FASTA')

# Parallel: CLUSTALO (left) | MVIEW (right)
box(LX,  Y['clustalo'],PW, BH, C['msa'],
    'CLUSTALO_ALIGN',
    'multiple sequence alignment · ml deepcrisp/1.0')

box(RX,  Y['mview'],   PW, BH, C['msa'],
    'MVIEW_VISUALIZATION',
    'MSA HTML · colorfile via Channel.fromPath().first()')

# Parallel: SUMMARY (left) | CRISPY (right)
box(LX,  Y['summary'], PW, BH, C['out'],
    'GENERATE_SUMMARY',
    'flash · bowtie · readCount → Merged_summary.csv')

box(RX,  Y['crispy'],  PW, BH, C['out'],
    'RUN_CRISPY_ANALYSIS',
    'indel quantification · per amplicon target')

# Final
box(CX,  Y['logs'],    BW, BH, C['out'],
    'COLLECT_LOGS',
    'flash · cutadapt · bowtie · mview → combined log')

box(CX,  Y['report'],  BW, BH, C['out'],
    'GENERATE_REPORT',
    'HTML summary · metrics · visualizations · CRISpy')

box(CX,  Y['output'],  BW, BH, C['final'],
    '<results_root>/{order_id}_{flowcell}/Data/',
    'Merged_summary.csv · report.html · top_10_Visualization/ · crispy_results/')

# ── Arrows ────────────────────────────────────────────────────────────────────

# Main vertical spine
arrow(CX, bot(Y['cron']),    CX, top(Y['lims']))
arrow(CX, bot(Y['lims']),    CX, Y['branch'])

# Branch: straight diagonal arrows from branch point to each box
arrow(CX, Y['branch'], LX, top(Y['nonge']), color='#9daabb')
arrow(CX, Y['branch'], RX, top(Y['resolve']))

# LIMS_RESOLVE → COPY
arrow(RX, bot(Y['resolve']), CX, top(Y['copy']))

# COPY → Parse
arrow(CX, bot(Y['copy']),    CX, top(Y['parse']))

# Parse → FLASH (left) and BOWTIE_INDEX (right)
arrow(CX, bot(Y['parse']),   LX, top(Y['flash']))
arrow(CX, bot(Y['parse']),   RX, top(Y['btidx']))

# FLASH → CUTADAPT (sequential, same column)
arrow(LX, bot(Y['flash']),   LX, top(Y['cutadapt']))

# CUTADAPT + BOWTIE_INDEX → BOWTIE_ALIGN
arrow(LX, bot(Y['cutadapt']),CX, top(Y['bowalign']))
arrow(RX, bot(Y['btidx']),   CX, top(Y['bowalign']))

# FLASH merged output also feeds EXTRACT — route LEFT of CUTADAPT (outside)
# Use lane x=0.018 (innermost left lane)
FAR_L1 = 0.018
arrow_via([
    (LX - PW/2, Y['flash']),
    (FAR_L1,    Y['flash']),
    (FAR_L1,    Y['extract']),
    (CX - BW/2, Y['extract']),
], color='#e8a63a')
ax.text(FAR_L1 + 0.022, (Y['flash'] + Y['extract']) / 2,
        'merged\nreads', ha='left', va='center',
        fontsize=9, color='#c07820', style='italic', zorder=6)

# BOWTIE_ALIGN → EXTRACT
arrow(CX, bot(Y['bowalign']), CX, top(Y['extract']))

# EXTRACT → COLLAPSE
arrow(CX, bot(Y['extract']),  CX, top(Y['collapse']))

# COLLAPSE → COMBINE
arrow(CX, bot(Y['collapse']), CX, top(Y['combine']))

# COMBINE → CLUSTALO
arrow(CX, bot(Y['combine']),  LX, top(Y['clustalo']))

# CLUSTALO → MVIEW (single curved arrow, left-to-right)
arrow_c(LX + PW/2, bot(Y['clustalo']), RX - PW/2, top(Y['mview']),
        rad=-0.25, color=C['msa'])

# COMBINE → GENERATE_SUMMARY via far left outer lane (x=0.038, outside CLUSTALO)
FAR_L2 = 0.038
arrow_via([
    (CX - BW/2, Y['combine']),
    (FAR_L2,    Y['combine']),
    (FAR_L2,    Y['summary']),
    (LX - PW/2, Y['summary']),
], color='#9b6fc8')

# EXTRACT → CRISPY via far right inner lane (x=0.972)
FAR_R1 = 0.972
arrow_via([
    (CX + BW/2, Y['extract']),
    (FAR_R1,    Y['extract']),
    (FAR_R1,    Y['crispy']),
    (RX + PW/2, Y['crispy']),
], color='#9b6fc8')

# SUMMARY + CRISPY → COLLECT_LOGS (direct, no box conflicts)
arrow(LX, bot(Y['summary']), CX, top(Y['logs']))
arrow(RX, bot(Y['crispy']),  CX, top(Y['logs']))
# MVIEW → COLLECT_LOGS via far right outer lane (x=0.955, outside CRISPY)
FAR_R2 = 0.955
arrow_via([
    (RX + PW/2, Y['mview']),
    (FAR_R2,    Y['mview']),
    (FAR_R2,    Y['logs']),
    (CX + BW/2, Y['logs']),
])

# COLLECT_LOGS → REPORT
arrow(CX, bot(Y['logs']),     CX, top(Y['report']))

# REPORT → output
arrow(CX, bot(Y['report']),   CX, top(Y['output']))

# ── Title ─────────────────────────────────────────────────────────────────────
ax.text(CX, 0.975, 'DeepCrisp v3.0.0',
        ha='center', va='center', fontsize=22, fontweight='bold',
        color=TEXT_DARK, zorder=4)
ax.text(CX, 0.960, 'CRISPR amplicon sequencing  ·  Targeted deep sequencing',
        ha='center', va='center', fontsize=11.5, color='#5a6a8a', zorder=4)

# ── Legend — 2-column layout, bottom-left (free area left of centre column) ───
# Confirmed free: x=0.012-0.305, y=0.060-0.175
# GENERATE_SUMMARY bottom ≈ 0.178  |  COLLECT_LOGS left edge = 0.32
legend_items = [
    (C['auto'],  'Automation'),
    (C['lims'],  'LIMS'),
    (C['copy'],  'Copy / Setup'),
    (C['proc'],  'Read Processing'),
    (C['align'], 'Alignment'),
    (C['msa'],   'MSA / Viz'),
    (C['out'],   'Outputs'),
    (C['nonge'], 'Copy Only branch'),
]

items_col1 = legend_items[:4]
items_col2 = legend_items[4:]

lx1  = 0.028   # col-1 left
lx2  = 0.162   # col-2 left
ly0  = 0.148   # top item y
gap  = 0.022
lw   = 0.018
lh   = 0.012

# Background box
leg_bx = 0.012
leg_by = ly0 - 3 * gap - lh / 2 - 0.016
leg_bh = (ly0 + 0.026) - leg_by
ax.add_patch(FancyBboxPatch(
    (leg_bx, leg_by), 0.298, leg_bh,
    boxstyle='round,pad=0,rounding_size=0.006',
    facecolor='#ffffffcc', linewidth=0.8,
    edgecolor='#c0c8d8', zorder=5))

ax.text(lx1, ly0 + 0.018, 'Stage',
        fontsize=10.5, fontweight='bold', color=TEXT_DARK, va='bottom', zorder=6)

for i, (color, label) in enumerate(items_col1):
    ly = ly0 - i * gap
    ax.add_patch(FancyBboxPatch(
        (lx1, ly - lh / 2), lw, lh,
        boxstyle='round,pad=0,rounding_size=0.003',
        facecolor=color, linewidth=0, zorder=6))
    ax.text(lx1 + lw + 0.008, ly, label,
            ha='left', va='center', fontsize=9.5, color=TEXT_DARK, zorder=6)

for i, (color, label) in enumerate(items_col2):
    ly = ly0 - i * gap
    ax.add_patch(FancyBboxPatch(
        (lx2, ly - lh / 2), lw, lh,
        boxstyle='round,pad=0,rounding_size=0.003',
        facecolor=color, linewidth=0, zorder=6))
    ax.text(lx2 + lw + 0.008, ly, label,
            ha='left', va='center', fontsize=9.5, color=TEXT_DARK, zorder=6)

# ── Save ──────────────────────────────────────────────────────────────────────
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'workflow.png')
plt.tight_layout(pad=0)
plt.savefig(out, dpi=DPI, bbox_inches='tight', facecolor=fig.get_facecolor())
print(f'Saved: {out}')
