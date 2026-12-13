#!/usr/bin/env python3
"""
generate_report.py — DeepCrisp HTML summary report generator

Reads the Merged_summary.csv and scans the output directory to produce
a single self-contained HTML report with metrics, charts, and file links.
"""

import argparse
import os
import json
from datetime import datetime
from pathlib import Path

import pandas as pd


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--output_dir",     required=True,  help="Pipeline output directory")
    p.add_argument("--flowcell",       required=True)
    p.add_argument("--order_id",       required=True)
    p.add_argument("--merged_summary", required=True,  help="Path to Merged_summary.csv")
    p.add_argument("--machine",        default="")
    p.add_argument("--run_by",         default="")
    p.add_argument("--out",            required=True,  help="Output HTML file path")
    p.add_argument("--link_prefix",    default="",
                   help="Prefix for file links, e.g. a web server that serves the output "
                        "folder (default: links relative to --output_dir)")
    return p.parse_args()


def collect_viz_files(output_dir: Path) -> list[dict]:
    viz_dir = output_dir / "top_10_Visualization"
    if not viz_dir.exists():
        return []
    return [
        {"name": f.stem, "path": str(f)}
        for f in sorted(viz_dir.glob("*.html"))
    ]


def collect_crispy_results(output_dir: Path) -> list[dict]:
    """Return per-target CRISpy dirs, skipping the fastq subdirectory."""
    crispy_dir = output_dir / "crispy_results"
    if not crispy_dir.exists():
        return []
    results = []
    for d in sorted(crispy_dir.iterdir()):
        if d.is_dir() and not d.name.startswith(".") and d.name != "fastq":
            csvs = sorted(d.glob("*.csv"))
            results.append({
                "name":  d.name,
                "path":  str(d),
                "files": [{"name": c.name, "path": str(c)} for c in csvs],
            })
    return results


def collect_fastq_files(output_dir: Path) -> list[dict]:
    """Return FASTQ files from output_dir/fastq/ (published by EXTRACT_MAPPED_READS)."""
    fastq_dir = output_dir / "fastq"
    if not fastq_dir.exists():
        return []
    return [
        {"name": f.name, "path": str(f)}
        for f in sorted(fastq_dir.glob("*.fastq"))
    ]


def cell_color(value: float, low: float = 50.0, high: float = 80.0) -> str:
    if value >= high:
        return "#d4edda"
    if value >= low:
        return "#fff3cd"
    return "#f8d7da"


LINK_PREFIX = ""
REPORT_DIR = "."


def file_link(path) -> str:
    """Link to an output file: prefixed URL if --link_prefix is set, else a relative path."""
    if LINK_PREFIX:
        return LINK_PREFIX.rstrip("/") + str(path)
    return os.path.relpath(str(path), REPORT_DIR)


def build_table_rows(df: pd.DataFrame) -> str:
    rows = []
    for _, row in df.iterrows():
        def _f(val, default=0.0):
            """Return float, treating NaN/None/empty as default."""
            try:
                v = float(val)
                return default if pd.isna(v) else v
            except (TypeError, ValueError):
                return default

        align = _f(row.get("Overall Alignment rate"))
        merge = _f(row.get("flash_percentCombined"))
        rows.append(f"""
        <tr>
          <td>{row.get('Well', '')}</td>
          <td class="sname">{row.get('Name', '')}</td>
          <td class="num">{int(_f(row.get('Total reads'))):,}</td>
          <td class="num">{int(_f(row.get('flash_combinedPairs'))):,}</td>
          <td class="num" style="background:{cell_color(merge)}">{merge:.1f}%</td>
          <td class="num">{int(_f(row.get('fastq_readCount'))):,}</td>
          <td class="num" style="background:{cell_color(align)}">{align:.2f}%</td>
        </tr>""")
    return "\n".join(rows)


def build_viz_rows(viz_files: list[dict]) -> str:
    return "\n".join(
        f"<tr><td><a href='{file_link(v['path'])}' target='_blank'>{v['name']}</a></td></tr>"
        for v in viz_files
    )


def build_fastq_rows(fastq_files: list[dict]) -> str:
    return "\n".join(
        f"<tr><td><a href='{file_link(f['path'])}' target='_blank'>{f['name']}</a></td></tr>"
        for f in fastq_files
    )


def render(args: argparse.Namespace, df: pd.DataFrame,
           viz_files: list[dict], crispy_results: list[dict],
           fastq_files: list[dict]) -> str:

    out_dir   = Path(args.output_dir)
    flowcell  = args.flowcell
    order_id  = args.order_id
    n_samples = len(df)

    avg_align = df["Overall Alignment rate"].astype(float).mean() if "Overall Alignment rate" in df.columns else 0.0
    avg_merge = df["flash_percentCombined"].astype(float).mean()  if "flash_percentCombined"  in df.columns else 0.0
    n_good    = int((df["Overall Alignment rate"].astype(float) >= 80).sum()) if "Overall Alignment rate" in df.columns else 0

    wells      = json.dumps(df["Well"].tolist() if "Well" in df.columns else [])
    align_vals = json.dumps(df["Overall Alignment rate"].astype(float).round(2).tolist() if "Overall Alignment rate" in df.columns else [])
    merge_vals = json.dumps(df["flash_percentCombined"].astype(float).round(2).tolist()  if "flash_percentCombined"  in df.columns else [])

    table_rows   = build_table_rows(df)
    viz_rows     = build_viz_rows(viz_files)
    fastq_rows   = build_fastq_rows(fastq_files)

    # ── CRISpy links ───────────────────────────────────────────────────────────
    if crispy_results:
        crispy_html = ""
        for res in crispy_results:
            items = "".join(
                "<li><a href='" + file_link(fi['path']) + "' target='_blank'>" + fi['name'] + "</a></li>"
                for fi in res["files"]
            )
            crispy_html += f"""
            <div class="crispy-block">
              <strong>{res['name']}</strong>
              <ul class='flist' style='padding-left:16px'>{items}</ul>
            </div>"""
    else:
        crispy_html = "<p class='muted'>No CRISpy results found (or --run_crispy false).</p>"

    viz_empty   = "<p class='muted'>No visualization files found.</p>"
    fastq_empty = "<p class='muted'>No FASTQ files found.</p>"

    generated = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>DeepCrisp — {flowcell}</title>
<script src="https://cdn.plot.ly/plotly-2.27.0.min.js"></script>
<link  rel="stylesheet" href="https://cdn.datatables.net/1.13.7/css/jquery.dataTables.min.css">
<script src="https://code.jquery.com/jquery-3.7.1.min.js"></script>
<script src="https://cdn.datatables.net/1.13.7/js/jquery.dataTables.min.js"></script>
<style>
*{{box-sizing:border-box;margin:0;padding:0}}
body{{font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif;background:#f0f2f5;color:#222}}
.hdr{{background:linear-gradient(135deg,#1a1a2e,#0f3460);color:#fff;padding:28px 40px}}
.hdr h1{{font-size:1.6rem;font-weight:600}}
.hdr .sub{{opacity:.7;font-size:.9rem;margin-top:2px}}
.meta{{display:flex;flex-wrap:wrap;gap:28px;margin-top:14px;font-size:.82rem}}
.meta span{{display:flex;flex-direction:column;gap:2px}}
.meta .lbl{{opacity:.55;font-size:.7rem;text-transform:uppercase;letter-spacing:.06em}}
.wrap{{max-width:1440px;margin:0 auto;padding:28px 40px}}
.cards{{display:grid;grid-template-columns:repeat(auto-fit,minmax(160px,1fr));gap:14px;margin-bottom:24px}}
.card{{background:#fff;border-radius:8px;padding:18px;box-shadow:0 1px 3px rgba(0,0,0,.08);text-align:center}}
.card .val{{font-size:1.9rem;font-weight:700;color:#0f3460}}
.card .lbl{{font-size:.72rem;color:#999;margin-top:3px;text-transform:uppercase;letter-spacing:.05em}}
.box{{background:#fff;border-radius:8px;padding:22px;box-shadow:0 1px 3px rgba(0,0,0,.08);margin-bottom:20px}}
.box h2{{font-size:1rem;font-weight:600;color:#1a1a2e;margin-bottom:14px;padding-bottom:8px;border-bottom:2px solid #eef0f3}}
.charts{{display:grid;grid-template-columns:1fr 1fr;gap:20px;margin-bottom:20px}}
@media(max-width:800px){{.charts{{grid-template-columns:1fr}}}}
td.num{{text-align:right;white-space:nowrap}}
td.sname{{font-size:.72rem;color:#555;max-width:300px;word-break:break-all}}
.flist{{list-style:none;line-height:2.1;padding:0}}
.flist a{{color:#0f3460;text-decoration:none}}
.flist a:hover{{text-decoration:underline}}
.crispy-block{{margin-bottom:14px;padding-bottom:14px;border-bottom:1px solid #eef0f3}}
.crispy-block:last-child{{border-bottom:none}}
.muted{{color:#aaa;font-style:italic;font-size:.85rem}}
.footer{{text-align:center;padding:20px;color:#bbb;font-size:.75rem}}
/* DataTables overrides */
table.dataTable thead th,
table.dataTable thead td {{background:#1a1a2e !important;color:#fff !important;font-weight:500;font-size:.8rem}}
table.dataTable thead th.sorting::before,
table.dataTable thead th.sorting::after,
table.dataTable thead th.sorting_asc::after,
table.dataTable thead th.sorting_desc::after {{opacity:.6;color:#fff}}
table.dataTable tbody tr:hover td {{background:#f0f4ff !important}}
table.dataTable tbody td {{font-size:.8rem;padding:7px 11px;border-bottom:1px solid #eef0f3}}
.dataTables_wrapper .dataTables_filter input {{border:1px solid #ddd;border-radius:4px;padding:4px 8px;font-size:.8rem}}
.dataTables_wrapper .dataTables_info {{font-size:.75rem;color:#999;margin-top:6px}}
.dataTables_wrapper .dataTables_filter {{margin-bottom:8px}}
</style>
</head>
<body>

<div class="hdr">
  <h1>DeepCrisp Analysis Report</h1>
  <div class="sub">Genome Engineering — Targeted Deep Sequencing</div>
  <div class="meta">
    <span><span class="lbl">Order ID</span>{order_id}</span>
    <span><span class="lbl">Flowcell</span>{flowcell}</span>
    <span><span class="lbl">Machine</span>{args.machine or '—'}</span>
    <span><span class="lbl">Run by</span>{args.run_by or '—'}</span>
    <span><span class="lbl">Generated</span>{generated}</span>
    <span><span class="lbl">Output</span>{args.output_dir}</span>
  </div>
</div>

<div class="wrap">

  <div class="cards">
    <div class="card"><div class="val">{n_samples}</div><div class="lbl">Samples</div></div>
    <div class="card"><div class="val">{avg_align:.1f}%</div><div class="lbl">Avg Alignment</div></div>
    <div class="card"><div class="val">{avg_merge:.1f}%</div><div class="lbl">Avg Merge Rate</div></div>
    <div class="card"><div class="val">{n_good}</div><div class="lbl">Samples ≥80% Aligned</div></div>
    <div class="card"><div class="val">{len(viz_files)}</div><div class="lbl">Visualizations</div></div>
    <div class="card"><div class="val">{len(crispy_results)}</div><div class="lbl">CRISpy Targets</div></div>
  </div>

  <div class="charts">
    <div class="box">
      <h2>Alignment Rate per Sample</h2>
      <div id="ch-align" style="height:260px"></div>
    </div>
    <div class="box">
      <h2>Pair Merge Rate per Sample</h2>
      <div id="ch-merge" style="height:260px"></div>
    </div>
  </div>

  <div class="box">
    <h2>Per-Sample Metrics ({n_samples} samples)</h2>
    <table id="sample-table" style="width:100%">
      <thead>
        <tr>
          <th>Well</th>
          <th>Sample Name</th>
          <th>Total Reads</th>
          <th>Merged Pairs</th>
          <th>Merge %</th>
          <th>Reads Used</th>
          <th>Alignment %</th>
        </tr>
      </thead>
      <tbody>{table_rows}</tbody>
    </table>
  </div>

  <div class="box">
    <h2>Top-10 Visualizations ({len(viz_files)} samples)</h2>
    {'<table id="viz-table" style="width:100%"><thead><tr><th>Sample</th></tr></thead><tbody>' + viz_rows + '</tbody></table>' if viz_files else viz_empty}
  </div>

  <div class="box">
    <h2>FASTQ Files ({len(fastq_files)} files)</h2>
    {'<table id="fastq-table" style="width:100%"><thead><tr><th>File</th></tr></thead><tbody>' + fastq_rows + '</tbody></table>' if fastq_files else fastq_empty}
  </div>

  <div class="box">
    <h2>CRISpy Results ({len(crispy_results)} targets)</h2>
    {crispy_html}
  </div>

</div>


<script>
(function(){{
  var wells = {wells};
  var avals = {align_vals};
  var mvals = {merge_vals};
  var baseLayout = {{
    margin: {{t:4, b:70, l:50, r:10}},
    xaxis:  {{tickangle:-55, tickfont:{{size:8}}, automargin:true}},
    plot_bgcolor:  '#fafafa',
    paper_bgcolor: 'white'
  }};
  Plotly.newPlot('ch-align', [{{
    x: wells, y: avals, type: 'bar',
    marker: {{color: '#4472C4'}},
    hovertemplate: '%{{x}}<br>Alignment: %{{y:.2f}}%<extra></extra>'
  }}], Object.assign({{}}, baseLayout, {{
    yaxis: {{range:[0,105], title:'Alignment %'}}
  }}), {{responsive:true}});

  Plotly.newPlot('ch-merge', [{{
    x: wells, y: mvals, type: 'bar',
    marker: {{color: '#4472C4'}},
    hovertemplate: '%{{x}}<br>Merge: %{{y:.1f}}%<extra></extra>'
  }}], Object.assign({{}}, baseLayout, {{
    yaxis: {{range:[0,105], title:'Merge %'}}
  }}), {{responsive:true}});
}})();

$(document).ready(function() {{
  $('#sample-table').DataTable({{
    scrollY: '420px',
    scrollCollapse: true,
    paging: false,
    order: [],
    autoWidth: false,
    columnDefs: [{{targets: [2,3,4,5,6], className: 'dt-right'}}]
  }});
  $('#viz-table').DataTable({{
    scrollY: '400px',
    scrollCollapse: true,
    paging: false,
    order: [[0,'asc']],
    autoWidth: false
  }});
  $('#fastq-table').DataTable({{
    scrollY: '400px',
    scrollCollapse: true,
    paging: false,
    order: [[0,'asc']],
    autoWidth: false
  }});
}});
</script>
</body>
</html>"""


def main() -> None:
    args  = parse_args()
    df    = pd.read_csv(args.merged_summary)
    global LINK_PREFIX, REPORT_DIR
    LINK_PREFIX, REPORT_DIR = args.link_prefix, args.output_dir
    out   = Path(args.output_dir)
    viz   = collect_viz_files(out)
    cris  = collect_crispy_results(out)
    fastq = collect_fastq_files(out)
    html  = render(args, df, viz, cris, fastq)
    Path(args.out).write_text(html, encoding="utf-8")
    print(f"Report written: {args.out}")


if __name__ == "__main__":
    main()
