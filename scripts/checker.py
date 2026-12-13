#!/usr/bin/env python3
"""
checker.py — automatic FASTQ copy + DeepCrisp launcher

Runs on a cron schedule (hourly). Scans the instrument output folder for new
MiSeq runs whose LIMS order type is "Targeted Deep Seq", then launches the
DeepCrisp pipeline, which copies the FASTQs and runs the full analysis in one go.

All site-specific settings come from environment variables:

  DEEPCRISP_PIPELINE_DIR   folder containing main.nf (default: parent of this script)
  DEEPCRISP_MISEQ_ROOT     instrument output folder to scan            (required)
  DEEPCRISP_LOG_DIR        folder for checker.log and per-run logs     (required)
  DEEPCRISP_WORK_ROOT      parent of per-run Nextflow work dirs  (default: $DEEPCRISP_LOG_DIR/work)
  DEEPCRISP_ANALYSIS_MATCH run the full pipeline only when the LIMS analysis path
                           contains this text; other runs get FASTQ copy only
                           (default: empty = full pipeline for every run)
  NEXTFLOW_BIN             nextflow executable  (default: nextflow on PATH)
  FD_BIN                   fd executable        (default: fd on PATH)
  LIMS_URL, LIMS_API_TOKEN LIMS REST API base URL and token

Example crontab entry (crontab -e):
  26 * * * * . $HOME/.deepcrisp_env && python3 /path/to/deepcrisp/scripts/checker.py
"""

import logging
import os
import sys
from subprocess import check_output, CalledProcessError, STDOUT, call

import requests

# ── Configuration ────────────────────────────────────────────────────────────

def _require(name: str) -> str:
    value = os.environ.get(name)
    if not value:
        sys.exit(f"checker.py: environment variable {name} is not set")
    return value


PIPELINE_DIR   = os.environ.get("DEEPCRISP_PIPELINE_DIR",
                                os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MISEQ_ROOT     = _require("DEEPCRISP_MISEQ_ROOT")
LOG_DIR        = _require("DEEPCRISP_LOG_DIR")
LOGFILE        = os.path.join(LOG_DIR, "checker.log")
NF_LOG_DIR     = os.path.join(LOG_DIR, "cron_logs")
WORK_ROOT      = os.environ.get("DEEPCRISP_WORK_ROOT", os.path.join(LOG_DIR, "work"))
ANALYSIS_MATCH = os.environ.get("DEEPCRISP_ANALYSIS_MATCH", "")
SEARCH_HOURS   = 128   # scan for Analysis/N/CopyComplete.txt files within this window

NGS_LIMS       = _require("LIMS_URL").rstrip("/")
LIMS_TOKEN     = _require("LIMS_API_TOKEN")
LIMS_HEADER    = os.environ.get("LIMS_TOKEN_HEADER", "x-zan-apitoken")

NEXTFLOW_BIN   = os.environ.get("NEXTFLOW_BIN", "nextflow")
FD_BIN         = os.environ.get("FD_BIN", "fd")   # fast file search

os.makedirs(NF_LOG_DIR, exist_ok=True)

# ── Logging setup ─────────────────────────────────────────────────────────────

logging.basicConfig(
    filename=LOGFILE,
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    datefmt="%m/%d/%Y %H:%M:%S",
)


# ── LIMS helpers ─────────────────────────────────────────────────────────────

def _lims_headers() -> dict:
    return {LIMS_HEADER: LIMS_TOKEN, "Accept": "application/json"}


def fetch_lims_run_info(fc_id: str) -> dict | None:
    """
    Query /flowcells/{fc_id}/samples and return a dict with:
      order_id, order_type, nanalysis_path
    Returns None if the flowcell is not found or has no samples.
    """
    url = f"{NGS_LIMS}/flowcells/{fc_id}/samples"
    try:
        resp = requests.get(url, headers=_lims_headers(), verify=False, timeout=30)
    except requests.RequestException as exc:
        logging.warning(f"LIMS request failed for {fc_id}: {exc}")
        return None

    if not resp.ok:
        logging.warning(f"LIMS HTTP {resp.status_code} for {fc_id}")
        return None

    data = resp.json()
    samples = data.get("samples", [])
    if not samples:
        logging.warning(f"LIMS returned no samples for {fc_id}")
        return None

    # Collect unique values — warn if more than one order on this flowcell
    orders      = list(set(s["prnOrderNo"]  for s in samples if s.get("prnOrderNo")))
    order_types = list(set(s["orderType"]   for s in samples if s.get("orderType")))
    ana_paths   = list(set(s["resultPaths"] for s in samples if s.get("resultPaths")))

    if len(orders) > 1:
        logging.warning(f"{fc_id}: multiple orders found {orders} — using first: {orders[0]}")
    if len(ana_paths) > 1:
        logging.warning(f"{fc_id}: multiple analysis paths found — using first: {ana_paths[0]}")

    return {
        "order_id":       orders[0]    if orders      else None,
        "order_type":     order_types[0] if order_types else None,
        "nanalysis_path": ana_paths[0] if ana_paths   else None,
    }


# ── Path helpers ─────────────────────────────────────────────────────────────

def fc_id_from_path(instrument_path: str) -> str:
    """
    Extract flowcell ID (e.g. SC2177408) from instrument run directory name.
    e.g. <miseq_root>/20260226_SH00390_0053_ASC2177408-SC3 → SC2177408
    """
    dirname = os.path.basename(instrument_path.rstrip("/"))
    return dirname.split("_A")[-1].replace("-SC3", "")


# ── Log-file deduplication ────────────────────────────────────────────────────

def already_processed(fc_id: str, logfile: str) -> bool:
    """Return True if fc_id already appears in the log file."""
    try:
        with open(logfile, "r") as fh:
            return any(fc_id in line for line in fh)
    except FileNotFoundError:
        return False


# ── FASTQ-copy-only launcher (runs not matching DEEPCRISP_ANALYSIS_MATCH) ────

def copy_fastqs_only(fc_id: str, fcpath: str, nanalysis_path: str) -> int:
    """
    Copy FASTQs from the MiSeq BCLConvert output to nanalysis_path without
    running any downstream analysis. Mirrors the logic in modules/copy_fastqs.nf.
    Returns 0 on success, 1 on failure.
    """
    logging.info(f"FASTQ copy only for {fc_id}")
    logging.info(f"  src  : {fcpath}/Analysis/.../BCLConvert/fastq/")
    logging.info(f"  dest : {nanalysis_path}")

    cmd = (
        f"mkdir -p '{nanalysis_path}'; "
        f"fastq_src=$(find '{fcpath}/Analysis' -type d -name 'fastq' -path '*/BCLConvert/*' 2>/dev/null | head -1); "
        f"if [[ -z \"$fastq_src\" ]]; then echo 'ERROR: BCLConvert fastq dir not found'; exit 1; fi; "
        f"n=$(ls \"$fastq_src\"/*.fastq.gz 2>/dev/null | wc -l); "
        f"if [[ $n -eq 0 ]]; then echo 'ERROR: No .fastq.gz files found'; exit 1; fi; "
        f"echo \"Copying $n fastq.gz files → {nanalysis_path}\"; "
        f"cp \"$fastq_src\"/*.fastq.gz '{nanalysis_path}/'; "
        f"echo \"Copy complete: $(ls '{nanalysis_path}'/*.fastq.gz | wc -l) files in destination\""
    )

    rc = call(cmd, shell=True)
    if rc == 0:
        logging.info(f"FASTQ copy completed for {fc_id}")
    else:
        logging.error(f"FASTQ copy FAILED for {fc_id} (exit code {rc})")
    return rc


# ── Pipeline launcher ─────────────────────────────────────────────────────────

def launch_pipeline(fc_id: str, fcpath: str, order_id: str, nanalysis_path: str) -> int:
    """
    Launch the DeepCrisp pipeline and return the exit code.
    -w gives each run its own Nextflow work directory so concurrent runs
    (multiple flowcells discovered in the same hour) don't collide.
    Nextflow creates the work directory automatically — no mkdir needed.
    """
    work_dir = os.path.join(WORK_ROOT, f"{order_id}_{fc_id}")
    nf_log   = f"{NF_LOG_DIR}/{fc_id}_v3.nf.log"

    # cron starts with a bare environment: source /etc/profile to initialise
    # environment modules, and make sure /usr/local/bin (sbatch) is on PATH
    # so Nextflow can submit SLURM jobs.
    cmd = (
        f"source ~/.bash_profile 2>/dev/null; "
        f"source /etc/profile; "
        f"source ~/.bashrc 2>/dev/null; "
        f"PATH=\"/usr/local/bin:$PATH\"; "
        f"'{NEXTFLOW_BIN}' run '{PIPELINE_DIR}/main.nf' "
        f"-w '{work_dir}' "
        f"--order_id '{order_id}' "
        f"--flowcell '{fc_id}' "
        f"--fcpath '{fcpath}' "
        f"--nanalysis_path '{nanalysis_path}' "
        f"--run_copy true "
        f"> '{nf_log}' 2>&1"
    )

    logging.info(f"Launching pipeline for {fc_id} ({order_id})")
    logging.info(f"  fcpath         : {fcpath}")
    logging.info(f"  nanalysis_path : {nanalysis_path}")
    logging.info(f"  log            : {nf_log}")

    return call(cmd, shell=True)


# ── Main ──────────────────────────────────────────────────────────────────────

def main() -> None:
    # Suppress urllib3 SSL warnings (same workaround as original checker)
    requests.packages.urllib3.util.ssl_.DEFAULT_CIPHERS = "ALL:@SECLEVEL=1"
    requests.packages.urllib3.disable_warnings()

    # ── Find new MiSeq runs ────────────────────────────────────────────────
    # Search for Analysis/N/CopyComplete.txt (depth 4), NOT the root
    # CopyComplete.txt (depth 2). The root file is written when BCL files
    # arrive on the server — BCLConvert has not run yet and FASTQs are not
    # ready. Analysis/N/CopyComplete.txt is written after BCLConvert finishes
    # (~45 min later) and signals that FASTQs are ready to use.
    try:
        raw = check_output(
            [FD_BIN, "CopyComplete.txt", MISEQ_ROOT,
             "-d", "4", "--changed-within", f"{SEARCH_HOURS}h",
             "--threads", "1", "--type", "f"],
            stderr=STDOUT,
        ).decode()
    except CalledProcessError as exc:
        logging.error(f"fd search failed: {exc.output.decode()}")
        sys.exit(1)

    # Keep only Analysis/*/CopyComplete.txt paths; skip root-level ones.
    # Derive instrument run dir by going up 3 levels:
    #   .../RUNDIR/Analysis/N/CopyComplete.txt → .../RUNDIR
    seen_paths: set[str] = set()
    instrument_paths = []
    for p in raw.splitlines():
        p = p.strip()
        if not p or "/Analysis/" not in p:
            continue
        fcpath = os.path.dirname(os.path.dirname(os.path.dirname(p)))
        if fcpath not in seen_paths:
            seen_paths.add(fcpath)
            instrument_paths.append(fcpath)

    if not instrument_paths:
        logging.info("No new runs")
        return

    # ── Process each candidate run ─────────────────────────────────────────
    for fcpath in instrument_paths:
        fc_id = fc_id_from_path(fcpath)

        if already_processed(fc_id, LOGFILE):
            logging.info(f"Skipping {fc_id} — already in log")
            continue

        # Query LIMS
        info = fetch_lims_run_info(fc_id)
        if info is None:
            logging.warning(f"Skipping {fc_id} — LIMS lookup failed")
            continue

        if "Targeted Deep" not in (info["order_type"] or ""):
            logging.info(f"Skipping {fc_id} — order type is '{info['order_type']}' (not Targeted Deep Seq)")
            continue

        order_id       = info["order_id"]
        nanalysis_path = info["nanalysis_path"]

        if not order_id:
            logging.warning(f"Skipping {fc_id} — could not determine Order ID from LIMS")
            continue
        if not nanalysis_path:
            logging.warning(f"Skipping {fc_id} — could not determine nanalysis_path from LIMS")
            continue

        is_ge = ANALYSIS_MATCH in (nanalysis_path or "")
        logging.info(
            f"Discovered {fc_id} | order: {order_id} | dest: {nanalysis_path} | "
            f"{'full pipeline' if is_ge else 'FASTQ copy only'}"
        )

        if is_ge:
            # Full DeepCrisp analysis — emails handled by main.nf via sendMail()
            rc = launch_pipeline(fc_id, fcpath, order_id, nanalysis_path)
            if rc == 0:
                logging.info(f"Pipeline completed successfully for {fc_id}")
            else:
                logging.error(f"Pipeline FAILED for {fc_id} (exit code {rc})")
        else:
            # Other Targeted Deep Seq runs — copy FASTQs only, no analysis
            rc = copy_fastqs_only(fc_id, fcpath, nanalysis_path)


if __name__ == "__main__":
    main()
