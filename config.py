r"""
Site settings for DeepCrisp v2, read from environment variables.

Nothing site-specific lives in the code. Set these before running
(for example in a file you `source` from cron):

    DEEPCRISP_TOOLS_DIR        folder holding these scripts (default: this folder)
    DEEPCRISP_RESULTS_DIR      parent folder for per-run results     (default: ./results)
    DEEPCRISP_LOG_DIR          folder for checker.log / orders_done.txt (default: ./logs)
    DEEPCRISP_SUBMISSION_DIR   folder holding DeepSeqSubmission_*{order}*.csv sheets
    DEEPCRISP_FASTQ_ROOT       folder the checker scans for new runs
    DEEPCRISP_CRISPY_REFERENCE CRISpy reference sheet (CRISpy is skipped if unset)
    DEEPCRISP_NOTIFY_EMAIL     address for SLURM job emails (optional)
    DEEPCRISP_ORDER_ID_REGEX   pattern of LIMS order IDs in folder names (default: [A-Z]+-\d+)
    DEEPCRISP_SLURM_PARTITION / DEEPCRISP_SLURM_ACCOUNT / DEEPCRISP_SLURM_QOS  (optional)
    LIMS_URL, LIMS_API_TOKEN   LIMS REST API base URL and token (see lims_.py)
"""

import os

_here = os.path.dirname(os.path.abspath(__file__))

TOOLS_DIR = os.environ.get("DEEPCRISP_TOOLS_DIR", _here)
RESULTS_DIR = os.environ.get("DEEPCRISP_RESULTS_DIR", os.path.abspath("results"))
LOG_DIR = os.environ.get("DEEPCRISP_LOG_DIR", os.path.abspath("logs"))
SUBMISSION_DIR = os.environ.get("DEEPCRISP_SUBMISSION_DIR", os.path.abspath("."))
FASTQ_ROOT = os.environ.get("DEEPCRISP_FASTQ_ROOT", "")
CRISPY_REFERENCE = os.environ.get("DEEPCRISP_CRISPY_REFERENCE", "")
NOTIFY_EMAIL = os.environ.get("DEEPCRISP_NOTIFY_EMAIL", "")
ORDER_ID_REGEX = os.environ.get("DEEPCRISP_ORDER_ID_REGEX", r"[A-Z]+-\d+")

CHECKER_LOG = os.path.join(LOG_DIR, "checker.log")
DONE_FILE = os.path.join(LOG_DIR, "orders_done.txt")
COLORFILE = os.path.join(TOOLS_DIR, "deep_crisp.txt")


def slurm_header():
    """Optional #SBATCH lines for site-specific partition/account/QOS/email."""
    lines = []
    for opt, var in (("partition", "DEEPCRISP_SLURM_PARTITION"),
                     ("account", "DEEPCRISP_SLURM_ACCOUNT"),
                     ("qos", "DEEPCRISP_SLURM_QOS")):
        if os.environ.get(var):
            lines.append(f"#SBATCH --{opt}={os.environ[var]}")
    if NOTIFY_EMAIL:
        lines.append("#SBATCH --mail-type=BEGIN,END,FAIL")
        lines.append(f"#SBATCH --mail-user={NOTIFY_EMAIL}")
    return "\n".join(lines)


os.makedirs(LOG_DIR, exist_ok=True)
