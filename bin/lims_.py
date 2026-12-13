"""
Minimal LIMS REST helpers used by DeepCrisp.

Connection details come from environment variables, never from the code:

    LIMS_URL        Base URL of the NGS module of your LIMS REST API
                    (e.g. https://lims.example.org/api/ngs)
    LIMS_API_TOKEN  API token sent in the request header
    LIMS_TOKEN_HEADER  (optional) header name for the token; default x-zan-apitoken
"""

import os

import requests


def _config():
    base = os.environ.get("LIMS_URL")
    token = os.environ.get("LIMS_API_TOKEN")
    if not base or not token:
        raise RuntimeError(
            "LIMS lookup needs LIMS_URL and LIMS_API_TOKEN set in the environment. "
            "Pass the values explicitly (e.g. --submission_sheet, --fastq_dir, --machine) "
            "to run without LIMS."
        )
    header = os.environ.get("LIMS_TOKEN_HEADER", "x-zan-apitoken")
    return base.rstrip("/"), {header: token, "Accept": "application/json"}


def _get(path):
    base, headers = _config()
    url = f"{base}/{path}"
    response = requests.get(url, headers=headers, timeout=60)
    if response.status_code != 200:
        raise RuntimeError(f"LIMS HTTP {response.status_code} for {url}")
    return response.json()


def get_fastqPath(flowcell_id):
    data = _get(f"flowcells/{flowcell_id}")
    return data['resultPaths'][0]


def flowcell_name(order_id):
    """
    Get flowcell ID from a sequencing-order ID
    """
    data = _get(f"requests/{order_id}/flowcells")
    machine_flowcells = [str(data[0]['machineMode']['label'])]
    for f in data:
        machine_flowcells.append(str(f['ngsCellId']))
    return machine_flowcells[1]


def machine_type(flowcell_id):
    data = _get(f"flowcells/{flowcell_id}")
    return data['machineType']['label']


def flowcellToOrderID(flowcell_id):
    data = _get(f"flowcells/{flowcell_id}")
    return data['resultPaths'][0].split('/')[-3]


def get_projectType(request_id):
    data = _get(f"requests/{request_id}")
    return data['ngsProjectType']['label']
