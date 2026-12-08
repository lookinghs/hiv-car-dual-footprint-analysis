#!/usr/bin/env python3
"""Upload the archive package to Zenodo (sandbox by default; use --production).

Usage:
  export ZENODO_TOKEN="..."
  python3 upload_to_zenodo.py                          # sandbox, new deposition
  python3 upload_to_zenodo.py --production             # real Zenodo, new deposition
  python3 upload_to_zenodo.py --production --record 24711015  # new version of record

Creating a deposition and uploading files is automated. PUBLISHING is deliberately
left to the final optional step (--publish) so the author can review metadata first.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import urllib.parse
import urllib.request

FILES = [
    "cleaned_alignment_5838seq_plus_HXB2ref.faa",
    "per_sequence_accession_list.csv",
    "china_origin_subset_596seq_plus_ref.faa",
    "qc_report_full.csv",
]

METADATA = {
    "title": (
        "Cleaned gp160 alignment and per-sequence accession list for a "
        "dual-target HIV-1 CAR cross-subtype in-silico analysis"
    ),
    "creators": [
        {"name": "Liu, Xinchao"},
        {"name": "Ruan, Guiren"},
        {"name": "Cong, Yang"},
        {"name": "Wang, Huanling"},
    ],
    "description": (
        "<p>Quality-controlled HIV-1 gp160 protein alignment (5,838 viral "
        "sequences plus the HXB2 reference) and a per-sequence accession list, "
        "derived from the 2025 Los Alamos HIV Sequence Database filtered ENV "
        "alignment. The data support cross-subtype conservation, N-glycosylation "
        "and genetic-accessibility analysis of a dual-target CAR designed around "
        "the m36.4 (CD4-induced) and mD1.22 (CD4-binding-site) Env-binding "
        "modules. Associated code: "
        "https://github.com/lookinghs/hiv-car-dual-footprint-analysis (v1.0).</p>"
    ),
    "license": "cc-by-4.0",
    "upload_type": "dataset",
    "access_right": "open",
    "keywords": ["HIV-1", "gp160", "CAR-T", "m36.4", "mD1.22",
                 "alignment", "accession list", "subtype"],
    "related_identifiers": [{
        "identifier": "10.5281/zenodo.24711015",
        "relation": "isVersionOf",
        "scheme": "doi",
    }],
}


def api(host: str, path: str, method: str = "GET", token: str | None = None,
        data: bytes | None = None, content_type: str | None = None):
    url = f"https://{host}/api{path}"
    req = urllib.request.Request(url, data=data, method=method)
    if token:
        req.add_header("Authorization", f"Bearer {token}")
    if content_type:
        req.add_header("Content-Type", content_type)
    try:
        with urllib.request.urlopen(req, timeout=120) as resp:
            body = resp.read().decode("utf-8")
            return resp.status, json.loads(body) if body else None
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode("utf-8", errors="replace")
        print(f"HTTP {exc.code} on {method} {url}\n{detail[:1000]}", file=sys.stderr)
        raise


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--production", action="store_true", help="use zenodo.org (default: sandbox.zenodo.org)")
    ap.add_argument("--record", help="existing Zenodo record ID to create a new version of")
    ap.add_argument("--publish", action="store_true", help="publish after upload (irreversible)")
    args = ap.parse_args()

    token = os.environ.get("ZENODO_TOKEN")
    if not token:
        sys.exit("Set ZENODO_TOKEN first (Zenodo PAT with deposit:write scope).")

    host = "zenodo.org" if args.production else "sandbox.zenodo.org"
    here = os.path.dirname(os.path.abspath(__file__))
    for name in FILES:
        if not os.path.exists(os.path.join(here, name)):
            sys.exit(f"Missing file: {name}")

    if args.record:
        status, snapshot = api(host, f"/depositions/{args.record}/actions/newversion",
                               "POST", token)
        url = snapshot["links"]["latest_draft"].replace(f"https://{host}/api", "")
        status, dep = api(host, url, "GET", token)
        print(f"Created new version draft: {dep['id']}")
    else:
        status, dep = api(host, "/depositions/", "POST", token,
                          json.dumps({"metadata": METADATA}).encode(), "application/json")
        print(f"Created deposition: {dep['id']}")

    bucket = dep["links"]["bucket"]
    for name in FILES:
        path = os.path.join(here, name)
        digest = sha256(path)
        with open(path, "rb") as fh:
            payload = fh.read()
        req = urllib.request.Request(f"{bucket}/{urllib.parse.quote(name)}",
                                     data=payload, method="PUT")
        req.add_header("Authorization", f"Bearer {token}")
        req.add_header("Content-Type", "application/octet-stream")
        with urllib.request.urlopen(req, timeout=300) as resp:
            result = json.loads(resp.read().decode())
        ok = result.get("checksum", "").endswith(digest)
        print(f"  uploaded {name} ({len(payload):,} bytes) checksum={'OK' if ok else 'MISMATCH'}")

    print(f"Draft URL: https://{'zenodo.org' if args.production else 'sandbox.zenodo.org'}/deposit/{dep['id']}")
    print("Review metadata in the web UI, then publish there or re-run with --publish.")
    if args.publish:
        status, published = api(host, f"/depositions/{dep['id']}/actions/publish", "POST", token)
        print(f"PUBLISHED DOI: {published['doi']}")
        print(f"Landing page: {published['links']['html']}")


if __name__ == "__main__":
    main()
