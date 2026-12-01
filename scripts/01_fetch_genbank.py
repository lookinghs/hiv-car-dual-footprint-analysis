"""Fetch public HIV-1 env gp160 sequences from GenBank (NCBI E-utilities).

Primary source for formal analysis should be the LANL curated/filtered gp160
protein alignments (see README). This script provides the GenBank supplement
and a reproducible metadata trail. No human-identifiable data are requested.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_config, root_dir  # noqa: E402

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
SUBTYPE_TERMS = {
    "B": '"subtype B" OR "HIV-1 B"',
    "C": '"subtype C" OR "HIV-1 C"',
    "CRF01_AE": '"CRF01_AE" OR "01_AE"',
    "CRF07_BC": '"CRF07_BC" OR "07_BC"',
    "CRF08_BC": '"CRF08_BC" OR "08_BC"',
}


def build_term(subtype: str) -> str:
    stub = SUBTYPE_TERMS.get(subtype, f'"{subtype}"')
    return (f'txid11676[Organism:exp] AND (env OR gp160 OR "envelope glycoprotein") '
            f'AND ({stub}) AND (China[All Fields] OR Chinese[All Fields])')


def _get(url: str, timeout: int = 60) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "hiv-car-epitope/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def esearch(term: str, retmax: int, email: str) -> list[str]:
    params = urllib.parse.urlencode({
        "db": "nuccore", "term": term, "retmax": retmax, "retmode": "json",
        "tool": "hiv_car_epitope", "email": email, "sort": "relevance",
    })
    payload = json.loads(_get(f"{EUTILS}/esearch.fcgi?{params}"))
    return payload.get("esearchresult", {}).get("idlist", [])


def efetch(ids: list[str], email: str) -> list[dict]:
    if not ids:
        return []
    params = urllib.parse.urlencode({
        "db": "nuccore", "id": ",".join(ids), "rettype": "gb", "retmode": "xml",
        "tool": "hiv_car_epitope", "email": email,
    })
    xml = _get(f"{EUTILS}/efetch.fcgi?{params}", timeout=180)
    root = ET.fromstring(xml)
    records = []
    for node in root.findall(".//GBSeq"):
        def text(tag: str) -> str:
            el = node.find(tag)
            return (el.text or "").strip() if el is not None else ""

        record = {
            "accession": text("GBSeq_accession-version"),
            "definition": text("GBSeq_definition"),
            "sequence": "".join(text("GBSeq_sequence").split()),
            "keywords": ";".join((e.text or "") for e in node.findall(".//GBSeq_keyword")),
            "journal": text("GBSeq_journalref"),
        }
        for feat in node.findall(".//GBFeature"):
            quals = {}
            for q in feat.findall(".//GBQualifier"):
                name = q.findtext("GBQualifier_name") or ""
                value = q.findtext("GBQualifier_value") or ""
                quals.setdefault(name, value)
            if "env" in quals.get("gene", "").lower() or "envelope" in quals.get("product", "").lower():
                record["env_product"] = quals.get("product", "")
                if quals.get("translation"):
                    record["translation"] = "".join(quals["translation"].split())
                break
        records.append(record)
    return records


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--email", required=True, help="Contact email required by NCBI")
    parser.add_argument("--per-subtype", type=int, default=150)
    parser.add_argument("--dry-run", action="store_true", help="Print queries only")
    parser.add_argument("--config", default=None)
    args = parser.parse_args()

    cfg = load_config(args.config)
    for subtype in cfg["subtypes"]:
        term = build_term(subtype)
        if args.dry_run:
            print(f"[{subtype}] {term}")
            continue
        ids = esearch(term, args.per_subtype, args.email)
        time.sleep(0.4)
        records = efetch(ids, args.email)
        outdir = os.path.join(root_dir(), "data", "raw")
        os.makedirs(outdir, exist_ok=True)
        fasta = os.path.join(outdir, f"{subtype}.fasta")
        meta = os.path.join(outdir, f"{subtype}_metadata.tsv")
        with open(fasta, "w", encoding="utf-8") as fh, open(meta, "w", encoding="utf-8") as mf:
            mf.write("accession\tdefinition\tkeywords\tjournal\tenv_product\n")
            for rec in records:
                header = f"{subtype}|{rec['accession']}|NA|China|NA"
                seq = rec.get("translation") or rec["sequence"]
                fh.write(f">{header}\n{seq}\n")
                mf.write("\t".join([
                    rec["accession"], rec["definition"].replace("\t", " "),
                    rec["keywords"], rec["journal"], rec.get("env_product", ""),
                ]) + "\n")
        print(f"[{subtype}] fetched {len(records)} records -> {fasta}")
        time.sleep(0.4)


if __name__ == "__main__":
    main()
