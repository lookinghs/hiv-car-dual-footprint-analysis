"""Shared utilities for the HIV-1 CAR dual-epitope analysis pipeline.

Only the Python standard library is required. All coordinates are HXB2 gp160
amino-acid positions. Input alignments must be protein gapped FASTA whose
reference record (id starts with the configured reference prefix) is ungapped;
its residue index is then used as the HXB2 column map.
"""

from __future__ import annotations

import csv
import json
import math
import os
import re
from collections import Counter, OrderedDict
from math import comb


def root_dir() -> str:
    return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load_config(path: str | None = None) -> dict:
    path = path or os.path.join(root_dir(), "config.json")
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def read_fasta(path: str) -> "OrderedDict[str, str]":
    records: "OrderedDict[str, str]" = OrderedDict()
    header = None
    chunks: list[str] = []
    with open(path, encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records[header] = "".join(chunks)
                header = line[1:].strip()
                chunks = []
            else:
                chunks.append(line.upper())
    if header is not None:
        records[header] = "".join(chunks)
    return records


def write_fasta(records: dict, path: str) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for header, seq in records.items():
            fh.write(">" + header + "\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


def write_csv(path: str, fieldnames: list[str], rows: list[dict]) -> None:
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def read_csv(path: str) -> list[dict]:
    if not os.path.exists(path):
        return []
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def split_header(header: str) -> dict:
    parts = header.split("|")
    keys = ["subtype", "accession", "year", "country", "patient"]
    out = {k: "" for k in keys}
    for i, k in enumerate(keys):
        if i < len(parts):
            out[k] = parts[i].strip()
    return out


def subtype_of(header: str, cfg: dict) -> str | None:
    if header.upper().startswith(cfg["reference_id_prefix"].upper()):
        return None
    raw = split_header(header)["subtype"].upper()
    return cfg.get("subtype_aliases", {}).get(raw, raw)


def build_hxb2_map(records: dict, cfg: dict) -> dict[int, int]:
    """Return {HXB2_position: alignment_column_index (0-based)}.

    The reference may itself be gapped (LANL alignments contain insertions
    relative to HXB2). Each non-gap character in the reference advances the
    HXB2 position by one; gaps are skipped.
    """
    prefix = cfg["reference_id_prefix"].upper()
    ref_header = next((h for h in records if h.upper().startswith(prefix)), None)
    if ref_header is None:
        raise ValueError("No HXB2 reference record found in input alignment")
    ref = records[ref_header]
    mapping: dict[int, int] = {}
    pos = 0
    for col, aa in enumerate(ref):
        if aa != "-":
            pos += 1
            mapping[pos] = col
    if not mapping:
        raise ValueError("HXB2 reference contains no residues")
    return mapping


def residue_at(seq: str, pos: int, mapping: dict[int, int]) -> str:
    col = mapping.get(pos)
    if col is None or col >= len(seq):
        return "-"
    return seq[col]


def shannon_entropy(counts: Counter) -> float:
    """Shannon entropy in bits; gaps are excluded from the denominator."""
    valid = {aa: n for aa, n in counts.items() if aa != "-"}
    total = sum(valid.values())
    if total == 0:
        return 0.0
    return -sum((n / total) * math.log2(n / total) for n in valid.values() if n)


def fisher_exact_2x2(a: int, b: int, c: int, d: int) -> float:
    """Two-sided Fisher exact test for [[a,b],[c,d]]."""
    n = a + b + c + d
    r1, r2 = a + b, c + d
    c1, c2 = a + c, b + d
    if r1 == 0 or r2 == 0 or c1 == 0 or c2 == 0:
        return 1.0

    def prob(x: int) -> float:
        if x < 0 or x > r1 or (c1 - x) < 0 or (c1 - x) > r2:
            return 0.0
        return comb(r1, x) * comb(r2, c1 - x) / comb(n, c1)

    p_obs = prob(a)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    return min(1.0, sum(prob(x) for x in range(lo, hi + 1) if prob(x) <= p_obs * (1 + 1e-12)))


def bh_adjust(pvalues: list[float]) -> list[float]:
    m = len(pvalues)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda i: pvalues[i])
    q = [1.0] * m
    prev = 1.0
    for rank in range(m, 0, -1):
        idx = order[rank - 1]
        prev = min(prev, pvalues[idx] * m / rank)
        q[idx] = prev
    return q


def n_glycosylation_sites(seq: str) -> list[int]:
    """1-based sequence positions of N-X-S/T motifs (X != P)."""
    sites = []
    for i in range(len(seq) - 2):
        if seq[i] == "N" and seq[i + 1] != "P" and seq[i + 2] in "ST":
            sites.append(i + 1)
    return sites


def ensure_out(*parts: str) -> str:
    path = os.path.join(root_dir(), "outputs", *parts)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    return path
