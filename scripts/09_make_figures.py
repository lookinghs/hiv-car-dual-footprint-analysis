"""Render light-theme SVG figures from the real-data analysis tables."""

from __future__ import annotations

import csv
import html
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import ensure_out, root_dir  # noqa: E402

SUBS = ["B", "C", "CRF01_AE", "CRF07_BC", "CRF08_BC"]
INK = "#1f2937"
MUTED = "#6b7280"
GRID = "#e5e7eb"
BLUE = "#2563eb"
RED = "#dc2626"
TEAL = "#0d9488"


def rows(path: str) -> list[dict]:
    return list(csv.DictReader(open(path, encoding="utf-8")))


def esc(s: str) -> str:
    return html.escape(str(s))


def svg_start(w: int, h: int, title: str) -> list[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">',
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        f'<text x="24" y="34" font-family="Arial,sans-serif" font-size="18" font-weight="700" fill="{INK}">{esc(title)}</text>',
    ]


def save(name: str, lines: list[str], outdir: str) -> None:
    lines.append("</svg>")
    with open(os.path.join(outdir, name), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


def fig_entropy(outdir: str, data: str) -> None:
    entropy = rows(os.path.join(data, "epitope", "entropy_by_subtype.csv"))
    vals = {}
    for r in entropy:
        vals[(r["subtype"], r["epitope"])] = float(r["shannon_entropy_bits"])
    # subtype-specific means from all key-site rows
    means = {}
    for s in SUBS:
        for e in ["m36.4", "mD1.22"]:
            v = [float(r["shannon_entropy_bits"]) for r in entropy
                 if r["subtype"] == s and r["epitope"] == e]
            means[(s, e)] = sum(v) / len(v)
    out = svg_start(720, 330, "Figure 1. Key-site entropy by subtype")
    x0, y0, cw, ch = 150, 80, 100, 52
    out.append(f'<text x="{x0}" y="68" font-size="13" fill="{MUTED}">m36.4 (CD4i)</text>')
    out.append(f'<text x="{x0+cw+40}" y="68" font-size="13" fill="{MUTED}">mD1.22 (CD4bs)</text>')
    for i, s in enumerate(SUBS):
        y = y0 + i * ch
        out.append(f'<text x="24" y="{y+32}" font-size="13" fill="{INK}">{esc(s)}</text>')
        for j, e in enumerate(["m36.4", "mD1.22"]):
            x = x0 + j * (cw + 40)
            v = means[(s, e)]
            fill = "#dbeafe" if v < 0.35 else "#bfdbfe" if v < 0.5 else "#93c5fd" if v < 0.7 else "#60a5fa"
            out.append(f'<rect x="{x}" y="{y}" width="{cw}" height="{ch-6}" rx="4" fill="{fill}"/>')
            out.append(f'<text x="{x+cw/2}" y="{y+29}" text-anchor="middle" font-size="14" font-weight="700" fill="{INK}">{v:.3f}</text>')
    out.append(f'<text x="150" y="310" font-size="12" fill="{MUTED}">Mean Shannon entropy (bits) across configured key residues; gaps excluded.</text>')
    save("fig1_entropy.svg", out, outdir)


def fig_coverage(outdir: str, data: str) -> None:
    cov = {(r["subtype"], r["epitope"]): r
           for r in rows(os.path.join(data, "epitope", "coverage_by_subtype.csv"))}
    dual = {r["subtype"]: r for r in rows(os.path.join(data, "epitope", "dual_epitope_completeness.csv"))}
    out = svg_start(760, 380, "Figure 2. Consensus-based epitope coverage")
    x0, base, w, h = 90, 310, 620, 220
    out.append(f'<line x1="{x0}" y1="{base}" x2="{x0+w}" y2="{base}" stroke="{GRID}"/>')
    for tick in [0, 0.1, 0.2, 0.3, 0.4, 0.5]:
        y = base - tick / 0.5 * h
        out.append(f'<line x1="{x0}" y1="{y:.1f}" x2="{x0+w}" y2="{y:.1f}" stroke="{GRID}"/>')
        out.append(f'<text x="{x0-8}" y="{y+4:.1f}" text-anchor="end" font-size="11" fill="{MUTED}">{tick:.1f}</text>')
    series = [("m36.4", BLUE), ("mD1.22", TEAL), ("dual", RED)]
    for si, (key, color) in enumerate(series):
        for i, s in enumerate(SUBS):
            v = (float(dual[s]["dual_consensus_rate"]) if key == "dual"
                 else float(cov[(s, key)]["consensus_match_rate"]))
            bw = 26
            x = x0 + 45 + i * 115 + si * bw
            bh = v / 0.5 * h
            out.append(f'<rect x="{x}" y="{base-bh:.1f}" width="{bw-4}" height="{bh:.1f}" fill="{color}" opacity="0.85"/>')
    for i, s in enumerate(SUBS):
        out.append(f'<text x="{x0+45+i*115+35}" y="{base+20}" text-anchor="middle" font-size="12" fill="{INK}">{esc(s)}</text>')
    legend = [("m36.4", BLUE), ("mD1.22", TEAL), ("dual", RED)]
    for i, (lab, color) in enumerate(legend):
        x = 90 + i * 150
        out.append(f'<rect x="{x}" y="350" width="12" height="12" fill="{color}"/>')
        out.append(f'<text x="{x+18}" y="361" font-size="12" fill="{INK}">{lab}</text>')
    save("fig2_coverage.svg", out, outdir)


def fig_glyco(outdir: str, data: str) -> None:
    gly = {r["subtype"]: r for r in rows(os.path.join(data, "glycosylation", "glycosylation_by_subtype.csv"))}
    out = svg_start(760, 360, "Figure 3. Glycosylation hotspot prevalence")
    x0, base, w, h = 90, 290, 620, 200
    out.append(f'<line x1="{x0}" y1="{base}" x2="{x0+w}" y2="{base}" stroke="{GRID}"/>')
    for tick in [0, 0.25, 0.5, 0.75, 1.0]:
        y = base - tick * h
        out.append(f'<line x1="{x0}" y1="{y:.1f}" x2="{x0+w}" y2="{y:.1f}" stroke="{GRID}"/>')
        out.append(f'<text x="{x0-8}" y="{y+4:.1f}" text-anchor="end" font-size="11" fill="{MUTED}">{tick:.2f}</text>')
    for i, s in enumerate(SUBS):
        x = x0 + 45 + i * 115
        for j, (key, color) in enumerate([("N276_present_rate", BLUE), ("N332_or_N334_present_rate", TEAL)]):
            v = float(gly[s][key])
            bh = v * h
            bw = 30
            bx = x + j * bw
            out.append(f'<rect x="{bx}" y="{base-bh:.1f}" width="{bw-4}" height="{bh:.1f}" fill="{color}" opacity="0.85"/>')
        out.append(f'<text x="{x+25}" y="{base+20}" text-anchor="middle" font-size="12" fill="{INK}">{esc(s)}</text>')
    out.append(f'<rect x="90" y="330" width="12" height="12" fill="{BLUE}"/><text x="108" y="341" font-size="12" fill="{INK}">N276</text>')
    out.append(f'<rect x="200" y="330" width="12" height="12" fill="{TEAL}"/><text x="218" y="341" font-size="12" fill="{INK}">N332/N334</text>')
    save("fig3_glycosylation.svg", out, outdir)


def fig_escape(outdir: str, data: str) -> None:
    esc_rows = [r for r in rows(os.path.join(data, "escape", "escape_rank.csv"))
                if r["epitope"] == "m36.4" and r["dms_cost"]]
    out = svg_start(760, 420, "Figure 4. Natural frequency vs DMS cost at m36.4 sites")
    x0, y0, w, h = 80, 70, 620, 290
    out.append(f'<rect x="{x0}" y="{y0}" width="{w}" height="{h}" fill="#ffffff" stroke="{GRID}"/>')
    for i in range(6):
        x = x0 + i / 5 * w
        out.append(f'<text x="{x:.1f}" y="{y0+h+18}" text-anchor="middle" font-size="11" fill="{MUTED}">{i/5:.1f}</text>')
    for i in range(6):
        y = y0 + h - i / 5 * h
        out.append(f'<text x="{x0-8}" y="{y+4:.1f}" text-anchor="end" font-size="11" fill="{MUTED}">{i}</text>')
    out.append(f'<text x="{x0+w/2}" y="405" text-anchor="middle" font-size="12" fill="{MUTED}">Natural frequency in subtype</text>')
    out.append(f'<text x="22" y="{y0+h/2}" transform="rotate(-90 22 {y0+h/2})" text-anchor="middle" font-size="12" fill="{MUTED}">DMS cost (log2 units)</text>')
    colors = dict(zip(SUBS, ["#1d4ed8", "#b45309", "#047857", "#7c3aed", "#be123c"]))
    for r in esc_rows:
        f = min(1.0, float(r["natural_frequency"]))
        c = min(5.0, float(r["dms_cost"]))
        x = x0 + f * w
        y = y0 + h - c / 5 * h
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.6" fill="{colors[r["subtype"]]}" opacity="0.55"/>')
    for i, s in enumerate(SUBS):
        x = x0 + 12 + i * 120
        out.append(f'<circle cx="{x}" cy="86" r="4" fill="{colors[s]}"/>')
        out.append(f'<text x="{x+8}" y="90" font-size="11" fill="{INK}">{esc(s)}</text>')
    save("fig4_escape.svg", out, outdir)


def main() -> None:
    data = os.path.join(ensure_out("real"),)
    figdir = os.path.join(data, "figures")
    os.makedirs(figdir, exist_ok=True)
    fig_entropy(figdir, data)
    fig_coverage(figdir, data)
    fig_glyco(figdir, data)
    fig_escape(figdir, data)
    print(f"figures -> {figdir}")


if __name__ == "__main__":
    main()
