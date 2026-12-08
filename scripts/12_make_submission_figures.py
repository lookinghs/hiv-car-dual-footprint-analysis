"""Generate submission-ready figures (PDF + PNG 300 dpi + SVG) for Virology Journal.

Statistical annotation policy
------------------------------
Fig 1  Shannon entropy: one entropy value per configured site, computed from
       n_valid sequences. No within-site replicate exists, so a sampling-error
       bar cannot be estimated. Error bars are SD across configured sites and
       are explicitly labelled as between-site dispersion, not sampling error.
       n (sequences) is printed under every subtype label.
Fig 2  Consensus-match completeness is a binomial proportion k/n. Error bars
       are Wilson 95% confidence intervals computed from the raw counts.
Fig 3  N276 and N332/N334 retention are binomial proportions k/n. Error bars
       are Wilson 95% confidence intervals computed from the raw counts.
Fig 4  Natural frequency vs DMS cost is a scatter of individual variants;
       there are no replicates, so no error bars apply. The panel states n.

Output: manuscript_en/figures/fig{1..4}_submission.{pdf,png,svg}
Fonts are embedded in PDF; PNG is 300 dpi at final size.
"""

from __future__ import annotations

import csv
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import root_dir  # noqa: E402

SUBS = ["B", "C", "CRF01_AE", "CRF07_BC", "CRF08_BC"]
SUB_LABEL = ["B", "C", "CRF01_AE", "CRF07_BC", "CRF08_BC"]
PALETTE = {"m36.4": "#2C7BB6", "mD1.22": "#D7191C", "dual": "#1A9641"}
GLY_PALETTE = {"N276": "#2C7BB6", "N332/N334": "#FDAE61"}
SUB_COLORS = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#8c564b"]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8,
    "axes.labelsize": 9,
    "axes.titlesize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "pdf.fonttype": 42,          # embed TrueType fonts
    "ps.fonttype": 42,
    "svg.fonttype": "path",      # embed glyph outlines in SVG
    "axes.linewidth": 0.8,
})


def rows(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def wilson_ci(k, n, z=1.96):
    """Wilson score interval for a binomial proportion."""
    p = k / n
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, centre - half), min(1.0, centre + half)


def nlabel(n):
    return f"{n:,}"


def setup_axes(ax, ylabel, ymax=None):
    ax.set_ylabel(ylabel)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="#E5E7EB", linewidth=0.6)
    ax.set_axisbelow(True)
    if ymax is not None:
        ax.set_ylim(0, ymax)


def save(fig, stem, outdir):
    for ext in ("pdf", "png", "svg"):
        path = os.path.join(outdir, f"{stem}.{ext}")
        if ext == "png":
            fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
        else:
            fig.savefig(path, bbox_inches="tight", facecolor="white")
        print(f"  {path}")
    plt.close(fig)


def fig1_entropy(data, outdir):
    src = rows(os.path.join(data, "epitope", "entropy_by_subtype.csv"))
    means, sds, ns = {}, {}, {}
    for s in SUBS:
        for epi in ("m36.4", "mD1.22"):
            rr = [r for r in src if r["subtype"] == s and r["epitope"] == epi]
            vals = [float(r["shannon_entropy_bits"]) for r in rr]
            means[(s, epi)] = sum(vals) / len(vals)
            sds[(s, epi)] = math.sqrt(sum((v - means[(s, epi)]) ** 2 for v in vals) / (len(vals) - 1))
            ns[s] = max(int(r["n_valid"]) for r in rr)

    fig, ax = plt.subplots(figsize=(7.0, 3.4))
    x = list(range(len(SUBS)))
    w = 0.34
    for j, epi in enumerate(("m36.4", "mD1.22")):
        pos = [i - w / 2 + j * w for i in x]
        heights = [means[(s, epi)] for s in SUBS]
        err = [sds[(s, epi)] for s in SUBS]
        ax.bar(pos, heights, w, yerr=err, capsize=2.5, color=PALETTE[epi],
               edgecolor="white", linewidth=0.5, label=epi)
        for xi, h, e in zip(pos, heights, err):
            ax.text(xi, h + e + 0.03, f"{h:.2f}", ha="center", va="bottom", fontsize=6.5)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{lab}\nn={nlabel(ns[s])}" for lab, s in zip(SUB_LABEL, SUBS)])
    setup_axes(ax, "Mean Shannon entropy (bits)", ymax=1.55)
    ax.legend(frameon=False, loc="upper right", ncol=2)
    ax.set_title("Key-site entropy by subtype (error bars: SD across configured sites)",
                 loc="left", fontsize=8)
    save(fig, "fig1_entropy_submission", outdir)


def fig2_coverage(data, outdir):
    cov = {(r["subtype"], r["epitope"]): r
           for r in rows(os.path.join(data, "epitope", "coverage_by_subtype.csv"))}
    dual = {r["subtype"]: r for r in rows(os.path.join(data, "epitope", "dual_epitope_completeness.csv"))}

    fig, ax = plt.subplots(figsize=(7.0, 3.4))
    x = list(range(len(SUBS)))
    w = 0.25
    series = [("m36.4", PALETTE["m36.4"]), ("mD1.22", PALETTE["mD1.22"]), ("dual", PALETTE["dual"])]
    for j, (key, col) in enumerate(series):
        pos = [i - w + j * w for i in x]
        heights, lower, upper = [], [], []
        for s in SUBS:
            if key == "dual":
                r = dual[s]
                k, n = int(r["both_epitopes_match_consensus"]), int(r["n_sequences"])
            else:
                r = cov[(s, key)]
                k, n = int(r["all_key_sites_match_consensus"]), int(r["n_sequences"])
            lo, hi = wilson_ci(k, n)
            heights.append(k / n)
            lower.append(k / n - lo)
            upper.append(hi - k / n)
        ax.bar(pos, heights, w, yerr=[lower, upper], capsize=2.5, color=col,
               edgecolor="white", linewidth=0.5, label=key)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{lab}\nn={nlabel(int(dual[s]['n_sequences']))}"
                        for lab, s in zip(SUB_LABEL, SUBS)])
    setup_axes(ax, "Exact consensus completeness (proportion)", ymax=0.55)
    ax.legend(frameon=False, loc="upper right", ncol=3)
    ax.set_title("Exact consensus completeness (error bars: Wilson 95% CI)",
                 loc="left", fontsize=8)
    save(fig, "fig2_coverage_submission", outdir)


def fig3_glyco(data, outdir):
    gly = {r["subtype"]: r for r in rows(os.path.join(data, "glycosylation", "glycosylation_by_subtype.csv"))}
    fig, ax = plt.subplots(figsize=(7.0, 3.4))
    x = list(range(len(SUBS)))
    w = 0.34
    for j, (key, col) in enumerate((("N276", GLY_PALETTE["N276"]),
                                    ("N332/N334", GLY_PALETTE["N332/N334"]))):
        pos = [i - w / 2 + j * w for i in x]
        heights, lower, upper = [], [], []
        ckey = "N276_present_rate" if key == "N276" else "N332_or_N334_present_rate"
        for s in SUBS:
            r = gly[s]
            n = int(r["n_sequences"])
            k = round(float(r[ckey]) * n)   # rates reported to 4 dp; invert to count
            lo, hi = wilson_ci(k, n)
            heights.append(k / n)
            lower.append(k / n - lo)
            upper.append(hi - k / n)
        ax.bar(pos, heights, w, yerr=[lower, upper], capsize=2.5, color=col,
               edgecolor="white", linewidth=0.5, label=key)
        for xi, h in zip(pos, heights):
            ax.text(xi, h + 0.03, f"{h:.2f}", ha="center", va="bottom", fontsize=6.5)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{lab}\nn={nlabel(int(gly[s]['n_sequences']))}"
                        for lab, s in zip(SUB_LABEL, SUBS)])
    setup_axes(ax, "Proportion of sequences retaining site", ymax=1.22)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.16), ncol=2)
    ax.set_title("Glycosylation hotspot retention (error bars: Wilson 95% CI)",
                 loc="left", fontsize=8)
    save(fig, "fig3_glycosylation_submission", outdir)


def fig4_escape(data, outdir):
    src = [r for r in rows(os.path.join(data, "escape", "escape_rank.csv"))
           if r["epitope"] == "m36.4" and r["dms_cost"]]
    fig, ax = plt.subplots(figsize=(6.6, 4.4))
    for c, s in zip(SUB_COLORS, SUBS):
        rr = [r for r in src if r["subtype"] == s]
        ax.scatter([float(r["natural_frequency"]) for r in rr],
                   [float(r["dms_cost"]) for r in rr],
                   s=14, alpha=0.65, color=c, edgecolors="none", label=s)
    ax.set_xlabel("Natural frequency in subtype")
    ax.set_ylabel("DMS replication fitness cost (log$_{2}$ units)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(color="#E5E7EB", linewidth=0.6)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="upper left", ncol=5, fontsize=7)
    n_sites = len(set(r["hxb2_position"] for r in src))
    n_residues = len(set(r["mutant_aa"] for r in src))
    ax.text(0.98, 0.03,
            f"n = {len(src)} subtype-variant entries\n"
            f"{n_sites} configured sites, {n_residues} distinct mutant residues\n"
            f"No replicates: no error bars apply",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=7,
            bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#CBD5E1", lw=0.6))
    ax.set_title("Natural frequency vs fitness cost at m36.4 sites", loc="left", fontsize=9)
    save(fig, "fig4_escape_submission", outdir)


def main():
    data = os.path.join(root_dir(), "outputs", "real")
    outdir = os.path.join(root_dir(), "manuscript_en", "figures")
    os.makedirs(outdir, exist_ok=True)
    print("Generating submission figures into", outdir)
    fig1_entropy(data, outdir)
    fig2_coverage(data, outdir)
    fig3_glyco(data, outdir)
    fig4_escape(data, outdir)


if __name__ == "__main__":
    main()
