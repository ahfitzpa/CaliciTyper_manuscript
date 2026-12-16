#!/usr/bin/env python3
"""Figures for the CaliciTyper benchmarking manuscript.

Reads only benchmark outputs; writes PNG + PDF into figures/. Run via
benchmarking/slurm/regen_figures.sh (SLURM), not on a login node.

Figure design follows two models:
  * the tool-by-target dot heatmap and the threshold panel with a table
    beneath, after Figs 3 and 4 of the HLA genotyping benchmark (BMC Genomics
    2023, PMC10170851);
  * the pairwise-distance frequency distributions with cluster cut-offs
    marked, after the 2 x SD framework of Chhabra et al. 2019, which
    Zhao et al. 2024 reuse for sapovirus.

    python make_figures.py --out-dir ../figures
"""
from __future__ import annotations

import argparse
import itertools
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch, Rectangle
from matplotlib.ticker import FuncFormatter
from Bio import AlignIO, SeqIO

# The tool is a dependency, not a sibling directory: `import calicityper`
# resolves through the environment. Only two things are still read from the
# tool checkout -- its reference alignments, for the distance distributions in
# Fig. 4 -- and $CALICITYPER_REPO overrides where that is.
ROOT = Path(__file__).resolve().parents[2]
REPO = Path(os.environ.get("CALICITYPER_REPO", ROOT.parent / "CaliciTyper"))
RUNS = Path(os.environ.get("CALICITYPER_BENCH", ROOT))
OUTPUTS = Path(os.environ.get("CALICITYPER_BENCH_OUT", RUNS / "outputs"))
BENCH070 = RUNS / "data" / "benchmarking_wip_0.7.0" / "results"
# The scored tables, which are deposited as benchmarking-datasets-<version>
# rather than kept in git. benchmarking/README.md maps every manuscript claim
# to the file here that produced it.
BENCH = OUTPUTS
SAPO = BENCH / "benchmark_sapovirus"
DEV = RUNS / "data" / "rivm_genogroup_dev"

# ggsci journal palettes, read out of ggsci 5.2.0 (ggsci_db) rather than retyped.
PALETTES = {
    "bmj": ["#2A6EBB", "#F0AB00", "#C50084", "#7D5CC6", "#E37222",
            "#69BE28", "#00B2A9", "#CD202C", "#747678"],
    "jama": ["#374E55", "#DF8F44", "#00A1D5", "#B24745", "#79AF97", "#6A6599", "#80796B"],
    "nejm": ["#BC3C29", "#0072B5", "#E18727", "#20854E", "#7876B1", "#6F99AD", "#FFDC91"],
}
PALETTE = os.environ.get("PALETTE", "bmj").lower()
if PALETTE not in PALETTES:
    raise SystemExit(f"PALETTE must be one of {sorted(PALETTES)}")
P = PALETTES[PALETTE]
# Categorical series take the palette IN ORDER, as scale_colour_bmj() does:
# picking favourites out of the middle of a journal palette produces a figure
# that is not recognisably that palette.
C_TOOL, C_RIVM, C_ZHAO = P[0], P[1], P[2]
# Outcome colours are also palette members, chosen for their meaning: the
# BMJ palette ends in a red and a grey, which suit "discordant" and
# "untypeable". Other palettes have no grey, so one is taken from their end.
if PALETTE == "bmj":
    C_OK, C_WRONG, C_UNTYPED = P[0], P[7], P[8]        # blue, red, grey
    C_MID, C_INK, C_NEUTRAL = P[1], "#2B2B2B", "#D9DBDC"
elif PALETTE == "jama":
    C_OK, C_WRONG, C_UNTYPED = P[0], P[3], P[6]
    C_MID, C_INK, C_NEUTRAL = P[1], P[0], "#D9DBDC"
else:
    C_OK, C_WRONG, C_UNTYPED = P[1], P[0], "#B4B8BB"
    C_MID, C_INK, C_NEUTRAL = P[2], "#2B2B2B", "#D9DBDC"

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 150, "savefig.bbox": "tight", "axes.titlesize": 9,
                     "axes.titleweight": "bold", "legend.frameon": False,
                     "axes.labelcolor": C_INK, "text.color": C_INK,
                     "axes.edgecolor": "#8C9196", "xtick.color": C_INK, "ytick.color": C_INK})


def save(fig, out_dir, name):
    for ext in ("png", "pdf"):
        fig.savefig(Path(out_dir) / f"{name}.{ext}")
    plt.close(fig)
    print(f"  wrote {name}.png/.pdf")


def panel(ax, letter):
    label = f"({letter.strip('()').lower()})"
    ax.text(-0.14, 1.06, label, transform=ax.transAxes, fontsize=11, fontweight="bold",
            va="bottom", ha="right")


def axis_break(ax, axis="y"):
    """Mark a truncated axis with the conventional pair of slashes.

    A bar chart whose baseline is not zero exaggerates small differences, and
    several panels here have to start above zero because every value sits in
    the top few percent. Marking the break says so on the figure itself rather
    than only in the caption, where it is easy to miss.
    """
    kw = dict(transform=ax.transAxes, color=ax.spines["left"].get_edgecolor(),
              clip_on=False, lw=0.9)
    d = 0.012
    if axis == "y":
        for y in (0.012, 0.030):
            ax.plot((-d, +d), (y - d, y + d), **kw)
    else:
        for x in (0.012, 0.030):
            ax.plot((x - d, x + d), (-d, +d), **kw)


def pdist_matrix(codes):
    """Uncorrected pairwise p-distance with pairwise deletion of gaps."""
    n = len(codes)
    D = np.full((n, n), np.nan)
    for i, j in itertools.combinations(range(n), 2):
        a, b = codes[i], codes[j]
        both = (a < 4) & (b < 4)
        m = int(both.sum())
        if m >= 50:
            D[i, j] = D[j, i] = float((a[both] != b[both]).sum()) / m
    return D


def _load_insilico_pcr():
    """Load in silico PCR summary and accuracy sweep tables if present."""
    s_path = OUTPUTS / "insilico_pcr_summary.tsv"
    w_path = OUTPUTS / "amplicon_accuracy_sweep.tsv"
    if not (s_path.exists() and w_path.exists()):
        return None, None
    return pd.read_csv(s_path, sep="\t"), pd.read_csv(w_path, sep="\t")


def _assay_target_levels(virus, target_region):
    reg = str(target_region)
    if virus == "sapovirus":
        return ["orf1"] if "RdRp" in reg else ["orf2"]
    if "dual" in reg.lower() or ("ORF1" in reg and "ORF2" in reg):
        return ["orf1", "orf2", "dual", "gii4_variant"]
    if "ORF1" in reg:
        return ["orf1"]
    return ["orf2", "gii4_variant"]


# ====== Fig 1 (file: figure0_workflow_and_genomes): genome models, amplicon map & visual workflow
def figure0_workflow_and_genomes(out_dir):
    fig = plt.figure(figsize=(13.6, 9.2))
    gs = fig.add_gridspec(2, 1, height_ratios=[0.96, 1.38], hspace=0.14)

    # --- Panel A: To-scale Norovirus vs Sapovirus genome architecture & amplicon targets ---
    ax = fig.add_subplot(gs[0])
    ax.set_xlim(-1.25, 7.85)
    ax.set_ylim(-0.55, 5.10)
    ax.axis("off")

    def box(ax_, x, y, w, h, fc, ec="#2B2B2B", lw=0.9, ls="-", hatch=None,
            label="", fs=7.2, tc="white", bold=True, alpha=0.95, text_pill=False):
        p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.015,rounding_size=0.06",
                           facecolor=fc, edgecolor=ec, linewidth=lw, linestyle=ls,
                           hatch=hatch, alpha=alpha, zorder=3)
        ax_.add_patch(p)
        if label:
            tb = dict(boxstyle="round,pad=0.14", fc=fc, ec="none", alpha=0.92) if text_pill else None
            ax_.text(x + w / 2, y + h / 2, label, ha="center", va="center",
                     fontsize=fs, color=tc, fontweight="bold" if bold else "normal",
                     bbox=tb, zorder=5)

    c_var = P[3] if len(P) > 3 else "#7D5CC6"
    c_sav = P[6] if len(P) > 6 else "#00B2A9"

    # Norovirus (~7.5 kb): exact 1 unit = 1 kb coordinates (0.0 to 7.5)
    y_nov = 3.85
    ax.text(-1.18, y_nov + 0.30, "Norovirus\n(~7.5 kb)", ha="left", va="center",
            fontsize=8.8, fontweight="bold", color=C_INK)
    box(ax, 0.00, y_nov, 3.75, 0.58, "#EEF1F4", ec="#555555", label="ORF1: NS1\u2013NS6", tc=C_INK, fs=7.6, bold=False)
    box(ax, 3.75, y_nov, 1.35, 0.58, C_RIVM, ec=C_INK, hatch="///", label="NS7 (RdRp)", tc="#1F1F1F", fs=7.4, text_pill=True)
    box(ax, 5.10, y_nov + 0.08, 0.68, 0.58, C_TOOL, ec=C_INK, label="VP1 S", fs=7.2)
    box(ax, 5.78, y_nov + 0.08, 0.44, 0.58, c_var, ec=C_INK, hatch="...", label="P2\nA\u2013G", fs=6.5, text_pill=True)
    box(ax, 6.22, y_nov + 0.08, 0.48, 0.58, C_TOOL, ec=C_INK, label="P1", fs=7.2)
    box(ax, 6.70, y_nov, 0.80, 0.58, "#D9DBDC", ec="#555555", label="ORF3\nVP2", tc=C_INK, fs=6.9, bold=False)

    # ORF1/ORF2 junction band (4.8-5.6 kb) with non-overlapping top labels
    hot_nov = Rectangle((4.80, y_nov - 0.14), 0.75, 0.90, facecolor=C_WRONG, edgecolor=C_WRONG,
                        alpha=0.14, ls="--", lw=0.9, zorder=1)
    ax.add_patch(hot_nov)
    ax.text(4.80, y_nov + 0.82, "ORF1/ORF2 junction (4.8\u20135.6 kb)", ha="right", va="bottom",
            fontsize=7.0, color=C_WRONG, fontweight="bold")
    ax.plot([4.80, 5.10], [y_nov + 0.80, y_nov + 0.72], color=C_WRONG, lw=0.7, zorder=2)
    ax.text(5.92, y_nov + 0.82, "ORF2 (VP1 capsid)", ha="center", va="bottom",
            fontsize=7.2, color=C_TOOL, fontweight="bold")

    # Norovirus surveillance amplicon tracks spaced cleanly on 4 rows (zero overlap)
    # Row 1: RegA (left), RegC (middle), RegD (right)
    for x0, x1, yy, lab, col, lstyle, ha, tx in [
        (4.30, 4.63, 3.45, "RegA (327 bp)",              C_RIVM, "-",  "right",  4.24),
        (5.08, 5.42, 3.45, "RegC (344 bp)",              C_TOOL, "-",  "left",   5.48),
        (6.40, 6.66, 3.45, "RegD (253 bp)",              c_var,  ":",  "left",   6.72),
        # Row 2: RegB & RT-qPCR (86-98 bp)
        (4.82, 5.04, 3.08, "RegB (213 bp)",              C_RIVM, "--", "right",  4.76),
        (5.01, 5.10, 3.08, "RT-qPCR (86\u201398 bp)",    "#555555", "-", "left", 5.16),
        # Row 3: Dual ORF1/2 PolCap
        (4.82, 5.42, 2.70, "Dual PolCap (570/579 bp)",   C_ZHAO, "-.", "left",   5.48),
        # Row 4: FullDual
        (4.30, 6.66, 2.38, "FullDual JV12Y/CapC (2,433 bp)", C_ZHAO, "-", "center", 5.48),
    ]:
        ax.plot([x0, x1], [yy, yy], color=col, lw=2.8, ls=lstyle, solid_capstyle="butt", zorder=4)
        if ha == "center":
            ax.text(tx, yy - 0.11, lab, ha="center", va="top", fontsize=6.8, color=C_INK, fontweight="bold")
        else:
            ax.text(tx, yy, lab, ha=ha, va="center", fontsize=6.8, color=C_INK, fontweight="bold")

    # Sapovirus (~7.4 kb): exact 1 unit = 1 kb coordinates (0.0 to 7.4)
    y_sav = 0.84
    ax.text(-1.18, y_sav + 0.29, "Sapovirus\n(~7.4 kb)", ha="left", va="center",
            fontsize=8.8, fontweight="bold", color=C_INK)
    box(ax, 0.00, y_sav, 3.25, 0.58, "#EEF1F4", ec="#555555", label="ORF1: NS1\u2013NS5", tc=C_INK, fs=7.6, bold=False)
    box(ax, 3.25, y_sav, 0.50, 0.58, "#D9DBDC", ec="#555555", label="NS6", tc=C_INK, fs=7.0, bold=False)
    box(ax, 3.75, y_sav, 1.45, 0.58, C_RIVM, ec=C_INK, hatch="///", label="NS7 (RdRp)", tc="#1F1F1F", fs=7.4, text_pill=True)
    box(ax, 5.20, y_sav, 1.65, 0.58, C_TOOL, ec=C_INK, label="VP1 (in-frame ORF1)", fs=7.4)
    box(ax, 6.85, y_sav, 0.55, 0.58, "#D9DBDC", ec="#555555", label="ORF2\nVP2", tc=C_INK, fs=6.7, bold=False)

    hot_sav = Rectangle((4.80, y_sav - 0.14), 0.70, 0.84, facecolor=C_WRONG, edgecolor=C_WRONG,
                        alpha=0.14, ls="--", lw=0.9, zorder=1)
    ax.add_patch(hot_sav)
    ax.text(5.15, y_sav + 0.76, "Intra-ORF1 NS7/VP1 junction (4.8\u20135.5 kb)", ha="center", va="bottom",
            fontsize=7.0, color=C_WRONG, fontweight="bold")

    # Sapovirus amplicons cleanly labelled on opposite sides
    ax.plot([4.32, 4.64], [0.44, 0.44], color=C_RIVM, lw=2.8, ls="--", solid_capstyle="butt", zorder=4)
    ax.text(4.24, 0.44, "JV33/SR80 RdRp (320 bp)", ha="right", va="center", fontsize=6.8, color=C_INK, fontweight="bold")
    ax.plot([5.18, 5.62], [0.44, 0.44], color=c_sav, lw=2.8, ls="-", solid_capstyle="butt", zorder=4)
    ax.text(5.70, 0.44, "Okada SLV VP1 (434 bp)", ha="left", va="center", fontsize=6.8, color=C_INK, fontweight="bold")

    # Exact kb scale bar (0 to 7.5 kb)
    ax.plot([0.00, 7.50], [-0.08, -0.08], color="#555555", lw=1.0)
    for kb in range(0, 8):
        ax.plot([kb, kb], [-0.16, 0.00], color="#555555", lw=0.9)
        ax.text(kb, -0.24, f"{kb} kb", ha="center", va="top", fontsize=7.0, color="#444444")

    ax.set_title("Genus-specific genome organisation, recombination junctions and diagnostic amplicon targets",
                 fontsize=9.6, fontweight="bold", pad=6)
    ax.text(-0.015, 1.02, "(a)", transform=ax.transAxes, fontsize=11.5, fontweight="bold", va="bottom", ha="right")

    # --- Panel B: 3-column visual pipeline (Input -> Modules -> Visual Data Output Preview) ---
    axb = fig.add_subplot(gs[1])
    axb.set_xlim(0.0, 14.0)
    axb.set_ylim(0.0, 6.2)
    axb.axis("off")

    def arrow(x0, y0, x1, y1, ls="-", col="#444444", label="", lx=None, ly=None):
        arr = FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>,head_length=4.5,head_width=2.6",
                              color=col, lw=1.15, linestyle=ls, zorder=2)
        axb.add_patch(arr)
        if label:
            tx = (x0 + x1) / 2 if lx is None else lx
            ty = (y0 + y1) / 2 if ly is None else ly
            axb.text(tx, ty, label, ha="center", va="center", fontsize=6.1,
                     color=col, fontweight="bold",
                     bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.95), zorder=5)

    def mod_card(x, y, w, h, title, lines, ec, title_bg, title_tc="white"):
        box(axb, x, y, w, h, "#FFFFFF", ec=ec, lw=1.3, label="", alpha=1.0)
        box(axb, x, y + h - 0.34, w, 0.34, title_bg, ec=ec, lw=0.8, label=title, fs=7.0, tc=title_tc)
        body = "\n".join(lines)
        axb.text(x + 0.12, y + (h - 0.34) / 2, body, ha="left", va="center",
                 fontsize=6.25, color=C_INK, linespacing=1.35, zorder=4)

    # Column header pills
    for cx, cw, clab in [(0.10, 2.55, "1. Input & Genogrouping"),
                         (3.38, 4.45, "2. Modular CLI Analysis"),
                         (8.28, 5.62, "3. Visual Summary of Data Outputs")]:
        box(axb, cx, 5.76, cw, 0.34, "#EEF1F4", ec="#C0C6CC", lw=0.8, label=clab, fs=7.4, tc=C_INK)

    # ---- Column 1: Input & Genogroup Assignment ----
    box(axb, 0.10, 4.30, 2.55, 1.24, "#F7F9FB", ec=C_INK, lw=1.2,
        label="Consensus FASTA\n(assembled contigs / amplicons)\nLength check: >=100 nt IUPAC",
        tc=C_INK, fs=6.4, bold=False)
    box(axb, 0.10, 2.55, 2.55, 1.28, "#EBF2FA", ec=C_TOOL, lw=1.2,
        label="Genogroup Assignment\nBLASTn (87 curated genomes)\nPinned -dbsize 452925\nHit >=100 nt & e <= 1e-5",
        tc=C_INK, fs=6.3, bold=False)
    arrow(1.38, 4.28, 1.38, 3.86, label="Pass", lx=1.70, ly=4.08)

    box(axb, 0.10, 1.48, 2.55, 0.68, "#FDF2F2", ec=C_WRONG, lw=1.0, ls="--",
        label="<100 nt / no hit -> unassigned\nNon-GI/GII NoV* -> genogroup only",
        tc=C_WRONG, fs=5.8, bold=False)
    arrow(1.38, 2.53, 1.38, 2.19, ls="--", col=C_WRONG, label="Fail / Out", lx=1.88, ly=2.37)

    box(axb, 0.10, 0.18, 2.55, 1.02, "#F7F8FA", ec="#666666", lw=0.9, ls=":",
        label="Standalone Inputs\nrecomb: >=5 kb genomes (<=5% N)\nantigenic: NoV GII VP1 AA / CDS\n(*--type-all-groups for GIII\u2013GX)",
        tc=C_INK, fs=5.85, bold=False)

    # ---- Column 2: Four crisp non-overlapping module cards ----
    mod_card(3.38, 4.38, 4.45, 1.16,
             "calicityper type (NoV GI/GII) + novel",
             ["MAFFT + Tamura\u2013Nei (TN93) NJ (>=70% boot, >=170 RdRp / >=200 VP1)",
              "Dual type + NoV immunotype (A\u2013L) + missing-ref warning",
              "Below threshold -> IQ-TREE ML patristic novelty screen"],
             ec=C_TOOL, title_bg=C_TOOL)

    mod_card(3.38, 3.00, 4.45, 1.16,
             "calicityper type (SaV, default) + VP1 novel",
             ["Nearest-neighbour p-distance (VP1 <0.161; RdRp <0.266)",
              "Dual Genotype[P-type] + 95% Wilson CI & 2nd-type margin",
              "Above cut-off -> untypeable (VP1 novel flag; RdRp novelty off)"],
             ec=C_RIVM, title_bg=C_RIVM, title_tc="#1F1F1F")

    mod_card(3.38, 1.60, 4.45, 1.16,
             "calicityper recomb (NoV / SaV, >=5 kb)",
             ["7 OpenRDP methods (Bonferroni p<0.05, 250 nt merge)",
              "Genus junction: NoV ORF1/ORF2 vs SaV intra-ORF1 NS7/VP1",
              "Evidence tiers: strong / likely / possible / weak / none"],
             ec=C_ZHAO, title_bg=C_ZHAO)

    mod_card(3.38, 0.18, 4.45, 1.18,
             "calicityper antigenic (NoV GII VP1, optional)",
             ["NoV GII 6-mer check (>=0.30); 540-aa Sydney_2012 anchor",
              "Sites A\u2013G & F/I, loop indels, BLOSUM62 score (sequence-only)",
              "Alert (>=18 aa & >=2 of A/D/E/G) -> --export-novel-pdimer"],
             ec=c_var, title_bg=c_var)

    # Clean routing arrows from Col 1 -> Col 2 inside open white gutter (x=2.65..3.38)
    arrow(2.67, 3.45, 3.35, 4.86, col=C_TOOL, label="NoV\nGI/GII", lx=3.01, ly=4.18)
    arrow(2.67, 3.16, 3.35, 3.55, col=C_RIVM, label="SaV", lx=3.01, ly=3.36)
    arrow(2.67, 0.90, 3.35, 2.12, ls=":", col="#555555")
    arrow(2.67, 0.60, 3.35, 0.74, ls=":", col="#555555")

    # ---- Column 3: Visual Representation of Actual Data Outputs ----
    # 3A: Mini TSV Table preview (top, y=3.18..5.54)
    box(axb, 8.28, 3.18, 5.62, 2.36, "#FFFFFF", ec=C_TOOL, lw=1.2, label="", alpha=1.0)
    box(axb, 8.28, 5.20, 5.62, 0.34, C_TOOL, ec=C_TOOL, lw=0.8,
        label="Primary Typing Table (results.tsv: 1 row per sequence)", fs=6.9, tc="white")

    # Table column headers
    col_x = [8.38, 9.38, 10.94, 12.02]
    col_h = ["Query", "Dual type", "Support / CI", "Status & key note"]
    axb.add_patch(Rectangle((8.32, 4.86), 5.54, 0.30, facecolor="#EDF2F7", edgecolor="none", zorder=3))
    for cx, ch in zip(col_x, col_h):
        axb.text(cx, 5.01, ch, ha="left", va="center", fontsize=6.1, fontweight="bold", color=C_INK, zorder=4)

    # 4 realistic example rows with coloured status badges
    tsv_rows = [
        ("S1 (NoV)",  "GII.4_Sydney[P16]", "100% / 100%", "PASS",   C_OK,    "Imm G (evolving)"),
        ("S2 (NoV)",  "GII.4_Sydney*",     "80% (91.7%)", "WARN",   C_RIVM,  "ref_missing_risk"),
        ("S3 (SaV)",  "GI.1[P1]",          "CI 0.02\u20130.04", "PASS", C_OK,  "2nd: GI.P6 (0.25)"),
        ("S4 (Frag)", "unassigned",        "42% / 140nt", "REJECT", C_WRONG, "-> novel screen"),
    ]
    for ri, (q, dt, sp, badge, bcol, note) in enumerate(tsv_rows):
        ry = 4.56 - ri * 0.38
        if ri % 2 == 1:
            axb.add_patch(Rectangle((8.32, ry - 0.16), 5.54, 0.34, facecolor="#F9FAFB", edgecolor="none", zorder=2))
        axb.text(col_x[0], ry, q,  ha="left", va="center", fontsize=5.9, color=C_INK, fontweight="bold", zorder=4)
        axb.text(col_x[1], ry, dt, ha="left", va="center", fontsize=5.85, color=C_INK, zorder=4)
        axb.text(col_x[2], ry, sp, ha="left", va="center", fontsize=5.65, color="#444444", zorder=4)
        btc = "#1F1F1F" if bcol == C_RIVM else "white"
        box(axb, col_x[3], ry - 0.11, 0.56, 0.22, bcol, ec="none", lw=0.0, label=badge, fs=5.1, tc=btc)
        axb.text(col_x[3] + 0.62, ry, note, ha="left", va="center", fontsize=5.55, color="#333333", zorder=4)

    # 3B: Visual Recombination Event Output Card (middle, y=1.82..2.98)
    box(axb, 8.28, 1.82, 5.62, 1.16, "#FFFFFF", ec=C_ZHAO, lw=1.2, label="", alpha=1.0)
    box(axb, 8.28, 2.66, 5.62, 0.32, C_ZHAO, ec=C_ZHAO, lw=0.8,
        label="Recombination Screen (recomb.tsv: screening aid)", fs=6.8, tc="white")
    gy = 2.24
    box(axb, 8.44, gy, 2.20, 0.26, C_RIVM, ec=C_INK, lw=0.7, label="Parent A: ORF1 (NoV GII.P16)", fs=5.7, tc="#1F1F1F")
    box(axb, 10.68, gy, 1.72, 0.26, C_TOOL, ec=C_INK, lw=0.7, label="Parent B: ORF2 (NoV GII.4)", fs=5.7, tc="white")
    axb.plot([10.66, 10.66], [gy - 0.08, gy + 0.34], color=C_WRONG, ls="--", lw=1.4, zorder=5)
    box(axb, 12.56, gy, 1.20, 0.26, C_ZHAO, ec=C_INK, lw=0.7, label="STRONG (5/7)", fs=5.7, tc="white")
    axb.text(8.44, 1.96, "Breakpoint: 5,085 nt (ORF1/ORF2 junction)   |   Action: confirm via flanking ML phylogeny",
             ha="left", va="center", fontsize=5.75, color="#333333", zorder=4)

    # 3C: Visual NoV GII.4 Antigenic-Site Strip + Audit Provenance Footer (bottom, y=0.14..1.62)
    box(axb, 8.28, 0.56, 5.62, 1.06, "#FFFFFF", ec=c_var, lw=1.2, label="", alpha=1.0)
    box(axb, 8.28, 1.30, 5.62, 0.32, c_var, ec=c_var, lw=0.8,
        label="NoV GII.4 Epitope Annotation (antigenic.tsv: sequence-only)", fs=6.7, tc="white")
    ey = 0.94
    box(axb, 8.44, ey, 3.74, 0.22, "#EEF1F4", ec="#777777", lw=0.7, label="", alpha=1.0)
    for ex_off, elab, ecol in [(0.72, "F", "#747678"), (1.48, "A", C_ZHAO), (1.88, "C", C_ZHAO),
                               (2.28, "G", C_ZHAO), (2.68, "D", C_ZHAO), (3.08, "E", C_ZHAO), (3.44, "I", "#747678")]:
        box(axb, 8.44 + ex_off, ey, 0.22, 0.22, ecol, ec="none", lw=0.0, label=elab, fs=5.2, tc="white")
    box(axb, 12.34, ey, 1.42, 0.22, c_var, ec=C_INK, lw=0.6, label="ALERT (25 aa, 5/5)", fs=5.4, tc="white")
    axb.text(8.44, 0.70, "226\u2013520 aa P-dimer FASTA exported   |   Non-phenotypic: requires experimental confirmation",
             ha="left", va="center", fontsize=5.65, color="#333333", zorder=4)

    # Compact Provenance Ribbon at bottom right
    box(axb, 8.28, 0.14, 5.62, 0.30, "#2B2B2B", ec=C_INK, lw=0.8,
        label="Outputs: TSV | JSON | Bokeh HTML | *.provenance.json (SHA-256 v0.8.1, seeds, flags)",
        fs=5.95, tc="white")

    # Clean horizontal arrows Col 2 -> Col 3 (no crossing!)
    arrow(7.86, 4.92, 8.25, 4.72, col=C_TOOL)
    arrow(7.86, 3.58, 8.25, 3.86, col=C_RIVM)
    arrow(7.86, 2.18, 8.25, 2.38, col=C_ZHAO)
    arrow(7.86, 0.78, 8.25, 1.04, col=c_var)

    axb.set_title("CaliciTyper classification workflow, quality thresholds and visual output summary",
                  fontsize=9.6, fontweight="bold", pad=6)
    axb.text(-0.015, 1.01, "(b)", transform=axb.transAxes, fontsize=11.5, fontweight="bold", va="bottom", ha="right")

    save(fig, out_dir, "figure0_workflow_and_genomes")


# ====== Fig 4 (file: figure7_amplicon_accuracy): multi-assay in silico PCR + min-sites heatmap + Region C
def figure_amplicons(out_dir):
    f = BENCH / "benchmark_zenodo" / "zenodo_comparison.csv"
    if not f.exists():
        print(f"  SKIP: {f} missing")
        return
    c = pd.read_csv(f).fillna("")
    s = c[c.expected_genotype != ""].copy()
    s["typed"] = ~s.called_genotype.isin(["", "unassigned"])
    s["ok"] = s.called_genotype == s.expected_genotype
    s["acc"] = s.accepted == "accepted"

    pcr_meta, pcr_sweep = _load_insilico_pcr()
    has_pcr = pcr_meta is not None and pcr_sweep is not None and len(pcr_sweep) > 0

    if has_pcr:
        fig, axes_grid = plt.subplots(2, 2, figsize=(12.2, 7.6),
                                      gridspec_kw={"height_ratios": [1.05, 1.0],
                                                   "width_ratios": [1.12, 1.15],
                                                   "hspace": 0.40, "wspace": 0.44})
        ax_pcr = axes_grid[0, 0]
        ax_hm = axes_grid[0, 1]
        ax_gen = axes_grid[1, 0]
        ax_sup = axes_grid[1, 1]

        # Panel A: 44 amplified non-qPCR assays across 5,658 non-reference genomes (trimmed, min-sites 170)
        sw = pcr_sweep[(pcr_sweep.amplicon_mode == "trimmed") & (pcr_sweep.min_sites == 170)].copy()
        sw = sw.merge(pcr_meta[["assay_id", "virus", "target_region", "expected_bp",
                                "n_amplified_all", "median_trimmed_nt"]], on="assay_id", how="inner")
        sw = sw[sw.n_amplified_all > 0].copy()
        keep = []
        for r in sw.itertuples():
            lvls = _assay_target_levels(r.virus, r.target_region)
            if r.level not in lvls or r.n_eligible == 0:
                continue
            if r.level == "gii4_variant" and float(r.accepted_call_rate) == 0.0:
                continue
            keep.append(r._asdict())
        pts = pd.DataFrame(keep)
        pts["cr_pct"] = pts["accepted_call_rate"].astype(float) * 100.0
        pts["pr_pct"] = pd.to_numeric(pts["accepted_precision"], errors="coerce") * 100.0

        c_var = P[3] if len(P) > 3 else "#7D5CC6"
        c_sav = P[6] if len(P) > 6 else "#00B2A9"
        series = [
            ("NoV ORF1 (RdRp)", (pts.virus == "norovirus") & (pts.level == "orf1"), C_RIVM, "s", 34),
            ("NoV ORF2 (VP1)", (pts.virus == "norovirus") & (pts.level == "orf2"), C_TOOL, "o", 34),
            ("NoV Dual", (pts.virus == "norovirus") & (pts.level == "dual"), C_ZHAO, "D", 32),
            ("NoV GII.4 variant", (pts.virus == "norovirus") & (pts.level == "gii4_variant"), c_var, "^", 38),
            ("Sapovirus", pts.virus == "sapovirus", c_sav, "*", 85),
        ]
        for label, mask, col, mk, sz in series:
            sub = pts[mask]
            if not len(sub):
                continue
            ax_pcr.scatter(sub.median_trimmed_nt, sub.cr_pct, s=sz, color=col, marker=mk,
                           alpha=0.88, edgecolors="white", linewidths=0.5, label=label, zorder=3)

        ax_pcr.axvline(170, color=C_INK, ls="--", lw=1.0, alpha=0.75, zorder=2)
        ax_pcr.text(176, 8, "170 nt\nmin.", fontsize=7, color=C_INK, va="bottom", ha="left")
        ax_pcr.set_xscale("log")
        ax_pcr.set_xlim(65, 3100)
        ax_pcr.set_xticks([100, 200, 300, 500, 1000, 2000])
        ax_pcr.get_xaxis().set_major_formatter(FuncFormatter(lambda x, _: f"{int(x):,}"))
        ax_pcr.set_ylim(-5, 108)
        ax_pcr.set_xlabel("Median primer-trimmed amplicon length (nt, log scale)")
        ax_pcr.set_ylabel("Accepted call rate (%)")
        ax_pcr.set_title(r"Multi-assay $\mathit{in\text{-}silico}$ PCR (44 assays, min-sites 170)")
        ax_pcr.grid(alpha=0.25)

        ax_pcr.annotate("RegD P2\n(80% NoV GII.4)", xy=(214, 79.8), xytext=(95, 58),
                        fontsize=6.5, color=c_var,
                        arrowprops=dict(arrowstyle="->", color=c_var, lw=0.7, shrinkA=0, shrinkB=3))
        ax_pcr.annotate("RegC Shell\n(54% NoV GII.4)", xy=(302, 53.6), xytext=(220, 32),
                        fontsize=6.5, color=c_var, ha="center",
                        arrowprops=dict(arrowstyle="->", color=c_var, lw=0.7, shrinkA=0, shrinkB=3))
        ax_pcr.annotate("Dual ORF1/2\n(527 nt)", xy=(527, 72.0), xytext=(820, 50),
                        fontsize=6.5, color=C_ZHAO, ha="center",
                        arrowprops=dict(arrowstyle="->", color=C_ZHAO, lw=0.7, shrinkA=0, shrinkB=3))

        passing_pr = pts.loc[pts.cr_pct > 0, "pr_pct"].dropna()
        if len(passing_pr):
            n_pass = pts.loc[pts.cr_pct > 0, "assay_id"].nunique()
            ax_pcr.text(0.98, 0.04,
                        f"Accepted precision: {passing_pr.min():.1f}\u2013{passing_pr.max():.1f}%\n"
                        f"({n_pass} passing assays)",
                        transform=ax_pcr.transAxes, ha="right", va="bottom", fontsize=6.7,
                        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#C8CCD0", alpha=0.95))
        ax_pcr.legend(fontsize=6.1, ncol=2, loc="lower right", bbox_to_anchor=(0.99, 0.19),
                      frameon=True, facecolor="white", framealpha=0.92,
                      handletextpad=0.3, columnspacing=0.6)
        panel(ax_pcr, "A")

        # Panel B: Norovirus --min-sites & primer-trimming heatmap across 10 flagship assays
        flagship = [
            ("NoV_GII_RegB_MON431_MON433",   "orf1", "RegB MON431/433 (172)"),
            ("NoV_GII_RegD_CapD3_CapC",      "orf2", "RegD CapD3/CapC (214)"),
            ("NoV_RegA_JV12Y_JV13I",         "orf1", "RegA JV12Y/JV13I (285)"),
            ("NoV_GI_RegC_G1SK",             "orf2", "RegC G1SK (291)"),
            ("NoV_GII_RegC_G2SK",            "orf2", "RegC G2SK (302)"),
            ("NoV_GI_PolCap_MON432_G1SKR",   "dual", "PolCap GI dual (540)"),
            ("NoV_GII_PolCap_MON431_G2SKR",  "dual", "PolCap GII dual (527)"),
            ("NoV_GII_LongDual_JV12Y_G2SKR", "dual", "LongDual JV12Y (1,067)"),
            ("NoV_GII_LongDual_MON431_CapC", "dual", "LongDual MON431 (1,830)"),
            ("NoV_GII_FullDual_JV12Y_CapC",  "dual", "FullDual JV12Y (2,370)"),
        ]
        col_specs = [
            ("trimmed", 170, "Trim\n170"),
            ("trimmed", 200, "Trim\n200"),
            ("trimmed", 250, "Trim\n250"),
            ("trimmed", 300, "Trim\n300"),
            ("full",    300, "Full\n300"),
        ]
        idx_map = {
            (r.assay_id, r.amplicon_mode, int(r.min_sites), r.level): r
            for r in pcr_sweep.itertuples()
        }
        mat = np.full((len(flagship), len(col_specs)), np.nan)
        precs = []
        for i, (aid, lvl, _) in enumerate(flagship):
            for j, (mode, ms, _) in enumerate(col_specs):
                r = idx_map.get((aid, mode, ms, lvl))
                if r is not None:
                    cr = float(r.accepted_call_rate) * 100.0
                    mat[i, j] = cr
                    if cr > 0 and str(r.accepted_precision) != "NA":
                        try:
                            precs.append(float(r.accepted_precision) * 100.0)
                        except ValueError:
                            pass
        cmap = LinearSegmentedColormap.from_list("bmj_blue", ["#F2F3F4", "#A9C7E8", C_TOOL])
        ax_hm.imshow(mat, aspect="auto", cmap=cmap, vmin=0, vmax=100)
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                val = mat[i, j]
                if np.isnan(val):
                    txt, col = "-", "#777777"
                elif val < 0.05:
                    txt, col = "0", "#666666"
                else:
                    txt = f"{val:.1f}"
                    col = "white" if val >= 62 else C_INK
                ax_hm.text(j, i, txt, ha="center", va="center", fontsize=6.8,
                           fontweight="bold" if val >= 62 else "normal", color=col)
        ax_hm.set_xticks(range(len(col_specs)))
        ax_hm.set_xticklabels([c_[2] for c_ in col_specs], fontsize=7.2)
        ax_hm.set_yticks(range(len(flagship)))
        ax_hm.set_yticklabels([f_[2] for f_ in flagship], fontsize=6.6)
        for spine in ax_hm.spines.values():
            spine.set_visible(False)
        ax_hm.set_xticks(np.arange(-0.5, len(col_specs), 1), minor=True)
        ax_hm.set_yticks(np.arange(-0.5, len(flagship), 1), minor=True)
        ax_hm.grid(which="minor", color="white", linestyle="-", linewidth=1.2)
        ax_hm.tick_params(which="minor", bottom=False, left=False)
        p_note = f" (prec. {min(precs):.1f}\u2013{max(precs):.1f}%)" if precs else ""
        ax_hm.set_title(f"Effect of --min-sites & trimming: call rate %{p_note}", fontsize=8.4)
        panel(ax_hm, "B")
        p_gen, p_sup = "C", "D"
    else:
        fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.6), gridspec_kw={"width_ratios": [1.3, 1.1]})
        ax_gen, ax_sup = axes[0], axes[1]
        p_gen, p_sup = "A", "B"

    ax = ax_gen
    per = (s.groupby("expected_genotype")
             .agg(n=("query", "size"), correct=("ok", "sum")).reset_index())
    per = per[per.n >= 5].copy()
    per["acc"] = per.correct / per.n * 100
    per = per.sort_values("acc")
    bars = ax.barh(per.expected_genotype, per.acc,
                   color=[C_WRONG if a < 90 else C_OK for a in per.acc],
                   edgecolor=C_INK, linewidth=0.5, height=0.68)
    for b, r in zip(bars, per.itertuples()):
        if r.acc < 90:
            b.set_hatch("///")
        ax.text(min(r.acc + 1.5, 101), b.get_y() + b.get_height() / 2, f"n={r.n}",
                va="center", fontsize=6.5)
    ax.set_xlim(0, 118)
    ax.set_xlabel("Correctly typed (%)")
    ax.set_title("Simulated Region C accuracy per genotype ($n\\geq$5)")
    ax.tick_params(axis="y", labelsize=6.5)
    panel(ax, p_gen)

    ax = ax_sup
    sup = pd.to_numeric(s.support, errors="coerce")
    bins = np.arange(0, 105, 5)
    n_ok_acc = int((s.ok & s.acc).sum())
    n_ok_wth = int((s.ok & ~s.acc).sum())
    n_wr_dec = int((~s.ok & s.typed & ~s.acc).sum())
    n_wr_acc = int((~s.ok & s.typed & s.acc).sum())
    ax.hist(sup[s.ok].dropna(), bins=bins, color=C_OK, alpha=0.85, label="Correct", edgecolor="white")
    ax.hist(sup[~s.ok & s.typed].dropna(), bins=bins, color=C_WRONG, alpha=0.95,
            label="Discordant", edgecolor=C_INK, hatch="///")
    ax.axvline(70, color=C_INK, ls="--", lw=1.2, label="70% threshold")
    ax.set_yscale("log")
    ax.set_xlabel("Bootstrap support (%)")
    ax.set_ylabel("Amplicons (log scale)")
    ax.set_title("Simulated Region C bootstrap separation (n=1,057)")
    ax.legend(fontsize=7.2, loc="upper left")
    ax.text(0.03, 0.62,
            f"Accepted: {n_ok_acc}/{n_ok_acc + n_wr_acc} (99.9% prec.)\n"
            f"Withheld: {n_ok_wth} correct, {n_wr_dec} wrong",
            transform=ax.transAxes, ha="left", va="top", fontsize=6.9,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#C8CCD0", alpha=0.92))
    panel(ax, p_sup)

    if not has_pcr:
        fig.tight_layout()
    save(fig, out_dir, "figure7_amplicon_accuracy")


# ============================= Fig S1: norovirus vs RIVM (secondary comparison)
def figure1(out_dir):
    f = BENCH070 / "rivm_comparison_all_0.7.0.csv"
    if not f.exists():
        print(f"  SKIP: {f} missing")
        return
    d = pd.read_csv(f)
    d = d[d.region != "Genogroup (norovirus only)"].reset_index(drop=True)
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.2), gridspec_kw={"width_ratios": [1.5, 1.2, 1]})

    ax, x, w = axes[0], np.arange(len(d)), 0.26
    for i, (m, c, h) in enumerate((("precision", C_TOOL, ""), ("recall", C_RIVM, "///"), ("f1", C_ZHAO, "..."))):
        ax.bar(x + (i - 1) * w, d[m], w, label="F1" if m == "f1" else m.capitalize(),
               color=c, hatch=h, edgecolor=C_INK, linewidth=0.5)
    ax.set_xticks(x)
    ax.set_xticklabels([r.replace(" ", "\n") for r in d.region], fontsize=8)
    ax.set_ylim(85, 100)
    ax.set_yticks([85, 90, 95, 100])
    ax.set_ylabel("Concordance with RIVM (%)")
    ax.set_title("Agreement by typing level")
    ax.legend(ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=7.5)
    ax.grid(axis="y", alpha=0.25)
    axis_break(ax)
    panel(ax, "A")

    ax = axes[1]
    ax.barh(x, d.both_assigned, color=C_NEUTRAL, edgecolor=C_INK, lw=0.5, hatch="///", label="Typed by both")
    ax.barh(x, d.both_assigned * d.agree_of_both / 100, color=C_TOOL, edgecolor=C_INK, lw=0.5, label="Concordant")
    ax.set_yticks(x)
    ax.set_yticklabels([r.replace(" ", "\n") for r in d.region], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Sequences")
    ax.set_title("Sequences typed and concordant")
    ax.legend(fontsize=8, loc="lower right")
    for i, r in d.iterrows():
        ax.text(r.both_assigned * 1.01, i, f"{r.agree_of_both:.1f}%", va="center", fontsize=7.5)
    panel(ax, "B")

    ax = axes[2]
    ax.bar(x - 0.18, d.rivm_only, 0.36, color=C_RIVM, hatch="///", edgecolor=C_INK, lw=0.5, label="RIVM only")
    ax.bar(x + 0.18, d.calicityper_only, 0.36, color=C_TOOL, edgecolor=C_INK, lw=0.5, label="CaliciTyper only")
    ax.set_xticks(x)
    ax.set_xticklabels([r.split()[0] for r in d.region], fontsize=8)
    ax.set_ylabel("Sequences typed by one tool only")
    ax.set_title("Calls unique to one tool")
    ax.legend(fontsize=8)
    ax.grid(axis="y", alpha=0.25)
    panel(ax, "C")
    fig.tight_layout()
    save(fig, out_dir, "figure1_norovirus_rivm_concordance")


# ============================================= Fig S3: norovirus leave-one-out
def figure2(out_dir):
    f = BENCH070 / "loo_0.7.0.csv"
    if not f.exists():
        print(f"  SKIP: {f} missing")
        return
    d = pd.read_csv(f)
    d["correct"] = d.call == d.truth
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.2))

    ax = axes[0]
    g = d.groupby(["region", "group"]).correct.agg(["mean", "size"]).reset_index()
    labs = [f"{r.region.upper()}\n{r.group}" for _, r in g.iterrows()]
    bars = ax.bar(labs, g["mean"] * 100, color=[C_TOOL if r == "orf1" else C_RIVM for r in g.region],
                  edgecolor=C_INK, linewidth=0.6)
    for b, r_reg in zip(bars, g.region):
        if r_reg != "orf1":
            b.set_hatch("///")
    for i, r in g.iterrows():
        ax.text(i, min(r["mean"] * 100 - 1.2, 98.4), f"n={r['size']}", ha="center",
                va="top", fontsize=7.5, color="white" if r.region == "orf1" else C_INK, fontweight="bold")
    ax.set_ylim(80, 100)
    ax.set_yticks([80, 85, 90, 95, 100])
    ax.set_ylabel("Leave-one-out recovery (%)")
    ax.set_title("Reference recovery by region")
    ax.grid(axis="y", alpha=0.25)
    axis_break(ax)
    panel(ax, "A")

    ax = axes[1]
    sup = pd.to_numeric(d.support, errors="coerce").dropna()
    ax.hist(sup, bins=np.arange(0, 105, 5), color=C_TOOL, edgecolor="white")
    ax.axvline(70, color=C_WRONG, ls="--", lw=1.2, label="Acceptance threshold (70%)")
    # Support is overwhelmingly 95-100%, so on a linear count axis every other
    # bin is invisible and the figure says nothing about the tail that the
    # threshold actually acts on. Log counts show both.
    ax.set_yscale("log")
    ax.set_xlabel("Bootstrap support (%)")
    ax.set_ylabel("Reference sequences (log scale)")
    ax.set_title("Support for recovered types")
    ax.legend(fontsize=8, loc="upper left")
    panel(ax, "B")

    ax = axes[2]
    sites = pd.to_numeric(d.n_sites, errors="coerce")
    sup2 = pd.to_numeric(d.support, errors="coerce")
    ok = d.correct.values
    ax.scatter(sites[ok], sup2[ok], s=12, alpha=0.6, color=C_TOOL, label="Correct")
    if (~ok).any():
        ax.scatter(sites[~ok], sup2[~ok], s=28, color=C_WRONG, marker="x", label="Declined")
    ax.set_xlabel("Aligned informative sites (nt)")
    ax.set_ylabel("Bootstrap support (%)")
    ax.set_title("Support versus alignable sequence")
    ax.legend(fontsize=8, loc="lower right")
    panel(ax, "C")
    fig.tight_layout()
    save(fig, out_dir, "figure2_norovirus_leave_one_out")


# ================= Fig 3: per-genotype concordance dot heatmap (HLA benchmark Fig 3)
# "Could not assign" is what the Norovirus Typing Tool writes when it declines,
# and "Unassigned" what it writes for an unrecognised genogroup. Neither is a
# reference type, so neither belongs on an axis of reference types -- plotted
# as a row it invited the reading that a named genotype was typed badly.
NON_CALL = {"", "unassigned", "Unassigned", "Could not assign", "could not assign",
            "untypeable", "no result"}


def _noro_pergenotype():
    """Per-type concordance, using the SAME label normalisation as the headline
    comparison (scripts/validate_vs_rivm.py). Comparing the raw strings instead
    scores 'GII.P31 (GII.Pe)' against our 'GII.P31', and RIVM's plain 'GII.4'
    against our variant-level 'GII.4_Sydney', as disagreements when they are
    nomenclature differences."""
    ours, rivm = DEV / "all_typed.tsv", REPO / "validation" / "results_rivm.csv"
    if not (ours.exists() and rivm.exists()):
        return None
    sys.path.insert(0, str(RUNS / "benchmarking" / "scripts"))
    import validate_vs_rivm as V
    o = pd.read_csv(ours, sep="\t", dtype=str).fillna("")
    r = pd.read_csv(rivm, dtype=str).fillna("").set_index("name")
    rows = []
    for level, ourcol, rivmcol in (("ORF2\ncapsid", "orf2_type", "capsid type"),
                                   ("ORF1\nP-type", "orf1_type", "polymerase type")):
        for _, q in o.iterrows():
            if q["query"] not in r.index:
                continue
            truth = V.genotype(r.at[q["query"], rivmcol])
            call = V.genotype(q.get(ourcol, ""))
            if truth in NON_CALL or call in NON_CALL:
                continue
            rows.append(dict(level=level, ref=truth, agree=call == truth))
    if not rows:
        return None
    g = pd.DataFrame(rows).groupby(["level", "ref"]).agree.agg(["mean", "size"]).reset_index()
    return g[g["size"] >= 5]


def _sapo_pergenotype():
    f = SAPO / "rivm_comparison.csv"
    if not f.exists():
        return None
    d = pd.read_csv(f).fillna("")
    d = d[~d.rivm_vp1.isin(NON_CALL) & ~d.our_vp1.isin(NON_CALL)]
    if not len(d):
        return None
    sys.path.insert(0, str(RUNS / "benchmarking" / "scripts"))
    import validate_vs_rivm as V
    d = d.assign(agree=[V.genotype(a) == V.genotype(b) for a, b in zip(d.our_vp1, d.rivm_vp1)],
                 level="Sapovirus\nVP1")
    g = d.groupby(["level", "rivm_vp1"]).agree.agg(["mean", "size"]).reset_index()
    return g.rename(columns={"rivm_vp1": "ref"})


def figure3(out_dir):
    noro, sapo = _noro_pergenotype(), _sapo_pergenotype()
    blocks = [(t, p) for t, p in (("Norovirus", noro), ("Sapovirus", sapo)) if p is not None]
    if not blocks:
        print("  SKIP: no per-genotype comparison data")
        return
    heights = [max(4, 0.17 * p.ref.nunique()) for _, p in blocks]
    fig, axes = plt.subplots(1, len(blocks), figsize=(4.8 * len(blocks), max(heights)),
                             gridspec_kw={"width_ratios": [1.35, 1][:len(blocks)]})
    axes = np.atleast_1d(axes)
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("conc", [C_WRONG, C_MID, C_OK])
    norm = matplotlib.colors.Normalize(vmin=0, vmax=100)

    def ssize(n):
        return float(np.interp(np.sqrt(n), [np.sqrt(5), np.sqrt(600)], [22, 400]))

    for ax, (title, sub), letter in zip(axes, blocks, "AB"):
        levels = list(sub.level.unique())
        # Ties on mean concordance are common (many types are at 100%), and
        # sort_values alone left their order up to the input, so the figure
        # changed between runs. Break ties by sequence count, then by name.
        agg = sub.groupby("ref").agg(m=("mean", "mean"), n=("size", "sum"))
        order = sorted(agg.index, key=lambda t: (agg.at[t, "m"], agg.at[t, "n"], t))
        ypos = {t: i for i, t in enumerate(order)}
        xpos = {l: i for i, l in enumerate(levels)}
        for _, r in sub.iterrows():
            pct = r["mean"] * 100.0
            mk = "X" if pct < 50.0 else ("D" if pct < 100.0 else "o")
            ax.scatter(xpos[r.level], ypos[r.ref], s=ssize(r["size"]),
                       c=[cmap(norm(pct))], marker=mk, edgecolor=C_INK, linewidth=0.55, zorder=3)
            if pct < 100.0:
                ax.text(xpos[r.level] + 0.16, ypos[r.ref], f"{pct:.1f}%",
                        va="center", ha="left", fontsize=6.2, color=C_INK, fontweight="bold")
        ax.set_xticks(range(len(levels)))
        ax.set_xticklabels(levels, fontsize=8)
        ax.set_yticks(range(len(order)))
        ax.set_yticklabels(order, fontsize=7)
        ax.set_xlim(-0.65, len(levels) - 0.15)
        ax.set_ylim(-1, len(order))
        ax.grid(axis="y", alpha=0.18, zorder=0)
        ax.set_title(f"{title}: concordance per reference type")
        panel(ax, letter)
    axes[0].set_ylabel("Type assigned by the Norovirus Typing Tool\n(rows ordered by mean concordance)")

    sm = matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, ax=list(axes), fraction=0.022, pad=0.02)
    cb.set_label("Concordance with RIVM (%)")
    handles = [Line2D([], [], marker="o", ls="", markersize=np.sqrt(ssize(s)),
                      markerfacecolor="#9AA0A6", markeredgecolor=C_INK, label=str(s))
               for s in (10, 50, 200, 600)]
    handles += [
        Line2D([], [], marker="o", ls="", markersize=5.5, markerfacecolor=C_OK, markeredgecolor=C_INK, label="100%"),
        Line2D([], [], marker="D", ls="", markersize=5.5, markerfacecolor=C_MID, markeredgecolor=C_INK, label="50\u201399.9%"),
        Line2D([], [], marker="X", ls="", markersize=6.0, markerfacecolor=C_WRONG, markeredgecolor=C_INK, label="<50%"),
    ]
    axes[-1].legend(handles=handles, title="Sequences / Tier", loc="lower right", fontsize=6.8,
                    title_fontsize=6.8, labelspacing=1.0, borderpad=0.7)
    save(fig, out_dir, "figure3_concordance_per_genotype")


# ====== Fig S4: pairwise distance distributions with cut-offs (Chhabra 2019 framework)
def _distance_classes(ref_dir, cap=200):
    """(same type, different type same genogroup, different genogroup) distances."""
    from calicityper import tree
    within, between, across = [], [], []
    for orf in sorted(Path(ref_dir).glob("*.orf")):
        if orf.stem == "all" or not orf.with_suffix(".aln").exists():
            continue
        types = {r.id.split("|")[2]: r.id.split("|")[1] for r in SeqIO.parse(orf, "fasta")}
        aln = AlignIO.read(orf.with_suffix(".aln"), "clustal")
        if len(aln) < 2:
            continue
        names = [r.id.split("|")[-1] for r in aln]
        D = pdist_matrix(tree.encode([str(r.seq).upper() for r in aln]))
        lab = [types.get(n, "") for n in names]
        for i, j in itertools.combinations(range(len(names)), 2):
            if np.isfinite(D[i, j]) and lab[i] and lab[j]:
                (within if lab[i] == lab[j] else between).append(D[i, j])
    allp, orfp = Path(ref_dir) / "all.aln", Path(ref_dir) / "all.orf"
    if allp.exists() and orfp.exists():
        grp = {r.id.split("|")[2]: r.id.split("|")[0] for r in SeqIO.parse(orfp, "fasta")}
        aln = AlignIO.read(allp, "clustal")
        names = [r.id.split("|")[-1] for r in aln]
        keep = [i for i, n in enumerate(names) if n in grp][:cap]
        if len(keep) > 1:
            codes = tree.encode([str(aln[i].seq).upper() for i in keep])
            D = pdist_matrix(codes)
            g = [grp[names[i]] for i in keep]
            for i, j in itertools.combinations(range(len(keep)), 2):
                if np.isfinite(D[i, j]) and g[i] != g[j]:
                    across.append(D[i, j])
    return np.array(within), np.array(between), np.array(across)


def figure4(out_dir):
    from calicityper import config as cg
    panels = [("Norovirus VP1 (ORF2)", cg.REF_DIR["orf2"], None),
              ("Norovirus RdRp (ORF1)", cg.REF_DIR["orf1"], None),
              ("Sapovirus VP1", cg.SAPOVIRUS_REF_DIR["orf2"], cg.SAPOVIRUS_CUTOFFS["orf2"]),
              ("Sapovirus RdRp", cg.SAPOVIRUS_REF_DIR["orf1"], cg.SAPOVIRUS_CUTOFFS["orf1"])]
    fig, axes = plt.subplots(1, 4, figsize=(14, 3.4))
    bins = np.arange(0, 0.92, 0.02)
    for ax, (title, refdir, cuts), letter in zip(axes, panels, "ABCD"):
        if not Path(refdir).exists():
            ax.set_visible(False)
            continue
        w, b, a = _distance_classes(refdir)
        for vals, lab, c, h in ((w, "Same type", C_TOOL, ""),
                                (b, "Different type,\nsame genogroup", C_RIVM, "///"),
                                (a, "Different genogroup", C_ZHAO, "...")):
            if len(vals):
                ax.hist(vals, bins=bins, alpha=0.60, color=c, density=True,
                        edgecolor=C_INK, linewidth=0.4, hatch=h,
                        label=f"{lab} (n={len(vals)})")
        if cuts:
            # Along the bottom, not the top: at the top these sat underneath
            # the legend, which is anchored upper right and is the widest
            # thing in the panel.
            top = ax.get_ylim()[1]
            for v, lab in ((cuts[0], "genotype"), (cuts[1], "genogroup")):
                ax.axvline(v, color=C_INK, ls="--", lw=1.1)
                ax.text(v, top * 0.02, f" {lab} {v}", rotation=90, fontsize=6.5,
                        va="bottom", ha="left",
                        bbox=dict(boxstyle="square,pad=0.12", fc="white",
                                  ec="none", alpha=0.8))
        ax.set_xlabel("Pairwise nucleotide distance")
        ax.set_title(title)
        ax.legend(fontsize=6.2, loc="upper right")
        ax.set_xlim(0, 0.9)
        panel(ax, letter)
    axes[0].set_ylabel("Density of pairwise comparisons")
    fig.tight_layout()
    save(fig, out_dir, "figure4_distance_distributions")


# ====== Supp Fig S4 (file: figure6_truncation_and_threshold): sapovirus truncation & coverage-floor sweep
def figure5(out_dir):
    f = BENCH / "truncation_loo_sapovirus.csv"
    ff = BENCH / "truncation_loo_sapovirus.floors.csv"
    if not f.exists():
        print(f"  SKIP: {f} missing")
        return
    d = pd.read_csv(f)
    known = d[~d.singleton]

    pcr_meta, pcr_sweep = _load_insilico_pcr()
    has_pcr = pcr_meta is not None and pcr_sweep is not None and len(pcr_sweep) > 0

    fig, (ax, axb) = plt.subplots(1, 2, figsize=(10.4, 3.8), gridspec_kw={"wspace": 0.30})

    for region, c, m in (("VP1", C_TOOL, "o"), ("RdRp", C_RIVM, "s")):
        s = known[known.region == region]
        if not len(s):
            continue
        g = s.groupby("length").apply(lambda x: (x.outcome == "correct").mean() * 100,
                                      include_groups=False)
        lens = [l if l else int(s.region_sites.median()) for l in g.index]
        o = np.argsort(lens)
        ax.plot(np.array(lens)[o], g.values[o], marker=m, color=c, label=f"SaV {region} LOO", lw=1.6, ms=4)

    if has_pcr:
        sav_specs = [
            ("SaV_VP1_Okada_SLV", "orf2", C_TOOL, "SLV VP1 (388 nt)", (520, 96.5)),
            ("SaV_RdRp_JV33_SR80", "orf1", C_RIVM, "JV33/SR80 RdRp (280 nt)", (460, 88.0)),
        ]
        for aid, lvl, col, lab, xy_txt in sav_specs:
            m_row = pcr_meta[pcr_meta.assay_id == aid]
            s_row = pcr_sweep[(pcr_sweep.assay_id == aid)
                              & (pcr_sweep.amplicon_mode == "trimmed")
                              & (pcr_sweep.min_sites == 300)
                              & (pcr_sweep.level == lvl)]
            if len(m_row) and len(s_row):
                x_len = float(m_row.iloc[0]["median_trimmed_nt"])
                y_val = float(s_row.iloc[0]["accepted_call_rate"]) * 100.0
                ax.scatter([x_len], [y_val], s=110, color=col, marker="*",
                           edgecolors="white", linewidths=0.7, zorder=5,
                           label=r"SaV $\mathit{in\text{-}silico}$ PCR" if aid == "SaV_VP1_Okada_SLV" else None)
                ax.annotate(lab, xy=(x_len, y_val), xytext=xy_txt, fontsize=6.8, color=col,
                            arrowprops=dict(arrowstyle="->", color=col, lw=0.7, shrinkA=0, shrinkB=4))

    ax.set_xlabel("Fragment / amplicon length (nt)")
    ax.set_ylabel("Correctly typed / accepted (%)")
    ax.set_ylim(70, 103)
    ax.set_yticks([70, 80, 90, 100])
    ax.set_title("Sapovirus accuracy against length")
    ax.legend(fontsize=7.4, loc="lower right")
    ax.grid(alpha=0.25)
    axis_break(ax)
    panel(ax, "A")

    fl = pd.read_csv(ff) if ff.exists() else None
    if fl is not None:
        for region, c, m in (("VP1", C_TOOL, "o"), ("RdRp", C_RIVM, "s")):
            s = fl[fl.region == region]
            if not len(s):
                continue
            axb.plot(s.floor, s.precision * 100, marker=m, color=c, lw=1.6, ms=4,
                     label=f"{region} precision")
            axb.plot(s.floor, s.recall * 100, marker=m, color=c, lw=1.2, ms=4, ls="--",
                     alpha=0.6, label=f"{region} recall")
        axb.set_xlabel("Required coverage of the typing region")
        axb.set_ylabel("Precision / recall (%)")
        axb.set_title("Sapovirus coverage-floor trade-off")
        axb.legend(fontsize=7.2, ncol=2, loc="lower left")
        axb.grid(alpha=0.25)
    panel(axb, "B")

    fig.tight_layout()
    save(fig, out_dir, "figure6_truncation_and_threshold")

    if fl is not None:
        show = fl[fl.region.isin(["VP1", "RdRp"])].sort_values(["region", "floor"], ascending=[False, True])
        tbl = pd.DataFrame({
            "Region": list(show.region),
            "Required coverage of the typing region": [f"{v:.2f}" for v in show.floor],
            "Calls accepted": [int(v) for v in show.accepted],
            "Precision": [f"{v:.3f}" for v in show.precision],
            "Recall": [f"{v:.3f}" for v in show.recall]})
        out = Path(out_dir) / "figure6_threshold_table.csv"
        tbl.to_csv(out, index=False)
        print(f"  wrote {out.name} ({len(tbl)} rows) -- set as a real table, not an image")


# ====== Supp Fig S5: sapovirus against the published classification, and RIVM differences
def figure6(out_dir):
    f, g = SAPO / "distance_ranges.csv", SAPO / "rivm_comparison.csv"
    if not f.exists():
        print(f"  SKIP: {f} missing")
        return
    d = pd.read_csv(f)
    before = len(d)
    d = d[d.published.notna() & (d.published != "NA")].copy()
    if before != len(d):
        print(f"  excluded {before - len(d)} type(s) with no published range")
    d["pub_max"] = d.published.str.split("-").str[-1].astype(float)
    d["ours_max"] = pd.to_numeric(d.ours_max, errors="coerce")
    d = d.dropna(subset=["ours_max"])
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.4), gridspec_kw={"width_ratios": [1, 1, 1.3]})

    ax = axes[0]
    for region, c, m in (("VP1", C_TOOL, "o"), ("RdRp", C_RIVM, "s")):
        s = d[d.region == region]
        ax.scatter(s.pub_max, s.ours_max, s=26, alpha=0.85, color=c, marker=m,
                   label=f"{region} (n={len(s)})")
    lim = max(d.pub_max.max(), d.ours_max.max()) * 1.1
    ax.plot([0, lim], [0, lim], color="#888", ls="--", lw=1, label="Exact agreement")
    ax.set_xlabel("Published maximum (Zhao et al., 2024)")
    ax.set_ylabel("Observed maximum (this study)")
    ax.set_title("Within-type distances")
    ax.legend(fontsize=7.5, loc="upper left")
    panel(ax, "A")

    ax = axes[1]
    agree = d.groupby("region").max_within_published.apply(
        lambda s: (s.astype(str) == "True").mean() * 100)
    cnt = d.groupby("region").size()
    bars = ax.bar(agree.index, agree.values, color=[C_RIVM, C_TOOL], width=0.55)
    for b, r in zip(bars, agree.index):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() - 3,
                f"{int(round(agree[r]/100*cnt[r]))}/{cnt[r]}", ha="center", va="top",
                fontsize=8, color="white", fontweight="bold")
    ax.set_ylim(0, 100)
    ax.set_ylabel("Types inside the published range (%)")
    ax.set_title("Agreement with the classification")
    ax.grid(axis="y", alpha=0.25)
    panel(ax, "B")

    ax = axes[2]
    if g.exists():
        c = pd.read_csv(g).fillna("")
        s = c[~c.rivm_vp1.isin(NON_CALL) & ~c.our_vp1.isin(NON_CALL)]
        diff = s[s.our_vp1 != s.rivm_vp1]
        pairs = diff.groupby(["rivm_vp1", "our_vp1"]).size().sort_values()
        if len(pairs):
            labs = [f"{a}  $\\rightarrow$  {b}" for a, b in pairs.index]
            ax.barh(labs, pairs.values, color=C_RIVM, height=0.6)
            for i, v in enumerate(pairs.values):
                ax.text(v + 0.15, i, str(v), va="center", fontsize=8)
            ax.set_xlabel("Sequences")
            ax.set_xlim(0, pairs.values.max() * 1.25)
    ax.set_title("RIVM label $\\rightarrow$ Zhao et al., 2024 genotype")
    ax.tick_params(axis="y", labelsize=8)
    panel(ax, "C")
    fig.tight_layout()
    save(fig, out_dir, "figure5_sapovirus_classification")


# ====== Fig 3 (file: figure8_novelty_and_recomb): VP1 vs RdRp novelty boundaries & recombination calibration
def figure8_novelty_and_recomb(out_dir):
    from calicityper import config as cg

    f_logo = BENCH / "logo_novelty.csv"
    f_tr = BENCH / "truncation_loo_sapovirus.csv"
    f_rec = BENCH / "recomb_table3" / "table3_summary.csv"

    fig = plt.figure(figsize=(12.0, 7.6))
    gs = fig.add_gridspec(2, 2, wspace=0.34, hspace=0.40,
                          width_ratios=[1.08, 1.05], height_ratios=[1.05, 1.0])

    # Panel A: Sapovirus VP1 (top) vs RdRp (bottom) p-distance distributions with cut-offs
    sub_a = gs[0, 0].subgridspec(2, 1, hspace=0.46)
    bins = np.arange(0, 0.92, 0.02)
    for idx, (title, reg, cuts) in enumerate((
            ("Sapovirus VP1 (clean trough at 0.161)", "orf2", cg.SAPOVIRUS_CUTOFFS["orf2"]),
            ("Sapovirus RdRp (0.266 overlaps inter-type)", "orf1", cg.SAPOVIRUS_CUTOFFS["orf1"]))):
        axa = fig.add_subplot(sub_a[idx, 0])
        refdir = cg.SAPOVIRUS_REF_DIR[reg]
        if Path(refdir).exists():
            w, b, a = _distance_classes(refdir)
            for vals, lab, col in ((w, "Same type", C_TOOL),
                                   (b, "Inter-type (same group)", C_RIVM),
                                   (a, "Inter-group", C_ZHAO)):
                if len(vals):
                    axa.hist(vals, bins=bins, alpha=0.62, color=col, density=True, edgecolor="none", label=lab)
            top = axa.get_ylim()[1]
            for v, lab in ((cuts[0], "type"), (cuts[1], "group")):
                axa.axvline(v, color=C_INK, ls="--", lw=1.0)
                axa.text(v + 0.01, top * 0.72, f"{v}", fontsize=6.6, color=C_INK, fontweight="bold")
        axa.set_xlim(0, 0.9)
        axa.set_ylabel("Density", fontsize=7.5)
        axa.set_title(title, fontsize=8.2)
        if idx == 0:
            axa.legend(fontsize=6.2, loc="upper right")
            panel(axa, "A")
        else:
            axa.set_xlabel("Pairwise nucleotide p-distance", fontsize=8.0)

    # Panel B: Norovirus LOGO cross-validation per-genotype sensitivity (ORF2 vs ORF1)
    axb = fig.add_subplot(gs[0, 1])
    if f_logo.exists():
        df = pd.read_csv(f_logo)
        df["flagged_b"] = df["flagged"].astype(str).str.lower().isin(["true", "1"])
        rng = np.random.default_rng(7)
        groups, meta_lbls = [], []
        for pos, (reg, lab, col) in enumerate((("orf2", "ORF2 (VP1)\n45 genotypes", C_TOOL),
                                               ("orf1", "ORF1 (RdRp)\n51 P-types", C_RIVM))):
            sub = df[df.region == reg]
            rem = sub[sub.role == "removed"]
            ret = sub[sub.role == "retained"]
            per_gt = rem.groupby("removed_genotype")["flagged_b"].mean().values * 100.0
            pooled_sens = rem["flagged_b"].mean() * 100.0
            pooled_spec = (~ret["flagged_b"]).mean() * 100.0
            groups.append((pos, per_gt, lab, col, pooled_sens, pooled_spec))
            meta_lbls.append(lab)
        bp = axb.boxplot([g[1] for g in groups], positions=[0, 1], widths=0.38,
                         patch_artist=True, showfliers=False,
                         medianprops=dict(color=C_INK, lw=1.8),
                         whiskerprops=dict(color="#555"), capprops=dict(color="#555"))
        for patch, g in zip(bp["boxes"], groups):
            patch.set_facecolor(g[3])
            patch.set_alpha(0.32)
            patch.set_edgecolor(g[3])
        for pos, vals, _, col, psens, pspec in groups:
            xj = pos + rng.uniform(-0.14, 0.14, size=len(vals))
            axb.scatter(xj, vals, s=18, color=col, alpha=0.82, edgecolors="white", linewidths=0.4, zorder=4)
            q25, med, q75 = np.percentile(vals, [25, 50, 75])
            axb.text(pos, -15,
                     f"Pooled {psens:.1f}% | Spec {pspec:.1f}%\nMed {med:.0f}% (IQR {q25:.0f}\u2013{q75:.0f}%)",
                     ha="center", va="top", fontsize=6.6, color=C_INK)
        axb.set_xticks([0, 1])
        axb.set_xticklabels(meta_lbls, fontsize=8.0)
        axb.set_ylim(-26, 108)
        axb.set_yticks([0, 25, 50, 75, 100])
        axb.set_ylabel("Per-genotype sensitivity (%)")
        axb.set_title("Norovirus leave-one-genotype-out novelty")
        axb.grid(axis="y", alpha=0.25)
    panel(axb, "B")

    # Panel C: Sapovirus full-length known vs singleton LOO outcomes
    axc = fig.add_subplot(gs[1, 0])
    if f_tr.exists():
        d = pd.read_csv(f_tr)
        known = d[~d.singleton]
        rows, labels = [], []
        for region in ("VP1", "RdRp"):
            for grp, lab, single in ((known[known.region == region], f"{region}\nknown", False),
                                     (d[(d.region == region) & d.singleton], f"{region}\nsingleton", True)):
                g = grp[grp.length == 0]
                if not len(g):
                    continue
                o = g.outcome.replace({"correct": "untypeable"}) if single else g.outcome
                rows.append([(o == k).mean() * 100 for k in ("correct", "untypeable", "wrong")])
                labels.append(f"{lab}\n(n={len(g)})")
        rows = np.array(rows)
        bottom = np.zeros(len(rows))
        for j, (o, col) in enumerate((("Recovered type", C_OK),
                                      ("Reported untypeable", C_UNTYPED),
                                      ("Misassigned", C_WRONG))):
            axc.bar(labels, rows[:, j], bottom=bottom, color=col, label=o, width=0.56)
            bottom += rows[:, j]
        axc.set_ylabel("Complete-region LOO calls (%)")
        axc.set_ylim(0, 106)
        axc.set_title("Sapovirus full-length LOO: known vs singleton")
        axc.legend(fontsize=6.8, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.22),
                   columnspacing=0.8, handlelength=1.0)
        axc.tick_params(axis="x", labelsize=7.6)
        axc.grid(axis="y", alpha=0.25)
    panel(axc, "C")

    # Panel D: Recombination in-sample calibration across Zhao et al. Table 3 (13 strains)
    axd = fig.add_subplot(gs[1, 1])
    if f_rec.exists():
        rec = pd.read_csv(f_rec).fillna("")
        rec["score_f"] = pd.to_numeric(rec["score"], errors="coerce")
        rec["is_pos"] = rec["expect"].astype(str).str.lower() == "true"
        rec = rec.sort_values("score_f", ascending=True).reset_index(drop=True)
        y = np.arange(len(rec))
        cols = [C_TOOL if st == "strong" else C_WRONG for st in rec["status"]]
        axd.hlines(y, 0.55, rec["score_f"], color=cols, lw=1.8, alpha=0.8)
        for yi, r in enumerate(rec.itertuples()):
            mk = "o" if r.is_pos else "X"
            sz = 46 if r.is_pos else 78
            col = C_TOOL if r.status == "strong" else C_WRONG
            axd.scatter([r.score_f], [yi], s=sz, color=col, marker=mk, zorder=4, edgecolors="white", linewidths=0.5)
            axd.text(r.score_f + 0.008, yi, f"{r.score_f:.3f}", va="center", ha="left",
                     fontsize=6.6, color=col, fontweight="bold" if not r.is_pos else "normal")
        ylabels = [
            f"{r.accession} ({r.dual})" if r.is_pos else f"{r.accession} [neg. control]"
            for r in rec.itertuples()
        ]
        axd.set_yticks(y)
        axd.set_yticklabels(ylabels, fontsize=6.4)
        for tick, r in zip(axd.get_yticklabels(), rec.itertuples()):
            if not r.is_pos:
                tick.set_color(C_WRONG)
                tick.set_fontweight("bold")
        axd.set_xlim(0.55, 0.96)
        axd.set_xlabel("Recombination score (tier rules govern)")
        axd.set_title("SaV recombination calibration (Zhao et al., 2024)")
        handles = [
            Line2D([0], [0], marker="o", color="none", markerfacecolor=C_TOOL, ms=6, label="Confirmed recomb (strong)"),
            Line2D([0], [0], marker="X", color="none", markerfacecolor=C_WRONG, ms=7, label="Control JN420370 (possible)"),
        ]
        axd.legend(handles=handles, fontsize=6.4, loc="lower right")
        axd.grid(axis="x", alpha=0.25)
    panel(axd, "D")

    save(fig, out_dir, "figure8_novelty_and_recomb")


# ====== Fig 5 (file: figure9_antigenic_module): GII k-mer input guard & GII.4 VP1 epitope landscape
def _gii4_out(*parts):
    """Locate a gii4_epitopes output file under outputs/gii4_epitopes (or legacy results/)."""
    for base in (OUTPUTS / "gii4_epitopes", RUNS / "benchmarking" / "gii4_epitopes" / "results", RUNS / "gii4_epitopes" / "results"):
        p = base.joinpath(*parts)
        if p.exists():
            return p
    return OUTPUTS / "gii4_epitopes" / Path(*parts)


def _load_gii4_aa_alignment():
    """Return list of (header, aligned_aa_seq) for the 20 bundled GII.4 VP1 references."""
    aln_path = _gii4_out("gii4_vp1_aa_full.aln")
    if aln_path.exists():
        return [(rec.id, str(rec.seq).upper()) for rec in SeqIO.parse(str(aln_path), "fasta")]
    # Fallback: translate the 20 GII.4 references directly from bundled GII.aln
    vref = REPO / "calicityper" / "data" / "gii4_variant_references.tsv"
    gii_aln = REPO / "calicityper" / "data" / "norovirus" / "orf2" / "GII.aln"
    if not (vref.exists() and gii_aln.exists()):
        return []
    from calicityper import antigenic as ag
    wanted = {}
    with open(vref) as fh:
        for r in pd.read_csv(fh, sep="\t").itertuples():
            wanted[str(r.accession).strip()] = str(r.variant).strip()
    out = []
    for rec in SeqIO.parse(str(gii_aln), "fasta"):
        parts = rec.id.split("|")
        acc = parts[2] if len(parts) >= 3 else rec.id
        if acc in wanted:
            aa = ag._to_vp1_aa(str(rec.seq).replace("-", ""))
            if len(aa) == ag.CANONICAL_GII4_VP1_AA:
                out.append((f"{acc}|{wanted[acc]}", aa))
    return out


def figure9_antigenic_module(out_dir):
    from calicityper import antigenic as ag, config as cg

    f_guard = BENCH / "antigenic_guard_panel.tsv"
    aa_rows = _load_gii4_aa_alignment()
    if not f_guard.exists() and not aa_rows:
        print("  SKIP: antigenic_guard_panel.tsv and GII.4 AA alignment both missing")
        return

    fig = plt.figure(figsize=(12.2, 6.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.35], wspace=0.28)

    # Panel A: NoV GII VP1 6-mer specificity across complete-VP1 norovirus records
    axa = fig.add_subplot(gs[0, 0])
    if f_guard.exists():
        gd = pd.read_csv(f_guard, sep="\t")
        gd["cont"] = pd.to_numeric(gd["containment"], errors="coerce")
        in_gii = gd[(gd.in_scope == 1) & (gd.cont >= 0.05)]["cont"].dropna()
        other_nov = gd[(gd.in_scope == 0)
                       & (gd.panel_genogroup.astype(str).isin(cg.NOROVIRUS_GROUPS))
                       & (gd.cont < 0.95)]
        near_gii_mask = ((other_nov.nearest_virus == "norovirus")
                         & (other_nov.nearest_genogroup.astype(str).str.startswith("GII")))
        other_nov_near_gii = other_nov[near_gii_mask]["cont"].dropna()
        n_other_own = int((~near_gii_mask).sum())
        bins = np.linspace(0, 1.0, 41)
        axa.hist(in_gii, bins=bins, color=C_TOOL, alpha=0.80, edgecolor="white",
                 label=f"NoV GII VP1 (n={len(in_gii):,})")
        if len(other_nov_near_gii):
            axa.hist(other_nov_near_gii, bins=bins, color=C_WRONG, alpha=0.80, edgecolor=C_INK, hatch="///",
                     label=f"Other NoV, nearest GII ref (n={len(other_nov_near_gii):,})")
        axa.axvline(ag.GUARD_MIN_CONTAINMENT, color=C_INK, ls="--", lw=1.3,
                    label=f"NoV GII threshold ({ag.GUARD_MIN_CONTAINMENT:.2f})")
        axa.set_yscale("log")
        axa.set_xlim(-0.02, 1.03)
        axa.set_xlabel("6-mer amino-acid match to nearest NoV GII VP1 reference")
        axa.set_ylabel("Complete-VP1 norovirus records (log scale)")
        axa.set_title("NoV GII VP1 specificity across norovirus genogroups")
        axa.legend(fontsize=6.6, loc="upper center")
        axa.grid(axis="y", alpha=0.25)
        if len(in_gii):
            note = f"NoV GII VP1: median {in_gii.median():.3f}, min {in_gii.min():.3f}"
            if len(other_nov_near_gii):
                note += f"\nOther NoV (nearest GII): max {other_nov_near_gii.max():.3f}"
            if n_other_own:
                note += f"\nOther NoV (non-GII ref): {n_other_own:,} excluded"
            clin_tsv = _gii4_out("real_data", "antigenic_clinical.tsv")
            if clin_tsv.exists():
                cl = pd.read_csv(clin_tsv, sep="\t")
                n_cl = len(cl)
                alert_col = "sequence_antigenic_alert" if "sequence_antigenic_alert" in cl.columns else "candidate_antigenic_shift"
                n_fl = int(cl[alert_col].astype(str).str.lower().isin(["true", "1"]).sum())
                note += f"\nClinical NoV GII.4 (n={n_cl}): {n_fl} antigenic alerts"
            axa.text(0.50, 0.54, note, transform=axa.transAxes, ha="center", va="center",
                     fontsize=6.6, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#C8CCD0", alpha=0.92))
    panel(axa, "A")

    # Panel B (2-tier): NoV GII.4 VP1 Shannon entropy track (with P-dimer span) + BLOSUM62/site heatmap
    sub_b = gs[0, 1].subgridspec(2, 1, height_ratios=[1.0, 1.55], hspace=0.48)
    ax_ent = fig.add_subplot(sub_b[0, 0])
    ax_hm = fig.add_subplot(sub_b[1, 0])

    if aa_rows:
        anchor_idx = next((i for i, (h, _) in enumerate(aa_rows) if "JX459908" in h or "Sydney" in h), 0)
        anchor_hdr, anchor_seq = aa_rows[anchor_idx]
        cols_all = ag.residue_columns(anchor_seq, range(1, ag.CANONICAL_GII4_VP1_AA + 1))
        seqs = [seq for _, seq in aa_rows]
        ent = [ag.shannon_entropy([sq[cols_all[r]] for sq in seqs if cols_all[r] < len(sq)]) or 0.0
               for r in range(1, ag.CANONICAL_GII4_VP1_AA + 1)]
        pos = np.arange(1, ag.CANONICAL_GII4_VP1_AA + 1)

        ax_ent.axvspan(279, 405, facecolor="#F0AB00", edgecolor="#8C6D00", ls=":", lw=0.8, alpha=0.11)
        for s_name, res_list in ag.SITES.items():
            for r in res_list:
                ax_ent.axvspan(r - 0.5, r + 0.5, color=C_ZHAO, alpha=0.25, lw=0)
        for s_name, res_list in ag.CONSERVED.items():
            for r in res_list:
                ax_ent.axvspan(r - 0.5, r + 0.5, facecolor="#747678", edgecolor="#333333", hatch="///", alpha=0.25, lw=0.3)
        ax_ent.plot(pos, ent, color=C_TOOL, lw=0.9)
        ymax = max(ent) * 1.24 if ent else 2.5
        p_lo, p_hi = getattr(ag, "P_DOMAIN", (226, 520))
        ax_ent.hlines(ymax * 0.90, p_lo, p_hi, color=C_INK, lw=1.2)
        ax_ent.text((p_lo + p_hi) / 2, ymax * 0.92, f"P-dimer export ({p_lo}\u2013{p_hi} aa)",
                    ha="center", va="bottom", fontsize=6.4, color=C_INK, fontweight="bold")
        ax_ent.set_xlim(1, 540)
        ax_ent.set_ylim(0, ymax * 1.04)
        ax_ent.set_xlabel("NoV GII.4 VP1 residue (540-aa Sydney_2012 numbering)", fontsize=7.6)
        ax_ent.set_ylabel("Entropy (bits)", fontsize=7.6)
        ax_ent.set_title("NoV GII.4 VP1 variability, antigenic sites & P-dimer region", fontsize=8.4)
        ent_handles = [
            Line2D([0], [0], color=C_TOOL, lw=1.2, label="Entropy"),
            Patch(facecolor=C_ZHAO, alpha=0.35, edgecolor="none", label="Sites A,C,D,E,G"),
            Patch(facecolor="#747678", alpha=0.35, edgecolor="#333333", hatch="///", label="Conserved F,I"),
        ]
        ax_ent.legend(handles=ent_handles, fontsize=6.2, loc="upper left", ncol=3, handlelength=1.0, columnspacing=0.6)
        ax_ent.grid(axis="y", alpha=0.22)
        panel(ax_ent, "B")

        site_order = ["A", "C", "D", "E", "G", "F", "I"]
        variant_order = ["Bristol", "Camberwell", "US95_96", "Farmington_Hills", "Asia",
                         "Hunter", "Yerseke", "Den_Haag", "Osaka", "New_Orleans"]
        by_var = {}
        for h, sq in aa_rows:
            if h == anchor_hdr:
                continue
            vname = h.split("|")[1] if "|" in h else h
            if vname not in by_var:
                by_var[vname] = (h, sq)
        ordered_vars = [v for v in variant_order if v in by_var] + [v for v in sorted(by_var) if v not in variant_order and v != "Sydney"]
        mat = np.zeros((len(ordered_vars), len(site_order)))
        rad_mat = np.full((len(ordered_vars), len(site_order)), np.nan)
        row_labels = []
        for i, vname in enumerate(ordered_vars):
            h, sq = by_var[vname]
            ann = ag.annotate(h, sq, anchor_hdr, anchor_seq, genotype="GII.4",
                              anchor_row=anchor_seq, anchor_name=anchor_hdr)
            for j, st in enumerate(site_order):
                if st in ag.SITES:
                    mat[i, j] = ann.site_changes[st]["n_changed"]
                    rv = getattr(ann, "site_radicality", {}).get(st)
                    if rv is not None:
                        rad_mat[i, j] = float(rv)
                else:
                    raw_c = ann.conserved_changes.get(st, "")
                    mat[i, j] = len([tok for tok in raw_c.split(",") if tok.strip()])
            alert_flag = getattr(ann, "sequence_antigenic_alert", getattr(ann, "candidate_antigenic_shift", False))
            star = " *" if alert_flag else ""
            ms_cnt = getattr(ann, "mutated_site_count", sum(1 for s in ag.SITES if ann.site_changes[s]["n_changed"]))
            row_labels.append(f"{vname.replace('_', ' ')} ({ann.aa_differences} aa, {ms_cnt}/5){star}")

        cmap = LinearSegmentedColormap.from_list("bmj_mag", ["#F5F6F7", "#E6A3CC", C_ZHAO])
        vmax = max(6.0, float(mat.max()))
        ax_hm.imshow(mat, aspect="auto", cmap=cmap, vmin=0, vmax=vmax)
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                val = int(mat[i, j])
                rv = rad_mat[i, j]
                txt = f"{val} ({rv:+.1f})" if (val > 0 and np.isfinite(rv)) else str(val)
                ax_hm.text(j, i, txt, ha="center", va="center", fontsize=5.8,
                           color="white" if val >= vmax * 0.58 else C_INK,
                           fontweight="bold" if val >= 3 else "normal")
        ax_hm.set_xticks(range(len(site_order)))
        ax_hm.set_xticklabels([f"Site {s}" for s in site_order], fontsize=7.0)
        ax_hm.set_yticks(range(len(row_labels)))
        ax_hm.set_yticklabels(row_labels, fontsize=6.4)
        ax_hm.axvline(4.5, color=C_INK, ls="--", lw=0.9)
        for spine in ax_hm.spines.values():
            spine.set_visible(False)
        ax_hm.set_xticks(np.arange(-0.5, len(site_order), 1), minor=True)
        ax_hm.set_yticks(np.arange(-0.5, len(row_labels), 1), minor=True)
        ax_hm.grid(which="minor", color="white", linestyle="-", linewidth=1.1)
        ax_hm.tick_params(which="minor", bottom=False, left=False)
        ax_hm.set_title("Antigenic-site changes (mean BLOSUM62) vs NoV GII.4 Sydney_2012 (* = alert)", fontsize=8.1)

    save(fig, out_dir, "figure9_antigenic_module")


# ====== Fig 2 (file: figure10_dual_and_immunotypes): immunotypes, novelty asymmetry & recombination calibration
def figure10_dual_and_immunotypes(out_dir):
    from calicityper import antigenic as ag, config as cg

    typed_path = next((p for p in (DEV / "all_typed.tsv", RUNS / "data" / "rivm_genogroup" / "all_typed.tsv")
                       if p.exists()), None)
    f_logo = BENCH / "logo_novelty.csv"
    f_tr = BENCH / "truncation_loo_sapovirus.csv"
    f_rec = BENCH / "recomb_table3" / "table3_summary.csv"

    fig = plt.figure(figsize=(13.2, 4.3))
    gs = fig.add_gridspec(1, 3, wspace=0.42, width_ratios=[1.12, 1.05, 1.18])

    # Panel A: Parra immunotype (A-L) & evolutionary regime across 5,986-record panel
    axa = fig.add_subplot(gs[0, 0])
    if typed_path is not None:
        df = pd.read_csv(typed_path, sep="\t", dtype=str).fillna("")
        counts = {}
        regimes = {}
        n_nov_typed = 0
        rank = {"evolving": 3, "static_emerging_candidate": 2, "static": 1, "not_assessed": 0}
        for r in df.itertuples():
            if r.genogroup not in cg.NOROVIRUS_GROUPS:
                continue
            gt = str(r.orf2_type).strip()
            if not gt or gt in ("unassigned", "untypeable"):
                continue
            letter, regime = ag.immunotype(gt)
            if not letter:
                continue
            n_nov_typed += 1
            counts[letter] = counts.get(letter, 0) + 1
            reg_val = regime or "not_assessed"
            if rank.get(reg_val, 0) > rank.get(regimes.get(letter, ""), -1):
                regimes[letter] = reg_val
        order = sorted(counts, key=lambda k: counts[k])
        vals = [counts[k] for k in order]
        reg_col = {
            "evolving": C_ZHAO,
            "static_emerging_candidate": C_RIVM,
            "static": C_TOOL,
            "not_assessed": C_UNTYPED,
        }
        reg_hatch = {
            "evolving": "xxx",
            "static_emerging_candidate": "///",
            "static": "",
            "not_assessed": "...",
        }
        cols = [reg_col.get(regimes[k], C_UNTYPED) for k in order]
        hatches = [reg_hatch.get(regimes[k], "...") for k in order]
        ylabels = ["Porcine (NoV GII.11/18/19)" if k == "porcine" else f"Immunotype {k}" for k in order]
        bars = axa.barh(ylabels, vals, color=cols, edgecolor=C_INK, linewidth=0.55, height=0.68)
        for b, h, v in zip(bars, hatches, vals):
            if h:
                b.set_hatch(h)
            axa.text(v * 1.12 if v > 0 else 1, b.get_y() + b.get_height() / 2,
                     f"{v:,}", va="center", ha="left", fontsize=6.5)
        axa.set_xscale("log")
        axa.set_xlim(1, max(vals) * 28.0 if vals else 100)
        axa.set_xlabel("Norovirus panel sequences (log scale)")
        axa.set_title(f"NoV immunotypes & evolutionary patterns (n={n_nov_typed:,})", fontsize=8.3)
        axa.tick_params(axis="y", labelsize=6.9)
        handles = [
            Patch(facecolor=C_ZHAO, edgecolor=C_INK, hatch="xxx", label="Evolving (NoV GII.4)"),
            Patch(facecolor=C_RIVM, edgecolor=C_INK, hatch="///", label="Static / emerging cand. (NoV GII.17)"),
            Patch(facecolor=C_TOOL, edgecolor=C_INK, label="Static"),
            Patch(facecolor=C_UNTYPED, edgecolor=C_INK, hatch="...", label="Not assessed"),
        ]
        axa.legend(handles=handles, fontsize=5.9, loc="lower right",
                   frameon=True, facecolor="white", framealpha=0.95)
        axa.grid(axis="x", alpha=0.25)
    panel(axa, "A")

    # Panel B: VP1 vs RdRp performance across both genera
    axb = fig.add_subplot(gs[0, 1])
    vp1_vals, rdrp_vals, vp1_lbls, rdrp_lbls, cat_labels = [], [], [], [], []
    if f_logo.exists():
        lg = pd.read_csv(f_logo)
        lg["fl"] = lg["flagged"].astype(str).str.lower().isin(["true", "1"])
        rem = lg[lg.role == "removed"]
        v2_k, v2_n = int(rem[rem.region == "orf2"]["fl"].sum()), int((rem.region == "orf2").sum())
        v1_k, v1_n = int(rem[rem.region == "orf1"]["fl"].sum()), int((rem.region == "orf1").sum())
        vp1_vals.append(100.0 * v2_k / v2_n); rdrp_vals.append(100.0 * v1_k / v1_n)
        vp1_lbls.append(f"{100.0*v2_k/v2_n:.1f}%"); rdrp_lbls.append(f"{100.0*v1_k/v1_n:.1f}%")
        cat_labels.append("NoV LOGO\nnovelty sens.")
    if f_tr.exists():
        tr = pd.read_csv(f_tr)
        sg = tr[tr.singleton & (tr.length == 0)]
        s2_k, s2_n = int((sg[sg.region == "VP1"]["outcome"] == "correct").sum()), int((sg.region == "VP1").sum())
        s1_k, s1_n = int((sg[sg.region == "RdRp"]["outcome"] == "correct").sum()), int((sg.region == "RdRp").sum())
        vp1_vals.append(100.0 * s2_k / s2_n); rdrp_vals.append(100.0 * s1_k / s1_n)
        # Small denominators: show exact k/n counts rather than headline percentages
        vp1_lbls.append(f"{s2_k}/{s2_n}"); rdrp_lbls.append(f"{s1_k}/{s1_n}")
        cat_labels.append("SaV singleton\nuntypeable")
    vp1_vals.append(464 / 510 * 100.0); rdrp_vals.append(229 / 510 * 100.0)
    vp1_lbls.append("91.0%"); rdrp_lbls.append("44.9%")
    cat_labels.append("SaV GenBank\ntyping rate")

    x = np.arange(len(cat_labels))
    w = 0.34
    b1 = axb.bar(x - w / 2, vp1_vals, w, color=C_TOOL, edgecolor=C_INK, lw=0.6, label="VP1 (capsid)")
    b2 = axb.bar(x + w / 2, rdrp_vals, w, color=C_RIVM, edgecolor=C_INK, lw=0.6, hatch="///", label="RdRp (polymerase)")
    for bars, lbls in ((b1, vp1_lbls), (b2, rdrp_lbls)):
        for b, txt in zip(bars, lbls):
            h = b.get_height()
            axb.text(b.get_x() + b.get_width() / 2, h + 1.8, txt,
                     ha="center", va="bottom", fontsize=6.6, fontweight="bold")
    axb.set_xticks(x)
    axb.set_xticklabels(cat_labels, fontsize=7.2)
    axb.set_ylim(0, 125)
    axb.set_ylabel("Percentage (%)")
    axb.set_title("VP1 vs RdRp performance")
    axb.legend(fontsize=7.0, loc="upper right")
    axb.grid(axis="y", alpha=0.25)
    panel(axb, "B")

    # Panel C: Sapovirus recombination calibration across Zhao et al. Table 3 (13 strains)
    axc = fig.add_subplot(gs[0, 2])
    if f_rec.exists():
        rec = pd.read_csv(f_rec).fillna("")
        rec["score_f"] = pd.to_numeric(rec["score"], errors="coerce")
        rec["is_pos"] = rec["expect"].astype(str).str.lower() == "true"
        rec = rec.sort_values("score_f", ascending=True).reset_index(drop=True)
        y = np.arange(len(rec))
        for yi, r in enumerate(rec.itertuples()):
            mk = "o" if r.is_pos else "X"
            sz = 42 if r.is_pos else 74
            col = C_TOOL if r.status == "strong" else C_WRONG
            lstyle = "-" if r.is_pos else "--"
            axc.hlines(yi, 0.55, r.score_f, color=col, lw=1.7, ls=lstyle, alpha=0.85)
            axc.scatter([r.score_f], [yi], s=sz, color=col, marker=mk, zorder=4, edgecolors=C_INK, linewidths=0.5)
            axc.text(r.score_f + 0.008, yi, f"{r.score_f:.3f}", va="center", ha="left",
                     fontsize=6.3, color=C_INK, fontweight="bold" if not r.is_pos else "normal")
        ylabels = [
            f"{r.accession} ({r.dual})" if r.is_pos else f"{r.accession} [neg. ctrl]"
            for r in rec.itertuples()
        ]
        axc.set_yticks(y)
        axc.set_yticklabels(ylabels, fontsize=6.1)
        for tick, r in zip(axc.get_yticklabels(), rec.itertuples()):
            if not r.is_pos:
                tick.set_color(C_WRONG)
                tick.set_fontweight("bold")
        axc.set_xlim(0.55, 0.96)
        axc.set_xlabel("Recombination score (tier rules govern)")
        axc.set_title("SaV recombination calibration (Zhao et al., 2024)")
        handles = [
            Line2D([0], [0], marker="o", color=C_TOOL, ls="-", markerfacecolor=C_TOOL, markeredgecolor=C_INK, ms=5.5, label="Confirmed (strong)"),
            Line2D([0], [0], marker="X", color=C_WRONG, ls="--", markerfacecolor=C_WRONG, markeredgecolor=C_INK, ms=6.5, label="JN420370 (possible)"),
        ]
        axc.legend(handles=handles, fontsize=6.2, loc="lower right")
        axc.grid(axis="x", alpha=0.25)
    panel(axc, "C")

    save(fig, out_dir, "figure10_dual_and_immunotypes")


def figure11_threshold_calibration(out_dir):
    """Fig S7: Bootstrap support (50-95%) and aligned-site (170-300 nt) threshold calibration."""
    f = BENCH / "benchmark_zenodo" / "zenodo_comparison.csv"
    pcr_meta, pcr_sweep = _load_insilico_pcr()
    if not f.exists() and (pcr_sweep is None or len(pcr_sweep) == 0):
        print("  SKIP figure11_threshold_calibration: missing zenodo_comparison.csv and insilico_pcr")
        return

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(11.6, 4.5),
                                     gridspec_kw={"wspace": 0.30})

    # Panel A: Bootstrap threshold sweep (50-95%) on 1,057 simulated Region C amplicons
    if f.exists():
        c = pd.read_csv(f).fillna("")
        s = c[c.expected_genotype != ""].copy()
        s["typed"] = ~s.called_genotype.isin(["", "unassigned"])
        s["ok"] = s.called_genotype == s.expected_genotype
        sup = pd.to_numeric(s.support, errors="coerce").fillna(-1.0)
        n_total = len(s)
        ths = np.arange(50, 96, 5)
        precs, crs, f1s, wrong_acc = [], [], [], []
        for t in ths:
            acc = s.typed & (sup >= t)
            n_acc = int(acc.sum())
            n_ok = int((acc & s.ok).sum())
            pr = (n_ok / n_acc * 100.0) if n_acc else np.nan
            cr = (n_acc / n_total * 100.0) if n_total else 0.0
            rec = (n_ok / n_total * 100.0) if n_total else 0.0
            f1 = (2 * pr * rec / (pr + rec)) if (pr + rec) > 0 else 0.0
            precs.append(pr)
            crs.append(cr)
            f1s.append(f1)
            wrong_acc.append(n_acc - n_ok)

        ax_a.plot(ths, precs, marker="o", ms=5.5, lw=1.9, color=C_TOOL,
                  label="Accepted precision (%)")
        ax_a.plot(ths, crs, marker="s", ms=5.0, lw=1.8, ls="--", color=C_RIVM,
                  label="Accepted call rate (%)")
        ax_a.plot(ths, f1s, marker="^", ms=5.0, lw=1.6, ls=":", color=C_ZHAO,
                  label="F1 score (%)")
        ax_a.axvline(70, color=C_INK, ls="--", lw=1.1, alpha=0.8)
        idx70 = list(ths).index(70)
        ax_a.scatter([70], [precs[idx70]], s=85, color=C_TOOL, edgecolor=C_INK, zorder=6)
        w_err = wrong_acc[idx70]
        ax_a.annotate(
            f"Default 70%:\n{precs[idx70]:.1f}% prec., {crs[idx70]:.1f}% CR\n({w_err} {'error' if w_err == 1 else 'errors'} / {int(round(crs[idx70]*n_total/100))})",
            xy=(70, precs[idx70]), xytext=(53, 84),
            fontsize=6.8,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#C8CCD0", alpha=0.95),
            arrowprops=dict(arrowstyle="->", color=C_INK, lw=0.8),
        )
        ax_a.set_xlim(48, 97)
        ax_a.set_ylim(68, 102)
        ax_a.set_xlabel("Bootstrap support threshold (%)")
        ax_a.set_ylabel("Performance (%)")
        ax_a.set_title("Tamura\u2013Nei (TN93) neighbour-joining\nbootstrap calibration (NoV Region C, n = 1,057)")
        ax_a.legend(fontsize=7.0, loc="lower left")
        ax_a.grid(alpha=0.25)
    panel(ax_a, "A")

    # Panel B: Aligned-site threshold sweep (170-300 nt trimmed) across flagship genotyping assays
    if pcr_sweep is not None and len(pcr_sweep) > 0:
        flagship = [
            ("NoV_GII_RegB_MON431_MON433",  "orf1", "NoV GII RegB RdRp (172 nt)",  C_RIVM, "s", "-"),
            ("NoV_GII_RegD_CapD3_CapC",     "orf2", "NoV GII RegD VP1 (214 nt)",   C_ZHAO, "^", "-"),
            ("NoV_RegA_JV12Y_JV13I",        "orf1", "NoV RegA RdRp (285 nt)",      P[4] if len(P) > 4 else "#4E79A7", "D", "--"),
            ("NoV_GII_RegC_G2SK",           "orf2", "NoV GII RegC VP1 (302 nt)",   C_TOOL, "o", "-"),
            ("NoV_GII_PolCap_MON431_G2SKR", "dual", "NoV GII Dual PolCap (527 nt)", C_WRONG, "v", "--"),
            ("NoV_GI_PolCap_MON432_G1SKR",  "dual", "NoV GI Dual PolCap (540 nt)",  P[6] if len(P) > 6 else "#00B2A9", "P", ":"),
        ]
        xs = [170, 200, 250, 300]
        tr = pcr_sweep[pcr_sweep.amplicon_mode == "trimmed"].copy()
        for aid, lvl, lab, col, mk, ls in flagship:
            ys = []
            for ms in xs:
                row = tr[(tr.assay_id == aid) & (tr.level == lvl) & (tr.min_sites == ms)]
                ys.append(float(row.iloc[0]["accepted_call_rate"]) * 100.0 if len(row) else 0.0)
            ax_b.plot(xs, ys, marker=mk, ms=5.5, lw=1.7, ls=ls, color=col, label=lab)
        ax_b.axvline(170, color=C_RIVM, ls=":", lw=1.1, alpha=0.9)
        ax_b.axvline(200, color=C_TOOL, ls=":", lw=1.1, alpha=0.9)
        ax_b.axvline(300, color=C_WRONG, ls=":", lw=1.1, alpha=0.9)
        ax_b.text(171.5, 4.0, "Default\nRdRp (170)", fontsize=6.4, color=C_RIVM, ha="left", va="bottom", fontweight="bold")
        ax_b.text(201.5, 4.0, "Default\nVP1 (200)", fontsize=6.4, color=C_TOOL, ha="left", va="bottom", fontweight="bold")
        ax_b.text(298.0, 4.0, "Strict\n(300 nt)", fontsize=6.4, color=C_WRONG, ha="right", va="bottom", fontweight="bold")
        ax_b.set_xticks(xs)
        ax_b.set_xlim(162, 308)
        ax_b.set_ylim(-4, 105)
        ax_b.set_xlabel("Minimum aligned informative sites (primer-trimmed nt)")
        ax_b.set_ylabel("Accepted call rate (%)")
        ax_b.set_title(r"Aligned-site threshold calibration ($\mathit{in\text{-}silico}$ PCR,"
                       "\naccepted precision 99.4\u2013100.0% across all passing points)")
        ax_b.legend(fontsize=6.4, loc="lower left", bbox_to_anchor=(0.01, 0.22), framealpha=0.93)
        ax_b.grid(alpha=0.25)
    panel(ax_b, "B")

    fig.tight_layout()
    save(fig, out_dir, "figure11_threshold_calibration")


# ============================= Fig S8: RT-qPCR in-silico genogroup specificity
def figure12_rtqpcr_specificity(out_dir):
    rtq_path = BENCH / "rtqpcr_specificity.tsv"
    if not rtq_path.exists():
        print(f"  SKIP figure12_rtqpcr_specificity: {rtq_path} missing")
        return
    rtq = pd.read_csv(rtq_path, sep="\t")
    rtq_pp = rtq[rtq["mode"] == "primers_plus_probe"].copy()
    assays = [
        ("ISO15216_GI_QNIF4_NV1LCR",   "ISO 15216 GI (QNIF4/NV1LCR + NVGG1p)",  "NoV GI"),
        ("Kageyama_GI_COG1F_COG1R",    "Kageyama GI (COG1F/COG1R + RING1a/b)",  "NoV GI"),
        ("ISO15216_GII_QNIF2_COG2R",   "ISO 15216 GII (QNIF2/COG2R + QNIFS)",   "NoV GII"),
        ("Kageyama_GII_COG2F_COG2R",   "Kageyama GII (COG2F/COG2R + RING2-TP)", "NoV GII"),
        ("Jothikumar_GII_JJV2F_COG2R", "Jothikumar GII (JJV2F/COG2R + RING2)",  "NoV GII"),
    ]
    all_groups = [
        ("NoV GI",                    "NoV GI"),
        ("NoV GII",                   "NoV GII"),
        ("NoV GIX",                   "NoV GIX"),
        ("NoV GVIII",                 "NoV GVIII"),
        ("NoV GIV",                   "NoV GIV"),
        ("NoV other (GIII/V-VII/X)",  "NoV other\n(GIII/V-VII/X)"),
        ("Sapovirus",                 "Sapovirus"),
    ]
    lk = {(r.assay_id, r.detected_genogroup): r for r in rtq_pp.itertuples()}
    groups = [
        (grp, short) for grp, short in all_groups
        if (lk.get((assays[0][0], grp)) is not None and int(lk[(assays[0][0], grp)].n_group_2kb) > 0)
    ] or all_groups

    fig, ax_rtq = plt.subplots(figsize=(10.4, 3.8))
    cmap_on = LinearSegmentedColormap.from_list("on_blue", ["#F4F6F8", "#9EC2E6", C_TOOL])
    cmap_off = LinearSegmentedColormap.from_list("off_red", ["#F4F6F8", "#F4B6A4", C_WRONG])
    ax_rtq.set_xlim(-0.5, len(groups) - 0.5)
    ax_rtq.set_ylim(len(assays) - 0.5, -0.5)
    for i, (aid, _, tgt) in enumerate(assays):
        for j, (grp, _) in enumerate(groups):
            r = lk.get((aid, grp))
            pct = float(r.pct_of_2kb) if r is not None else 0.0
            nh = int(r.n_hits_2kb) if r is not None else 0
            ng = int(r.n_group_2kb) if r is not None else 0
            is_tgt = (grp == tgt)
            fc = cmap_on(pct / 100.0) if is_tgt else cmap_off(pct / 100.0)
            ec = C_INK if is_tgt else "white"
            lw = 1.6 if is_tgt else 1.2
            is_off_hit = (not is_tgt and nh > 0)
            hatch = "///" if is_off_hit else ""
            rect = Rectangle((j - 0.5, i - 0.5), 1.0, 1.0,
                             facecolor=fc, edgecolor=ec, linewidth=lw, hatch=hatch)
            ax_rtq.add_patch(rect)
            if nh == 0:
                txt, tcol, fw = "0%", "#777777", "normal"
            else:
                txt = f"{pct:.1f}%\n({nh}/{ng})"
                tcol = "white" if pct >= 55 else C_INK
                fw = "bold" if (is_tgt or pct >= 20) else "normal"
            tbbox = dict(boxstyle="round,pad=0.14", fc=fc, ec="none", alpha=0.88) if is_off_hit else None
            ax_rtq.text(j, i, txt, ha="center", va="center", fontsize=7.0,
                        color=tcol, fontweight=fw, bbox=tbbox)

    col_lbls = []
    for grp, short in groups:
        r0 = lk.get((assays[0][0], grp))
        ng = int(r0.n_group_2kb) if r0 is not None else 0
        col_lbls.append(f"{short}\n(n={ng:,})")
    ax_rtq.set_xticks(range(len(groups)))
    ax_rtq.set_xticklabels(col_lbls, fontsize=7.4)
    ax_rtq.set_yticks(range(len(assays)))
    ax_rtq.set_yticklabels([a_[1] for a_ in assays], fontsize=7.4)
    for spine in ax_rtq.spines.values():
        spine.set_visible(False)
    ax_rtq.tick_params(length=0)
    ax_rtq.set_title(
        r"$\mathit{In\text{-}silico}$ genogroup specificity of routine NoV GI/GII RT-qPCR assays"
        "\n(primers + probe; >= 2 kb GenBank templates; boxed = intended target, hatched red = off-target cross-reactivity)",
        fontsize=8.6,
    )
    fig.tight_layout()
    save(fig, out_dir, "figure12_rtqpcr_specificity")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=str(Path(__file__).resolve().parent.parent / "figures"))
    a = ap.parse_args()
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    print(f"writing figures to {out}  (palette: {PALETTE})")
    for fn in (figure0_workflow_and_genomes, figure_amplicons, figure1, figure2, figure3,
               figure4, figure5, figure6, figure8_novelty_and_recomb, figure9_antigenic_module,
               figure10_dual_and_immunotypes, figure11_threshold_calibration,
               figure12_rtqpcr_specificity):
        print(fn.__name__)
        try:
            fn(out)
        except Exception as e:
            import traceback
            print(f"  FAILED {fn.__name__}: {type(e).__name__}: {e}")
            traceback.print_exc(limit=3)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
