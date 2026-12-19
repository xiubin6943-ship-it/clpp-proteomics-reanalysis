#!/usr/bin/env python3
"""Figure 2 (redesign): the full 7-category x 8-setting OR matrix plus ranges.

Panel A is a heatmap of all 56 category-setting combinations.  Panel B keeps
the min-max range across the eight settings and the count of settings with
BH q < 0.05.  The eight settings are four identity units x two background
definitions; they are overlapping specifications, not independent
validations.  The full 17-row design matrix remains Figure S1.

Every plotted value is read from fig2A_identity_level_OR.csv.  The script
asserts the 56-row shape, the eight levels, the seven categories, and the
q < 0.05 counts before drawing.
"""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm, to_rgb
from matplotlib.patches import Rectangle

from fig_style import (FIG_W, FIG_H_2, BLUE, ORANGE, AMBER, GREY, GREY_LIGHT,
                       GREY_PALE, INK, apply_style, panel_letter, save_all)

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "figure_source"
OUT = ROOT / "final"
AUDIT = ROOT / "audit"
OUT.mkdir(exist_ok=True)
AUDIT.mkdir(exist_ok=True)
apply_style()
matplotlib.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
})

ORDER = [
    ("Envelope/transport/secretion", "Envelope"),
    ("Information flow", "Information flow"),
    ("Cofactor/heme/iron/respiration", "Cofactor"),
    ("Other annotated", "Other annotated†"),
    ("Central/secondary metabolism", "Metabolism"),
    ("Proteostasis/QC", "Proteostasis"),
    ("Unannotated", "Unannotated†"),
]

LEVELS = [
    ("ACC_ELIG", "Accession", "elig.", "2,076/337"),
    ("ACC_ALL", "Accession", "all", "2,207/337"),
    ("GROUP_ELIG", "Identity\ngroup", "elig.", "2,069/337"),
    ("GROUP_ALL", "Identity\ngroup", "all", "2,200/337"),
    ("GENE_ELIG", "Gene", "elig.", "1,801/297"),
    ("GENE_ALL", "Gene", "all", "1,917/297"),
    ("GN_ELIG", "GN", "elig.", "2,071/337"),
    ("GN_ALL", "GN", "all", "2,202/337"),
]

# Blue -> near-white -> orange.  Blue is below OR=1, orange above OR=1.
CMAP = LinearSegmentedColormap.from_list(
    "jpr_div",
    ["#08519C", "#6BAED6", "#F7F7F7", "#FDD49E", "#E69F00"],
)
# Range covers every observed log2(OR): min -0.877 (OR 0.544), max 2.445
# (OR 5.447).  The earlier vmax=1.2 clipped the two zero-cell estimates.
NORM = TwoSlopeNorm(vmin=-1.0, vcenter=0.0, vmax=2.5)


def relative_luminance(rgb) -> float:
    r, g, b = rgb
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def make_figure2():
    df = pd.read_csv(SRC / "fig2A_identity_level_OR.csv")
    counts = pd.read_csv(SRC / "fig2B_significant_levels.csv")
    cdict = dict(zip(counts["category"], counts["n_levels_q_lt_0.05"]))

    assert len(df) == 56, "Table S2 identity-level slice must contain 56 rows"
    assert set(df["category_display"]) == {c for c, _ in ORDER}
    assert set(df["level_id"]) == {lv for lv, *_ in LEVELS}
    assert df.groupby("category_display").size().eq(8).all()
    assert df.groupby("level_id").size().eq(7).all()

    # q < 0.05 counts must agree with the source count table
    for cat, _ in ORDER:
        n = int((df[df["category_display"] == cat]["q"] < 0.05).sum())
        assert n == int(cdict[cat]), (cat, n, cdict[cat])

    fig = plt.figure(figsize=(FIG_W, FIG_H_2))

    # ------------------------------------------------------------------
    # A. heatmap of all 56 cells
    # ------------------------------------------------------------------
    axH = fig.add_axes([0.205, 0.455, 0.585, 0.385])
    axH.set_xlim(0, 8)
    axH.set_ylim(7, 0)
    axH.set_xticks(np.arange(8) + 0.5)
    axH.set_yticks(np.arange(7) + 0.5)
    axH.set_xticklabels(
        [f"{elig}\n{n_n}" for _, _unit, elig, n_n in LEVELS],
        fontsize=5.9, linespacing=1.12,
    )
    axH.set_yticklabels([lab for _, lab in ORDER], fontsize=7.4)
    axH.xaxis.tick_top()
    axH.tick_params(axis="x", length=0, pad=3)
    axH.tick_params(axis="y", length=0, pad=4)
    for spine in axH.spines.values():
        spine.set_visible(False)

    for tick, (_, lab) in zip(axH.get_yticklabels(), ORDER):
        if lab.endswith("†"):
            tick.set_fontstyle("italic")

    for i, (lv, *_rest) in enumerate(LEVELS):
        for j, (cat, _lab) in enumerate(ORDER):
            row = df[(df["level_id"] == lv) & (df["category_display"] == cat)].iloc[0]
            OR = float(row["OR"])
            q = float(row["q"])
            assert OR > 0 and math.isfinite(OR)
            log2or = math.log2(OR)
            color = CMAP(NORM(log2or))
            zero_cell = int(row["a"]) == 0 and int(row["c"]) == 0

            axH.add_patch(Rectangle((i, j), 1, 1, facecolor=color,
                                    edgecolor="white", linewidth=0.8, zorder=1))
            if zero_cell:
                axH.add_patch(Rectangle((i + 0.02, j + 0.02), 0.96, 0.96,
                                        facecolor="none", edgecolor=INK,
                                        linewidth=1.1, zorder=4))

            text_color = "white" if relative_luminance(to_rgb(color)) < 0.42 else INK
            label = f"{OR:.2f}" + ("*" if zero_cell else "")
            axH.text(i + 0.5, j + 0.40, label, ha="center", va="center",
                     fontsize=6.2, color=text_color, zorder=5)
            if q < 0.05:
                dot_face = text_color
                dot_edge = "white" if text_color == INK else INK
                axH.scatter([i + 0.5], [j + 0.775], s=7.0, marker="o",
                            facecolor=dot_face, edgecolor=dot_edge,
                            linewidth=0.55, zorder=6)

    # unit-group labels above the column headers
    for x, lab in [(1, "Accession"), (3, "Identity group"),
                   (5, "Gene"), (7, "GN")]:
        axH.text(x, 1.20, lab, transform=axH.get_xaxis_transform(),
                 ha="center", va="bottom", fontsize=6.6, fontweight="bold",
                 color=INK)

    # colourbar spans the heatmap height; its label sits above the top tick
    cax = fig.add_axes([0.795, 0.455, 0.012, 0.385])
    sm = plt.cm.ScalarMappable(norm=NORM, cmap=CMAP)
    cb = fig.colorbar(sm, cax=cax, orientation="vertical",
                      ticks=[-1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5])
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(labelsize=6.2, length=1.5, width=0.5)
    # explicit log2 scale label: the colour, not the printed cell value, is log2(OR)
    fig.text(0.795, 0.856, "log₂(OR)", fontsize=6.3, color=INK,
             ha="left", va="bottom")

    # significance counts at the right; kept clear of the colourbar tick labels
    axN = fig.add_axes([0.860, 0.455, 0.125, 0.385])
    axN.set_xlim(0, 1)
    axN.set_ylim(7, 0)
    axN.axis("off")
    axN.text(0.0, -0.85, "q < 0.05", fontsize=6.3, fontweight="bold",
             color=INK, ha="left", va="bottom", clip_on=False)
    for j, (cat, _lab) in enumerate(ORDER):
        n = int(cdict[cat])
        axN.text(0.02, j + 0.5, f"{n}/8", fontsize=7.2,
                 color=INK if n > 0 else GREY, ha="left", va="center")

    fig.text(0.015, 0.985, "A", fontsize=10.5, fontweight="bold", color=INK,
             ha="left", va="top")
    fig.text(0.045, 0.982, "Category × analysis-setting odds ratios (56 cells)",
             fontsize=8.6, fontweight="bold", color=INK, ha="left", va="top")

    # ------------------------------------------------------------------
    # B. min-max ranges and q counts
    # ------------------------------------------------------------------
    axB = fig.add_axes([0.205, 0.075, 0.585, 0.270])
    axB.set_xscale("log")
    axB.set_xlim(0.48, 7.4)
    axB.set_ylim(-0.6, 7.3)
    ypos = np.arange(len(ORDER))[::-1]
    for y in ypos:
        axB.hlines(y, 0.48, 5.9, color="#EFEFEF", lw=0.5, zorder=0)

    for y, (cat, _lab) in zip(ypos, ORDER):
        g = df[df["category_display"] == cat]
        lo, hi = float(g["OR"].min()), float(g["OR"].max())
        axB.hlines(y, lo, hi, color=GREY, lw=1.7, zorder=1)
        for val, is_max in ((lo, False), (hi, True)):
            if cat == "Unannotated" and is_max:
                axB.scatter(val, y, s=17, marker="D", facecolor="white",
                            edgecolor=ORANGE, linewidth=0.9, zorder=3)
                axB.text(val * 1.05, y + 0.22, "*", fontsize=7.0,
                         color=ORANGE, ha="left", va="center")
            else:
                axB.scatter(val, y, s=15, color=ORANGE if val > 1 else BLUE,
                            edgecolor="white", linewidth=0.35, zorder=3)
        axB.text(6.35, y, f"{int(cdict[cat])}/8", fontsize=7.2,
                 color=INK if int(cdict[cat]) > 0 else GREY,
                 ha="left", va="center")

    axB.axvline(1.0, color=GREY, lw=0.7, ls=(0, (2.4, 2.0)), zorder=0)
    # B rows must be attributable to the seven categories, not inferred from A
    axB.set_yticks(ypos)
    axB.set_yticklabels([lab for _, lab in ORDER], fontsize=6.4)
    axB.tick_params(axis="y", length=0, pad=4)
    for tick, (_, lab) in zip(axB.get_yticklabels(), ORDER):
        if lab.endswith("†"):
            tick.set_fontstyle("italic")
    axB.set_xticks([0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0])
    axB.set_xticklabels(["0.5", "0.7", "1.0", "1.5", "2.0", "3.0", "5.0"],
                        fontsize=7.0)
    axB.minorticks_off()
    axB.set_xlabel("Odds ratio (log scale)", fontsize=7.3, labelpad=3)
    for s in ["top", "right", "left"]:
        axB.spines[s].set_visible(False)
    axB.text(7.25, 7.22, "q < 0.05", fontsize=6.3, fontweight="bold",
             color=INK, ha="right", va="top")

    fig.text(0.015, 0.375, "B", fontsize=10.5, fontweight="bold", color=INK,
             ha="left", va="top")
    fig.text(0.045, 0.372, "Range across the eight settings (min–max, not 95% CI)",
             fontsize=8.6, fontweight="bold", color=INK, ha="left", va="top")

    # ------------------------------------------------------------------
    # panel alignment gate (A and B share left/right edges and width)
    # ------------------------------------------------------------------
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from audit_panel_alignment import require_matplotlib_panel_alignment
    require_matplotlib_panel_alignment(
        fig,
        axes=[axH, axB],
        panel_ids={axH: "a", axB: "b"},
        column_groups=[["a", "b"]],
        json_out=AUDIT / "Figure_2.alignment.json",
        overlay_svg=AUDIT / "Figure_2.alignment.svg",
        strict=False,
    )

    fig.savefig(OUT / "Figure_2.pdf")
    fig.savefig(OUT / "Figure_2.svg")
    fig.savefig(OUT / "Figure_2.png", dpi=600)
    plt.close(fig)
    print("wrote Figure_2.{pdf,svg,png}")


if __name__ == "__main__":
    make_figure2()
