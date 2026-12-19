#!/usr/bin/env python3
"""TOC/abstract graphic at the ACS actual size of 3.25 x 1.75 in.

The graphic keeps the three concepts (Identity, Annotation, Selection) and
removes the long title and the two-line bottom statement.  One shared-data
origin branches into the three definition layers; a single consequence line
states that the definitions change q.  No new experiment, mechanism, or
statistic is drawn.  This script writes PNG, PDF and SVG; the shipped
TOC_Graphic.tif is a retained pre-generated submission asset (not written here)
whose RGB pixels match the generated PNG.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

from fig_style import BLUE, ORANGE, GREEN, GREY, INK, apply_style

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "final"
OUT.mkdir(exist_ok=True)
apply_style()
matplotlib.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
})

W, H = 3.25, 1.75
NAVY = "#17324D"


def rounded(ax, x, y, w, h, edge, lw=1.1):
    ax.add_patch(FancyBboxPatch((x, y), w, h,
                                boxstyle="round,pad=0.010,rounding_size=0.030",
                                facecolor="white", edgecolor=edge, linewidth=lw))


def make_toc():
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.axis("off")

    box_bottom = 0.78
    box_h = 0.54
    box_w = 0.91
    gap = 0.08
    x0 = (W - 3 * box_w - 2 * gap) / 2
    xs = [x0, x0 + box_w + gap, x0 + 2 * (box_w + gap)]
    centers = [x + box_w / 2 for x in xs]

    # one shared-data origin, three parallel definition layers
    ax.text(W / 2, 1.635, "same data", ha="center", va="center",
            fontsize=7.3, color=GREY, fontweight="bold")
    # a bracket, not arrows: the three layers are parallel views of one dataset
    ax.plot([centers[0], centers[-1]], [1.520, 1.520], color=GREY, lw=0.6)
    for xc in centers:
        ax.plot([xc, xc], [1.520, box_bottom + box_h + 0.025],
                color=GREY, lw=0.6)

    # Identity: three bars of different lengths
    rounded(ax, xs[0], box_bottom, box_w, box_h, BLUE)
    for yy, ww in [(0.18, 0.58), (0.27, 0.44), (0.36, 0.31)]:
        ax.add_patch(Rectangle((xs[0] + 0.09, box_bottom + yy), ww, 0.040,
                               facecolor=BLUE, edgecolor="none"))

    # Annotation: three category cells of unequal width
    rounded(ax, xs[1], box_bottom, box_w, box_h, GREEN)
    for i, (c, ww) in enumerate([(BLUE, 0.20), (GREEN, 0.16), (ORANGE, 0.24)]):
        ax.add_patch(Rectangle((xs[1] + 0.10 + i * 0.23, box_bottom + 0.14),
                               ww, 0.26, facecolor=c, edgecolor="none"))

    # Selection: points below and above a threshold
    rounded(ax, xs[2], box_bottom, box_w, box_h, ORANGE)
    ax.plot([xs[2] + 0.08, xs[2] + 0.83],
            [box_bottom + 0.18, box_bottom + 0.18],
            color=INK, lw=0.8, ls=(0, (2, 1.5)))
    ax.scatter([xs[2] + 0.16, xs[2] + 0.30, xs[2] + 0.44],
               [box_bottom + 0.10, box_bottom + 0.18, box_bottom + 0.08],
               s=13, color=ORANGE, zorder=3)
    ax.scatter([xs[2] + 0.60, xs[2] + 0.74],
               [box_bottom + 0.28, box_bottom + 0.36],
               s=13, color=ORANGE, zorder=3)

    labels = ["Identity", "Annotation", "Selection"]
    subs = ["who is counted", "which category", "who enters the list"]
    for x, lab, sub, c in zip(xs, labels, subs, [BLUE, GREEN, ORANGE]):
        ax.text(x + box_w / 2, 0.690, lab, ha="center", va="center",
                fontsize=8.4, fontweight="bold", color=c)
        ax.text(x + box_w / 2, 0.560, sub, ha="center", va="center",
                fontsize=7.0, color=INK)

    # one short consequence line; no long bottom sentence
    ax.text(W / 2, 0.300, "different definitions  →  different q",
            ha="center", va="center", fontsize=7.5, fontweight="bold",
            color=NAVY)

    fig.savefig(OUT / "TOC_Graphic.png", dpi=600,
                facecolor="white", bbox_inches=None)
    fig.savefig(OUT / "TOC_Graphic.pdf", facecolor="white")
    fig.savefig(OUT / "TOC_Graphic.svg", facecolor="white")
    plt.close(fig)
    print("wrote TOC_Graphic.png/pdf/svg")


if __name__ == "__main__":
    make_toc()
