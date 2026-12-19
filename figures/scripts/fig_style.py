"""Shared JPR publication-figure style.

All figures are designed at the JPR double-column width (6.5 in) so that a
7 pt label remains 7 pt when the figure is placed at 100 % in the manuscript.
The palette is Okabe-Ito derived and checked for colour-vision deficiency and
grayscale separation. The panel data are listed in FIGURE_SOURCE_DATA_MANIFEST.tsv.
The reference tables in data/frozen/ are checked against INPUT_MANIFEST.tsv.
"""

from __future__ import annotations

import matplotlib as mpl
import matplotlib.pyplot as plt

FIG_W = 6.5
FIG_H_2 = 5.7
FIG_H_4 = 5.7

# Okabe-Ito derived, colour-blind safe.
BLUE = "#08519C"
BLUE_LIGHT = "#92C5DE"
ORANGE = "#E69F00"
ORANGE_LIGHT = "#F4A582"
AMBER = "#E69F00"
GREEN = "#1B8A5A"
TEAL = "#1B8A7A"
RED = "#B2182B"
GREY = "#6E6E6E"
GREY_MID = "#9E9E9E"
GREY_LIGHT = "#D9D9D9"
GREY_PALE = "#F2F2F2"
INK = "#1A1A1A"

FONT = "DejaVu Sans"


def apply_style() -> None:
    mpl.rcParams.update({
        "font.family": FONT,
        "font.size": 7.4,
        "axes.titlesize": 8.8,
        "axes.labelsize": 7.4,
        "xtick.labelsize": 7.0,
        "ytick.labelsize": 7.0,
        "legend.fontsize": 6.6,
        "axes.linewidth": 0.65,
        "axes.edgecolor": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.4,
        "ytick.major.size": 2.4,
        "lines.linewidth": 0.9,
        "patch.linewidth": 0.6,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.facecolor": "white",
        "savefig.edgecolor": "white",
        "figure.facecolor": "white",
    })


def panel_letter(fig, x, y, letter, size=10.5):
    fig.text(x, y, letter, fontsize=size, fontweight="bold", color=INK,
             ha="left", va="top")


def save_all(fig, outdir, stem):
    """Write editable vector PDF/SVG and a 600 dpi PNG preview."""
    from pathlib import Path
    outdir = Path(outdir)
    fig.savefig(outdir / f"{stem}.pdf")
    fig.savefig(outdir / f"{stem}.svg")
    fig.savefig(outdir / f"{stem}.png", dpi=600)
    plt.close(fig)
