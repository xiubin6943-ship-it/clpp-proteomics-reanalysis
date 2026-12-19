#!/usr/bin/env python3
"""Supporting Information Figure S1: the full 17-row design matrix.

This is the matrix that was panel A of the earlier Figure 2.  It is moved to
SI so that the main figure can show the OR ranges and significance counts at
a readable size.  Values are read from fig2C_design_matrix.csv.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Rectangle

from fig_style import INK, GREY, BLUE, apply_style

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "figure_source"
OUT = ROOT / "final"
OUT.mkdir(exist_ok=True)
apply_style()

UNIT_FILL = {
    "accession": "#E8F1F8",
    "gene": "#E4F3EA",
    "group": "#FCEBDD",
    "gn": "#EEE8F5",
}


def make_s1():
    df = pd.read_csv(SRC / "fig2C_design_matrix.csv")
    assert len(df) == 17

    fig = plt.figure(figsize=(7.0, 7.2))
    ax = fig.add_axes([0.02, 0.11, 0.96, 0.82])
    ax.set_xlim(0, 1); ax.set_ylim(0, len(df) + 2.2); ax.axis("off")

    headers = ["Analysis", "Unit", "Candidate set", "Background", "n / N"]
    col_x = [0.01, 0.13, 0.27, 0.50, 0.78]
    ax.text(0.0, len(df) + 1.55, "Figure S1. Design matrix of the 17 retained specifications",
            fontsize=10, fontweight="bold", color=INK, ha="left", va="center")
    for x, h in zip(col_x, headers):
        ax.text(x, len(df) + 0.75, h, fontsize=8.8, fontweight="bold",
                color=INK, ha="left", va="center")
    ax.plot([0, 1], [len(df) + 0.45, len(df) + 0.45], color="#888888", lw=0.7)

    for i, r in df.iterrows():
        y = len(df) - i - 0.1
        if i % 2 == 0:
            ax.add_patch(Rectangle((0, y - 0.48), 1, 0.96, facecolor="#F5F7F9",
                                   edgecolor="none", zorder=0))
        ax.add_patch(Rectangle((col_x[1] - 0.005, y - 0.36), 0.115, 0.72,
                               facecolor=UNIT_FILL[r["unit"]], edgecolor="none",
                               zorder=1))
        label = r["spec_id"] + ("†" if r["spec_id"] == "A08" else "")
        vals = [label, r["unit"], r["candidate"], r["background"],
                f'{int(r["n_candidates"])} / {int(r["n_background"]):,}']
        for j, (x, v) in enumerate(zip(col_x, vals)):
            ax.text(x + 0.004, y, v, fontsize=8.6,
                    fontweight="bold" if (j == 0 and r["spec_id"] == "A08") else "normal",
                    color=INK, ha="left", va="center", zorder=2)

    fig.savefig(OUT / "Figure_S1.png", dpi=600)
    fig.savefig(OUT / "Figure_S1.pdf")
    fig.savefig(OUT / "Figure_S1.svg")
    plt.close(fig)
    print("wrote Figure_S1.png/pdf")


if __name__ == "__main__":
    make_s1()
