#!/usr/bin/env python3
"""Figure S2: term-level significance-status changes in PXD052252.

Each row is one term x one variant specification.  The open point is the
reference specification q (q_r0); the filled point is the variant q (q_var).
A crossing of q = 0.05 is a status change, not a pathway-change rate.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from fig_style import FIG_W, BLUE, ORANGE, GREY, INK, apply_style

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT.parent / "data" / "frozen"
OUT = ROOT / "final"
OUT.mkdir(exist_ok=True)
apply_style()


def short(s, n=42):
    s = str(s)
    return s if len(s) <= n else s[: n - 1] + "…"


def panel(ax, d, title):
    d = d.reset_index(drop=True)
    y = np.arange(len(d))[::-1]
    for yi, r in zip(y, d.itertuples()):
        q0, q1 = float(r.q_r0), float(r.q_var)
        color = BLUE if r.direction == "gained" else ORANGE
        ax.plot([q0, q1], [yi, yi], color=color, lw=1.4, zorder=2)
        ax.plot(q0, yi, "o", ms=4.2, mfc="white", mec=color, mew=0.9, zorder=3)
        ax.plot(q1, yi, "o", ms=4.4, color=color, zorder=4)
        ax.text(1.5, yi, r.direction, va="center", ha="left", fontsize=6.8,
                color=color)
    ax.axvline(0.05, color=GREY, lw=0.8, ls=(0, (3, 2)), zorder=1)
    ax.set_xscale("log")
    ax.set_xlim(1e-5, 5.0)
    ax.set_ylim(-0.7, len(d) - 0.3)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{short(r.term_name)}  [{r.spec_id}]" for r in d.itertuples()],
                       fontsize=6.9)
    ax.set_xlabel("BH q value (log scale)", fontsize=7.2, labelpad=2)
    ax.set_title(title, fontsize=8.6, fontweight="bold", loc="left", pad=4)
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="x", labelsize=6.9)


def make():
    d = pd.read_csv(SRC / "Table_S5b_PXD052252_q_crossings.tsv", sep="\t")
    d["contrast"] = pd.to_numeric(d["manuscript_contrast"], errors="coerce")
    assert set(d.contrast.unique()) == {1, 2}
    assert len(d) == 16

    fig = plt.figure(figsize=(FIG_W, 7.2))
    ax1 = fig.add_axes([0.40, 0.565, 0.54, 0.315])
    ax2 = fig.add_axes([0.40, 0.145, 0.54, 0.315])
    panel(ax1, d[d.contrast == 1], "Contrast 1: WT vs ΔmnmA")
    panel(ax2, d[d.contrast == 2], "Contrast 2: WT vs ΔtusA")

    fig.text(0.02, 0.985,
             "Term-level significance-status changes in PXD052252",
             fontsize=9.2, fontweight="bold", color=INK, ha="left", va="top")
    fig.text(0.02, 0.945,
             "Each row is one term × one variant specification.  Open = reference q; filled = variant q.\n"
             "A crossing of q = 0.05 is a status change, not a pathway-change rate.",
             fontsize=6.9, color=GREY, ha="left", va="top", linespacing=1.25)
    fig.text(0.02, 0.018,
             "Both contrasts share the WT reference.  The 24 specifications and 22 comparisons come from one public study;\n"
             "they are not independent experiments.  16 term-level changes are not 16/22 pathways changed.",
             fontsize=6.9, color=GREY, ha="left", va="bottom", linespacing=1.25)

    fig.savefig(OUT / "Figure_S2.png", dpi=600)
    fig.savefig(OUT / "Figure_S2.pdf")
    fig.savefig(OUT / "Figure_S2.svg")
    plt.close(fig)
    print("wrote Figure_S2.png/pdf")


if __name__ == "__main__":
    make()
