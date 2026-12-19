#!/usr/bin/env python3
"""Figure 3: annotation coverage, Information flow estimates, and the q-value
step trajectory.

The Mantel-Haenszel primary estimate and the +0.5-per-cell sensitivity are
both plotted and visually distinguished; the sensitivity is not the primary
estimate.  The GO shared/outside rows are unadjusted exploratory P values,
not q values.  Numbers are read from fig3A/3B/3C source files.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from fig_style import (FIG_W, BLUE, BLUE_LIGHT, ORANGE, TEAL, RED, GREY,
                       GREY_LIGHT, INK, apply_style)

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "figure_source"
OUT = ROOT / "final"
OUT.mkdir(exist_ok=True)
apply_style()


def make_figure3():
    cov = pd.read_csv(SRC / "fig3A_coverage.csv")
    est = pd.read_csv(SRC / "fig3B_information_flow_estimates.csv")
    traj = pd.read_csv(SRC / "fig3C_q_trajectory.csv")

    assert set(est["estimate"]) >= {"Keyword (MH, raw)", "Keyword (MH, +0.5)"}
    assert len(traj) == 6

    fig = plt.figure(figsize=(FIG_W, 6.0))

    # --------------------------------------------------------------
    # A. annotation coverage
    # --------------------------------------------------------------
    axA = fig.add_axes([0.085, 0.735, 0.325, 0.205])
    axA.set_title("Annotation coverage", fontsize=9.0, fontweight="bold",
                  loc="left", pad=5)
    axA.text(-0.24, 1.08, "A", transform=axA.transAxes, fontsize=11,
             fontweight="bold", ha="left", va="bottom")
    groups = ["Earlier\nanalysis", "Current\nanalysis"]
    bg = cov["background_pct"].to_numpy(float)
    cand = cov["candidate_pct"].to_numpy(float)
    x = np.arange(len(groups)); w = 0.33
    b1 = axA.bar(x - w / 2, bg, w, color=GREY, label="Background", edgecolor="none")
    b2 = axA.bar(x + w / 2, cand, w, color=ORANGE, label="Candidates", edgecolor="none")
    for bars in (b1, b2):
        for b in bars:
            axA.text(b.get_x() + b.get_width() / 2, b.get_height() + 1.8,
                     f"{b.get_height():.1f}%", ha="center", va="bottom", fontsize=7.0)
    axA.set_ylim(0, 128)
    axA.set_yticks([0, 25, 50, 75, 100])
    axA.set_ylabel("Annotated (%)", fontsize=7.6)
    axA.set_xticks(x); axA.set_xticklabels(groups, fontsize=7.4)
    axA.legend(frameon=False, loc="upper left", fontsize=7.0, ncol=2,
               handlelength=1.0, columnspacing=0.7, borderaxespad=0.1)
    for s in ["top", "right"]:
        axA.spines[s].set_visible(False)
    gap_earlier = float(cand[0] - bg[0])
    gap_current = float(cand[1] - bg[1])
    axA.text(0.0, -0.34,
             f"Gap: {gap_earlier:.1f} → {gap_current:.1f} points\n"
             "(unrounded; displayed values rounded).",
             transform=axA.transAxes, fontsize=7.0, color=GREY, va="top",
             linespacing=1.25)

    # --------------------------------------------------------------
    # B. forest plot
    # --------------------------------------------------------------
    axB = fig.add_axes([0.555, 0.51, 0.39, 0.43])
    axB.set_title("Information flow estimates", fontsize=9.0, fontweight="bold",
                  loc="left", pad=5)
    axB.text(-0.40, 1.05, "B", transform=axB.transAxes, fontsize=11,
             fontweight="bold", ha="left", va="bottom")

    rows = [
        ("Keyword (gene)", "source"),
        ("GO (whole)", "source"),
        ("KEGG (whole)", "source"),
        ("GO (shared)", "subset"),
        ("GO (outside)", "subset"),
        ("Keyword (acc.)", "unit"),
        ("Keyword (MH, raw)", "magnitude"),
        ("Keyword (MH, +0.5)", "sensitivity"),
    ]
    label_map = {
        "Keyword (gene)": "Keyword (gene)",
        "GO (whole)": "GO (whole)",
        "KEGG (whole)": "KEGG (whole)",
        "GO (shared)": "GO (shared)†",
        "GO (outside)": "GO (only)†",
        "Keyword (acc.)": "Keyword (acc.)",
        "Keyword (MH, raw)": "Keyword (MH)‡",
        "Keyword (MH, +0.5)": "MH +0.5‡ (sens.)",
    }
    color = {"source": BLUE, "subset": BLUE_LIGHT, "unit": ORANGE,
             "magnitude": TEAL, "sensitivity": TEAL}
    ypos = np.arange(len(rows))[::-1]
    for y, (name, kind) in zip(ypos, rows):
        r = est[est["estimate"] == name].iloc[0]
        orv, lo, hi = float(r["OR"]), float(r["ci_lo"]), float(r["ci_hi"])
        open_marker = kind == "sensitivity"
        axB.errorbar(orv, y, xerr=[[orv - lo], [hi - orv]], fmt="o",
                     ms=5.0, mfc="white" if open_marker else color[kind],
                     mec=color[kind], mew=1.0, color=color[kind],
                     ecolor=GREY, elinewidth=0.9, capsize=2.2, capthick=0.9,
                     linestyle="none", zorder=3)
        if open_marker:
            axB.plot([lo, hi], [y, y], color=color[kind], lw=0.9,
                     ls=(0, (2, 1.6)), zorder=2)
        if r["stat_type"] == "q":
            txt = f"q = {float(r['q']):.4g}"
        else:
            txt = f"P = {float(r['p']):.3g}"
        if name in ("GO (shared)", "GO (outside)"):
            txt += "*"
        axB.text(7.25, y, txt, va="center", ha="right", fontsize=7.0, color=INK)

    for ysep in (4.5, 2.5, 1.5):
        axB.axhline(ysep, color="#DDDDDD", lw=0.6, zorder=0)
    axB.axvline(1.0, color=GREY, lw=0.7, ls=(0, (2.2, 1.8)), zorder=1)
    axB.set_xscale("log")
    axB.set_xlim(0.30, 7.7)
    axB.set_ylim(-0.7, len(rows) - 0.3)
    axB.set_yticks(ypos)
    axB.set_yticklabels([label_map[n] for n, _ in rows], fontsize=7.0)
    axB.set_xticks([0.4, 0.6, 1.0, 1.5, 2.5, 4.0])
    axB.set_xticklabels(["0.4", "0.6", "1.0", "1.5", "2.5", "4.0"], fontsize=7.0)
    axB.minorticks_off()
    axB.set_xlabel("Odds ratio (log scale)", fontsize=7.4, labelpad=3)
    for s in ["top", "right"]:
        axB.spines[s].set_visible(False)

    handles = [
        plt.Line2D([], [], marker="o", ls="", color=BLUE, markersize=4.2,
                   label="Annotation source"),
        plt.Line2D([], [], marker="o", ls="", color=BLUE_LIGHT, markersize=4.2,
                   label="Post hoc subset"),
        plt.Line2D([], [], marker="o", ls="", color=ORANGE, markersize=4.2,
                   label="Unit change"),
        plt.Line2D([], [], marker="o", ls="", color=TEAL, markersize=4.2,
                   label="Magnitude adjustment"),
    ]
    axB.legend(handles=handles, frameon=False, loc="upper left",
               bbox_to_anchor=(0.0, -0.155), fontsize=7.0, ncol=2,
               handletextpad=0.2, columnspacing=0.7, labelspacing=0.25)

    # --------------------------------------------------------------
    # C. q trajectory
    # --------------------------------------------------------------
    axC = fig.add_axes([0.085, 0.10, 0.875, 0.22])
    axC.set_title("Information flow q value across analysis steps",
                  fontsize=9.0, fontweight="bold", loc="left", pad=5)
    axC.text(-0.065, 1.06, "C", transform=axC.transAxes, fontsize=11,
             fontweight="bold", ha="left", va="bottom")
    steps = traj["step"].tolist()
    q = traj["q_value"].to_numpy(float)
    xs = np.arange(len(steps))
    axC.plot(xs, q, "-", color=INK, lw=1.2, zorder=2)
    axC.scatter(xs, q, s=26, color="white", edgecolor=INK, linewidth=0.9, zorder=3)
    axC.scatter([1], [q[1]], s=40, color=ORANGE, edgecolor="white",
                linewidth=0.7, zorder=4)
    axC.axhline(0.05, color=RED, lw=0.9, ls=(0, (4, 2.5)), zorder=1)
    axC.text(len(steps) - 0.65, 0.054, "q = 0.05", color=RED, fontsize=7.0,
             ha="right", va="bottom",
             bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
    offsets = [(0, 5), (10, -12), (0, 8), (0, 8), (0, 8), (0, 8)]
    has = ["center", "left", "center", "center", "center", "center"]
    for xi, qv, off, ha in zip(xs, q, offsets, has):
        axC.annotate(f"{qv:.4g}", (xi, qv), textcoords="offset points",
                     xytext=off, ha=ha, fontsize=7.0, color=INK)
    axC.set_yscale("log")
    axC.set_ylim(0.0035, 0.42)
    axC.set_yticks([0.01, 0.1])
    axC.set_yticklabels(["0.01", "0.1"], fontsize=7.0)
    axC.minorticks_off()
    axC.set_ylabel("q value (log scale)", fontsize=7.6)
    axC.set_xticks(xs)
    axC.set_xticklabels([s.replace("+ 5", "Add 5").replace(" ", "\n", 1) for s in steps], fontsize=7.0)
    axC.set_xlim(-0.35, len(steps) - 0.55)
    for s in ["top", "right"]:
        axC.spines[s].set_visible(False)
    # note is in the caption to keep the figure within the depth limit

    fig.savefig(OUT / "Figure_3.png", dpi=600)
    fig.savefig(OUT / "Figure_3.pdf")
    fig.savefig(OUT / "Figure_3.svg")
    plt.close(fig)
    print("wrote Figure_3.png/pdf")


if __name__ == "__main__":
    make_figure3()
