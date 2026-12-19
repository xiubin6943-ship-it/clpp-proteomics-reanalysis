#!/usr/bin/env python3
"""Figure 1: identity, measurement eligibility, the 46-member join failure,
and the candidate-definition effect.

Panel A is a flow diagram built from the provided counts in
fig1A_identity_candidate_flow.csv; panels B-D read the provided source CSVs,
including fig1C_join_status_matrix.csv for the 46-member join-status matrix.
The five crosswalk-missing candidates and the 46 namespace-lost candidates are
drawn as separate loss events.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

from fig_style import (FIG_W, BLUE, BLUE_LIGHT, ORANGE, RED, GREY, GREY_LIGHT,
                       GREY_MID, INK, GREEN, apply_style, panel_letter)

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


def box(ax, x, y, w, h, text, edge=INK, face="white", lw=0.8, fontsize=7.4,
        weight="normal", color=INK, rounding=0.02, zorder=3):
    # clip_on=False: the rounded box pad extends slightly left of x=0; without
    # this the axes clip silently cuts the left border of the first blue and
    # first orange boxes in panel A.
    p = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0.008,rounding_size={rounding}",
                       linewidth=lw, edgecolor=edge, facecolor=face, zorder=zorder,
                       clip_on=False)
    ax.add_patch(p)
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
            fontsize=fontsize, color=color, fontweight=weight, zorder=zorder + 1,
            linespacing=1.25)


def arrow(ax, x0, y0, x1, y1, color=INK, lw=1.0, ls="-", zorder=2):
    a = FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>",
                        mutation_scale=8, linewidth=lw, color=color,
                        linestyle=ls, shrinkA=0, shrinkB=0, zorder=zorder)
    ax.add_patch(a)


def make_figure1():
    flow = pd.read_csv(SRC / "fig1A_identity_candidate_flow.csv")
    elig = pd.read_csv(SRC / "fig1B_measurement_sets.csv")
    join_status = pd.read_csv(SRC / "fig1C_join_status_matrix.csv")
    orc = pd.read_csv(SRC / "fig1D_OR_change_C286_C337.csv")
    assert len(join_status) == 46 and join_status["accession"].nunique() == 46
    assert set(join_status["ps_gn_in_2202"].astype(int)) <= {0, 1}
    assert set(join_status["mmc4_locus_in_2202"].astype(int)) <= {0, 1}

    # sanity checks: the flow diagram must agree with the source table
    f = dict(zip(flow["node"], flow["count"]))
    assert f["C337"] == 337 and f["C332"] == 332 and f["C286"] == 286
    assert f["crosswalk_missing"] == 5 and f["namespace_lost"] == 46
    assert f["accessions"] == 2207 and f["unique_genes"] == 1917

    fig = plt.figure(figsize=(FIG_W, 6.0))

    # ------------------------------------------------------------------
    # A. identity and candidate flow
    # ------------------------------------------------------------------
    axA = fig.add_axes([0.035, 0.575, 0.93, 0.40])
    # leave coordinate margin so the rounded patch pad stays inside the axes
    axA.set_xlim(-0.012, 1.0); axA.set_ylim(0, 1); axA.axis("off")
    panel_letter(fig, 0.010, 0.998, "A")
    axA.text(0.045, 0.955, "Identity and candidate reconstruction", fontsize=9.0,
             fontweight="bold", color=INK, ha="left", va="top")

    # identity strip
    y_id, h_id = 0.73, 0.15
    xs = [0.005, 0.245, 0.485, 0.725]
    ws = [0.21, 0.21, 0.21, 0.21]
    id_texts = [
        "2,207\naccessions",
        "2,202 GN strings\n2,200 groups",
        "1,919 mapped\n(288 unmapped)",
        "1,917 unique\ngenes",
    ]
    for i, (x, w, t) in enumerate(zip(xs, ws, id_texts)):
        box(axA, x, y_id, w, h_id, t, edge=BLUE, face="#EEF5FA", lw=0.8,
            fontsize=7.2)
    # the four boxes are parallel views of the same accessions, not a filter cascade
    axA.plot([0.005, 0.935], [0.716, 0.716], color=GREY_MID, lw=0.6,
             solid_capstyle="butt")
    for xb in (0.005, 0.935):
        axA.plot([xb, xb], [0.716, 0.728], color=GREY_MID, lw=0.6)
    axA.text(0.470, 0.697,
             "same 2,207 accessions — four parallel representations, not a sequential filter",
             fontsize=6.9, color=GREY, ha="center", va="top")
    axA.text(0.005, 0.650,
             "288 unmapped (285 symbol_not_found; 3 symbol_ambiguous); two duplicate gene mappings.",
             fontsize=6.9, color=GREY, ha="left", va="top")

    # candidate strip
    axA.text(0.005, 0.595, "Candidate sets", fontsize=7.4, fontweight="bold",
             color=INK, ha="left", va="top")
    y_c, h_c = 0.19, 0.25
    box(axA, 0.005, y_c, 0.19, h_c, "337 source DEPs\n(C337)", edge=ORANGE,
        face="#FBEDE4", lw=1.0, fontsize=7.8, weight="bold")
    box(axA, 0.325, y_c, 0.21, h_c, "332 mapped\n(C332)", edge=ORANGE,
        face="#FBEDE4", lw=1.0, fontsize=7.8, weight="bold")
    box(axA, 0.675, y_c, 0.21, h_c, "286 contained\ncandidates (C286)", edge=ORANGE,
        face="#FBEDE4", lw=1.0, fontsize=7.8, weight="bold")

    # loss 5: small, grey, dashed
    arrow(axA, 0.197, y_c + h_c / 2, 0.320, y_c + h_c / 2, color=GREY, lw=0.9,
          ls=(0, (2.5, 1.8)))
    axA.text(0.258, y_c + h_c + 0.015, "−5", ha="center", va="bottom",
             fontsize=8.0, fontweight="bold", color=GREY)
    axA.text(0.258, y_c + h_c + 0.075, "no mmc4 locus\n(not a namespace error)",
             ha="center", va="bottom", fontsize=7.0, color=GREY, linespacing=1.2)

    # loss 46: large, red, solid
    arrow(axA, 0.548, y_c + h_c / 2, 0.665, y_c + h_c / 2, color=RED, lw=2.0)
    axA.text(0.603, y_c + h_c + 0.015, "−46", ha="center", va="bottom",
             fontsize=9.0, fontweight="bold", color=RED)
    axA.text(0.603, y_c + h_c + 0.075,
             "namespace join failure\nmmc4 locus absent; GN present",
             ha="center", va="bottom", fontsize=7.0, color=RED, linespacing=1.2)

    axA.text(0.005, 0.085,
             "C337 − 5 = C332; C332 − 46 = C286.  The loss events are not pooled.",
             fontsize=7.0, color=INK, ha="left", va="center")
    axA.text(0.005, 0.015,
             "All 46 were measured, eligible, and source DEPs; median kept runs = 3.",
             fontsize=7.0, color=GREY, ha="left", va="center")

    # ------------------------------------------------------------------
    # B. measurement eligibility
    # ------------------------------------------------------------------
    axB = fig.add_axes([0.105, 0.205, 0.185, 0.30])
    axB.set_title("Measurement eligibility", fontsize=8.2, fontweight="bold",
                  loc="left", pad=4)
    axB.text(-0.24, 1.055, "B", transform=axB.transAxes, fontsize=11,
             fontweight="bold", ha="left", va="bottom")
    order = ["identified", "quantified", "eligible", "strict", "complete_case"]
    labels = ["Identified", "Quantified", "Eligible", "Strict", "Complete-\ncase"]
    vals = [int(elig.loc[elig["set"] == s, "n_accessions"].iloc[0]) for s in order]
    colors = [GREY_MID, BLUE, GREEN, BLUE_LIGHT, "white"]
    edges = [GREY_MID, BLUE, GREEN, BLUE, BLUE]
    y = np.arange(len(order))[::-1]
    axB.barh(y, vals, height=0.62, color=colors, edgecolor=edges, linewidth=0.8)
    for yi, v in zip(y, vals):
        axB.text(2350, yi, f"{v:,}", va="center", ha="left", fontsize=7.0)
    axB.set_yticks(y); axB.set_yticklabels(labels, fontsize=7.0)
    axB.set_xlim(0, 3200)
    axB.set_xticks([0, 1000, 2000])
    axB.set_xticklabels(["0", "1,000", "2,000"], fontsize=7.0)
    axB.set_xlabel("Accessions", fontsize=7.2, labelpad=2)
    for s in ["top", "right"]:
        axB.spines[s].set_visible(False)
    fig.text(0.045, 0.150,
             "Strict is nested in eligible (1,989/1,989).\nComplete-case is not nested:\n20 zero-run; 89 eligible non-complete-case.",
             fontsize=7.0, color=GREY, va="top", linespacing=1.25)

    # ------------------------------------------------------------------
    # C. 46-member join status
    # ------------------------------------------------------------------
    axC = fig.add_axes([0.415, 0.205, 0.135, 0.30])
    axC.set_title("Join status", fontsize=8.2, fontweight="bold",
                  loc="left", pad=4)
    axC.text(-0.24, 1.055, "C", transform=axC.transAxes, fontsize=11,
             fontweight="bold", ha="left", va="bottom")
    # Cell values come from the provided 46-member table.  Layout coordinates:
    # r=0 is the top row (ProteinPilot GN present), c=0 is the left column
    # (mmc4 locus absent).  Cross-tabulate all four observed/absent combinations.
    jc = (join_status.groupby(["ps_gn_in_2202", "mmc4_locus_in_2202"])
          .size().to_dict())
    vals = {}
    # Preserve the original drawing order of the four cells.
    for r, c in ((0, 0), (1, 0), (0, 1), (1, 1)):
        gn_present = 1 if r == 0 else 0
        mmc4_present = 0 if c == 0 else 1
        vals[(r, c)] = int(jc.get((gn_present, mmc4_present), 0))
    assert sum(vals.values()) == 46
    assert vals[(0, 0)] == 46  # ProteinPilot GN present, mmc4 locus absent
    for (r, c), v in vals.items():
        face = "#F6D5D2" if v else "#F2F2F2"
        edge = RED if v else "#CCCCCC"
        axC.add_patch(Rectangle((c, 1 - r), 1, 1, facecolor=face, edgecolor=edge,
                                linewidth=1.0))
        axC.text(c + 0.5, 1 - r + 0.5, str(v), ha="center", va="center",
                 fontsize=13 if v else 9, fontweight="bold" if v else "normal",
                 color=RED if v else GREY)
    axC.set_xlim(0, 2); axC.set_ylim(0, 2)
    axC.set_xticks([0.5, 1.5]); axC.set_xticklabels(["absent", "present"], fontsize=7.0)
    axC.set_yticks([0.5, 1.5]); axC.set_yticklabels(["absent", "present"], fontsize=7.0)
    axC.set_xlabel("mmc4 locus", fontsize=7.0, labelpad=2)
    axC.set_ylabel("ProteinPilot GN", fontsize=7.0, labelpad=3)
    axC.tick_params(length=0)
    for s in axC.spines.values():
        s.set_visible(False)
    # panel C is self-explanatory; details are in the legend

    # ------------------------------------------------------------------
    # D. candidate-definition effect on ORs
    # ------------------------------------------------------------------
    axD = fig.add_axes([0.705, 0.205, 0.275, 0.30])
    axD.set_title("Candidate-definition effect", fontsize=8.2, fontweight="bold",
                  loc="left", pad=4)
    axD.text(-0.16, 1.055, "D", transform=axD.transAxes, fontsize=11,
             fontweight="bold", ha="left", va="bottom")
    cats = {
        "Envelope, transport and secretion": "Envelope",
        "Cofactor, heme, iron and respiration": "Cofactor",
        "Central and secondary metabolism": "Metabolism",
        "Proteostasis and protein quality control": "Proteostasis",
        "Other annotated": "Other annotated",
        "Unannotated": "Unannotated",
        "Information flow": "Information flow",
    }
    order = list(cats)
    y = np.arange(len(order))[::-1]
    for yi, cat in zip(y, order):
        row = orc[orc["category_label"] == cat].iloc[0]
        lo, hi = row["OR_C286"], row["OR_C337_PSGN"]
        axD.plot([lo, hi], [yi, yi], color=GREY_LIGHT, lw=1.8, zorder=1, clip_on=True)
        axD.scatter(lo, yi, s=20, color=GREY, zorder=3, edgecolor="white", linewidth=0.4)
        axD.scatter(hi, yi, s=20, color=ORANGE, zorder=3, edgecolor="white", linewidth=0.4)
    axD.axvline(1.0, color=GREY, lw=0.7, ls=(0, (2, 2)), zorder=0)
    axD.set_xscale("log")
    axD.set_xlim(0.42, 3.2)
    axD.set_xticks([0.5, 0.7, 1.0, 1.5, 2.0, 3.0])
    axD.set_xticklabels(["0.5", "0.7", "1.0", "1.5", "2.0", "3.0"], fontsize=7.0)
    axD.minorticks_off()
    axD.set_yticks(y); axD.set_yticklabels([cats[c] for c in order], fontsize=7.0)
    axD.tick_params(axis="y", length=0, pad=4)
    axD.set_xlabel("Odds ratio (log scale)", fontsize=7.2, labelpad=2)
    for s in ["top", "right"]:
        axD.spines[s].set_visible(False)
    axD.scatter([], [], s=20, color=GREY, label="C286")
    axD.scatter([], [], s=20, color=ORANGE, label="C337")
    axD.legend(frameon=False, loc="lower right", fontsize=6.8, handletextpad=0.2,
               borderaxespad=0.1, labelspacing=0.25)
    fig.text(0.625, 0.150,
             "Fixed 2,202-GN background;\ncandidate-representation effect,\nnot the 46-only effect.",
             fontsize=7.0, color=GREY, va="top", linespacing=1.25)

    # render-time alignment gate for the bottom row; widths are intentionally unequal
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from audit_panel_alignment import require_matplotlib_panel_alignment
    require_matplotlib_panel_alignment(
        fig,
        axes=[axB, axC, axD],
        panel_ids={axB: "b", axC: "c", axD: "d"},
        row_groups=[["b", "c", "d"]],
        exemptions=[{
            "panels": ["b", "c", "d"],
            "checks": ["panel-width", "horizontal-gutter"],
            "reason": "Schematic-led composite: B, C and D serve different roles and have intentionally unequal widths.",
        }],
        json_out=AUDIT / "Figure_1.alignment.json",
        overlay_svg=AUDIT / "Figure_1.alignment.svg",
        strict=False,
    )

    fig.savefig(OUT / "Figure_1.png", dpi=600)
    fig.savefig(OUT / "Figure_1.pdf")
    fig.savefig(OUT / "Figure_1.svg")
    plt.close(fig)
    print("wrote Figure_1.png/pdf/svg")


if __name__ == "__main__":
    make_figure1()
