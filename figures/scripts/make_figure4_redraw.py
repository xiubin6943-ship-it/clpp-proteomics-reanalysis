#!/usr/bin/env python3
"""Figure 4 (redesign): candidate labels, continuous effects, and direction.

Panel B now shows the full eligible-protein distribution as empirical CDFs
of the unshifted signed effect and its absolute value.  The member-level
effects are recovered from member_reconciliation.tsv and asserted against
Table S4b.  Panel C keeps the Envelope-only bootstrap interval; no interval
is invented for the other six categories.  Panel D shows the pooled
background as an explicit sum, not as a third independent group.
"""

from __future__ import annotations

import statistics
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from fig_style import (FIG_W, FIG_H_4, BLUE, ORANGE, AMBER, GREY, GREY_LIGHT,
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
    ("Central/secondary metabolism", "Metabolism"),
    ("Proteostasis/QC", "Proteostasis"),
    ("Other annotated", "Other annotated"),
    ("Unannotated", "Unannotated"),
]


def ecdf(values):
    x = np.sort(np.asarray(values, dtype=float))
    y = np.arange(1, len(x) + 1) / len(x)
    return x, y


def make_figure4():
    dec = pd.read_csv(SRC / "fig4A_decile_fraction.csv")
    med = pd.read_csv(SRC / "fig4B_median_effects.csv")
    ec = pd.read_csv(SRC / "fig4B_ecdf.csv")
    s4 = pd.read_csv(SRC / "fig4C_rank_biserial.csv")
    d4 = pd.read_csv(SRC / "fig4D_envelope_direction.csv")

    cand_med = med[med["group"] == "Candidates"].iloc[0]
    non_med = med[med["group"] == "Non-candidates"].iloc[0]

    assert len(dec) == 10
    assert (dec.loc[dec["abs_decile"] <= 7, "candidate_pct"] == 0).all()
    assert abs(float(dec.loc[dec["abs_decile"] == 10, "candidate_pct"].iloc[0]) - 75.4808) < 1e-4

    assert len(ec) == 2076
    ec_c = ec[ec["candidate_C337"] == 1]
    ec_n = ec[ec["candidate_C337"] == 0]
    assert len(ec_c) == 337 and len(ec_n) == 1739
    assert abs(statistics.median(ec_c["signed_unshifted"].astype(float))
               - float(cand_med["median_signed"])) < 5e-10
    assert abs(statistics.median(ec_n["signed_unshifted"].astype(float))
               - float(non_med["median_signed"])) < 5e-10
    assert abs(statistics.median(ec_c["abs_unshifted"].astype(float))
               - float(cand_med["median_absolute"])) < 5e-10
    assert abs(statistics.median(ec_n["abs_unshifted"].astype(float))
               - float(non_med["median_absolute"])) < 5e-10

    assert len(s4) == 14
    assert s4[s4["ci_status"] == "reported"]["category_label"].nunique() == 1
    assert set(s4[s4["ci_status"] == "reported"]["category_label"]) == {
        "Envelope/transport/secretion"}
    assert d4["n_positive"].sum() == 194 and d4["n_negative"].sum() == 208
    assert int(d4.iloc[0]["n_positive"] + d4.iloc[0]["n_negative"]) == 55
    assert int(d4.iloc[1]["n_positive"] + d4.iloc[1]["n_negative"]) == 146
    assert int(d4.iloc[2]["n_positive"] + d4.iloc[2]["n_negative"]) == 201

    fig = plt.figure(figsize=(FIG_W, FIG_H_4))

    # ------------------------------------------------------------------
    # A. candidate fraction by absolute-effect decile
    # ------------------------------------------------------------------
    axA = fig.add_axes([0.145, 0.555, 0.325, 0.365])
    x = dec["abs_decile"].to_numpy(int)
    v = dec["candidate_pct"].to_numpy(float)
    colors = [ORANGE if val > 0 else GREY_LIGHT for val in v]
    axA.bar(x, v, width=0.72, color=colors, edgecolor="none", zorder=2)
    for xi, val in zip(x, v):
        if val > 0:
            axA.text(xi, val + 1.6, f"{val:.1f}", ha="center", va="bottom",
                     fontsize=6.9, color=INK)
    axA.annotate("", xy=(0.65, 4.5), xytext=(7.35, 4.5),
                 arrowprops=dict(arrowstyle="<->", lw=0.55, color=GREY))
    axA.text(4.0, 7.5, "no candidates in deciles 1–7", ha="center", va="bottom",
             fontsize=6.2, color=GREY)
    axA.set_xlim(0.4, 10.6)
    axA.set_ylim(0, 88)
    axA.set_xticks(range(1, 11))
    axA.set_xlabel("Absolute-effect decile", fontsize=7.2, labelpad=3)
    axA.set_ylabel("Candidates in decile (%)", fontsize=7.2)
    for s in ["top", "right"]:
        axA.spines[s].set_visible(False)
    axA.text(0.02, 0.96, "n = 2,076 eligible proteins", transform=axA.transAxes,
             fontsize=6.2, color=GREY, ha="left", va="top")

    fig.text(0.050, 0.985, "A", fontsize=10.5, fontweight="bold", color=INK,
             ha="left", va="top")
    fig.text(0.080, 0.982, "Candidate fraction by effect size",
             fontsize=8.6, fontweight="bold", color=INK, ha="left", va="top")

    # ------------------------------------------------------------------
    # B. ECDFs of signed and absolute unshifted effects
    # ------------------------------------------------------------------
    axB1 = fig.add_axes([0.555, 0.555, 0.195, 0.365])
    axB2 = fig.add_axes([0.775, 0.555, 0.195, 0.365])

    xc_s, yc_s = ecdf(ec_c["signed_unshifted"].astype(float))
    xn_s, yn_s = ecdf(ec_n["signed_unshifted"].astype(float))
    xc_a, yc_a = ecdf(ec_c["abs_unshifted"].astype(float))
    xn_a, yn_a = ecdf(ec_n["abs_unshifted"].astype(float))

    for ax, xc, yc, xn, yn in [(axB1, xc_s, yc_s, xn_s, yn_s),
                              (axB2, xc_a, yc_a, xn_a, yn_a)]:
        ax.step(xc, yc, where="post", color=ORANGE, lw=1.35, ls="-",
                label="Candidates (337)", zorder=3)
        ax.step(xn, yn, where="post", color=BLUE, lw=1.25,
                ls=(0, (4, 2)), label="Non-candidates (1,739)", zorder=2)
        ax.axhline(0.5, color=GREY_LIGHT, lw=0.5, zorder=0)
        ax.set_ylim(0, 1.02)
        ax.set_yticks([0, 0.5, 1.0])
        for s in ["top", "right"]:
            ax.spines[s].set_visible(False)

    # median markers at the 50 % crossing
    for ax, mc, mn in [(axB1, statistics.median(xc_s), statistics.median(xn_s)),
                       (axB2, statistics.median(xc_a), statistics.median(xn_a))]:
        ax.plot([mc], [0.5], marker="o", ms=3.2, mfc="white", mec=ORANGE,
                mew=0.9, zorder=5)
        ax.plot([mn], [0.5], marker="o", ms=3.2, mfc="white", mec=BLUE,
                mew=0.9, zorder=5)

    axB1.axvline(0, color=GREY, lw=0.6, ls=(0, (2, 2)), zorder=1)
    axB1.set_xlim(-3.2, 3.2)
    axB1.set_xticks([-3, -2, -1, 0, 1, 2, 3])
    axB1.set_xlabel("Signed log2 ratio (unshifted)", fontsize=6.2, labelpad=3)
    axB1.set_ylabel("Cumulative fraction (%)", fontsize=6.4)
    axB1.set_yticklabels(["0", "50", "100"], fontsize=6.4)
    axB1.tick_params(axis="y", length=0, pad=8)
    axB1.set_title("Signed effect", fontsize=7.4, fontweight="bold", pad=1)

    axB2.set_xlim(0, 4.0)
    axB2.set_xticks([0, 1, 2, 3, 4])
    axB2.set_xlabel("|log2 ratio| (unshifted)", fontsize=6.2, labelpad=3)
    axB2.set_yticks([])
    axB2.set_title("Absolute effect", fontsize=7.4, fontweight="bold", pad=1)

    # one legend for the two ECDF panels

    fig.text(0.520, 0.985, "B", fontsize=10.5, fontweight="bold", color=INK,
             ha="left", va="top")
    fig.text(0.550, 0.982, "Distributions of continuous effects",
             fontsize=8.6, fontweight="bold", color=INK, ha="left", va="top")
    # keep the encoding line clear of the two subheaders and of the panel title
    fig.text(0.762, 0.951, "Solid = candidates   ·   dashed = non-candidates",
             fontsize=5.8, color=GREY, ha="center", va="center")

    # ------------------------------------------------------------------
    # C. rank-biserial estimates
    # ------------------------------------------------------------------
    axC = fig.add_axes([0.145, 0.075, 0.325, 0.345])
    ypos = np.arange(len(ORDER))[::-1]
    axC.axhspan(ypos[0] - 0.45, ypos[0] + 0.45, color=GREY_PALE, zorder=0)
    for y, (cat, _lab) in zip(ypos, ORDER):
        for off, metric, marker in ((-0.12, "signed", "o"), (0.12, "absolute", "s")):
            r = s4[(s4["category_label"] == cat) & (s4["metric"] == metric)].iloc[0]
            has_ci = r["ci_status"] == "reported"
            axC.plot(float(r["rank_biserial"]), y + off, marker=marker, ms=3.8,
                     mfc=INK if has_ci else "white",
                     mec=INK if has_ci else GREY,
                     mew=0.9, zorder=4)
            if has_ci:
                lo, hi = float(r["boot_ci_lo"]), float(r["boot_ci_hi"])
                axC.plot([lo, hi], [y + off, y + off], color=INK, lw=1.2, zorder=3)
                axC.plot([lo, lo], [y + off - 0.035, y + off + 0.035],
                         color=INK, lw=0.8, zorder=3)
                axC.plot([hi, hi], [y + off - 0.035, y + off + 0.035],
                         color=INK, lw=0.8, zorder=3)
    axC.axvline(0.0, color=GREY, lw=0.6, ls=(0, (2, 2)), zorder=1)
    axC.set_yticks(ypos)
    axC.set_yticklabels([lab for _, lab in ORDER], fontsize=6.6)
    axC.set_xlim(-0.20, 0.30)
    axC.set_xticks([-0.2, -0.1, 0, 0.1, 0.2, 0.3])
    axC.set_xlabel("Rank-biserial correlation", fontsize=7.2, labelpad=3)
    for s in ["top", "right"]:
        axC.spines[s].set_visible(False)
    handles = [
        plt.Line2D([], [], marker="o", ls="", color=INK, markersize=3.6,
                   label="Signed"),
        plt.Line2D([], [], marker="s", ls="", color=INK, markersize=3.6,
                   label="Absolute"),
    ]
    axC.legend(handles=handles, frameon=False, loc="lower right", fontsize=6.2,
               handletextpad=0.2, labelspacing=0.25, borderaxespad=0.2)

    fig.text(0.050, 0.475, "C", fontsize=10.5, fontweight="bold", color=INK,
             ha="left", va="top")
    fig.text(0.080, 0.472, "Effect-rank estimates",
             fontsize=8.6, fontweight="bold", color=INK, ha="left", va="top")

    # ------------------------------------------------------------------
    # D. direction composition, with the pooled background shown as a sum
    # ------------------------------------------------------------------
    axD = fig.add_axes([0.555, 0.075, 0.415, 0.345])
    neg = d4["n_negative"].to_numpy(float)
    pos = d4["n_positive"].to_numpy(float)
    total = neg + pos
    # Equal bar widths; the pooled bar is set farther from Non-candidates so
    # that the derived sum is not read as a third independent group.
    xx = np.array([0.0, 1.0, 2.70])
    widths = [0.62, 0.62, 0.62]
    for xi, w, ng, ps, tt in zip(xx, widths, neg, pos, total):
        axD.bar(xi, ng / tt, width=w, color=BLUE, edgecolor="none", zorder=2)
        axD.bar(xi, ps / tt, bottom=ng / tt, width=w, color=ORANGE,
                edgecolor="none", zorder=2)
        axD.text(xi, (ng / tt) / 2, f"{int(ng)}", ha="center", va="center",
                 fontsize=6.8, color="white")
        axD.text(xi, ng / tt + (ps / tt) / 2, f"{int(ps)}", ha="center",
                 va="center", fontsize=6.8, color=INK)
        n_label = f"n = {int(tt)}" if xi < 2 else f"Σ n = {int(tt)}"
        axD.text(xi, 1.020, n_label, ha="center", va="bottom",
                 fontsize=6.2, color=INK, fontweight="bold")
    # pooled bar is visually subordinate and explicitly marked as a sum
    axD.bar(2.70, 1.0, width=0.62, color="none", edgecolor=GREY, lw=0.7,
            zorder=3)
    axD.set_xlim(-0.55, 3.10)
    axD.set_ylim(0, 1.10)
    axD.set_xticks(xx)
    axD.set_xticklabels(["Candidates", "Non-\ncandidates", "Pooled\nbackground (Σ)"],
                        fontsize=6.4)
    axD.set_yticks([0, 0.5, 1.0])
    axD.set_yticklabels(["0%", "50%", "100%"], fontsize=6.4)
    axD.set_ylabel("Proportion", fontsize=7.2)
    handles = [
        plt.Rectangle((0, 0), 1, 1, color=BLUE, label="Negative"),
        plt.Rectangle((0, 0), 1, 1, color=ORANGE, label="Positive"),
    ]
    axD.legend(handles=handles, frameon=False, loc="lower center",
               bbox_to_anchor=(0.5, 1.005), fontsize=6.2, ncol=2,
               handlelength=1.0, columnspacing=0.8, borderaxespad=0.1)
    for s in ["top", "right"]:
        axD.spines[s].set_visible(False)

    fig.text(0.520, 0.475, "D", fontsize=10.5, fontweight="bold", color=INK,
             ha="left", va="top")
    fig.text(0.550, 0.472, "Envelope direction split",
             fontsize=8.6, fontweight="bold", color=INK, ha="left", va="top")

    # ------------------------------------------------------------------
    # panel alignment gate for the comparable outer panels
    # ------------------------------------------------------------------
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from audit_panel_alignment import require_matplotlib_panel_alignment
    require_matplotlib_panel_alignment(
        fig,
        axes=[axA, axB1, axB2, axC],
        panel_ids={axA: "a", axB1: "b1", axB2: "b2", axC: "c"},
        row_groups=[["b1", "b2"]],
        column_groups=[["a", "c"]],
        json_out=AUDIT / "Figure_4.alignment.json",
        overlay_svg=AUDIT / "Figure_4.alignment.svg",
        strict=False,
    )

    fig.savefig(OUT / "Figure_4.pdf")
    fig.savefig(OUT / "Figure_4.svg")
    fig.savefig(OUT / "Figure_4.png", dpi=600)
    plt.close(fig)
    print("wrote Figure_4.{pdf,svg,png}")


if __name__ == "__main__":
    make_figure4()
