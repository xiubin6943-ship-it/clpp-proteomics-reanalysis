#!/usr/bin/env python3
"""Recover the full eligible-protein effect distribution for Figure 4B.

Input: member_reconciliation.tsv, one row per identified accession, with the
reconstructed shifted signed effect and the candidate/eligibility flags.
Output: fig4B_ecdf.csv, one row per eligible protein, with the unshifted
signed effect and its absolute value.

Definitions (see README.md, "Script provenance and reproduction scope"):
  shifted signed effect  s = log2(mean 119:118) + 0.013287674
  unshifted signed effect u = s - 0.013287674
  absolute effect        |u|

The script asserts that the recovered medians reproduce Table S4b to the
published precision.  No value is simulated or imputed.
"""

from __future__ import annotations

import csv
import statistics
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "figure_source"
MEM = ROOT.parent / "results" / "member_reconciliation.tsv"
SHIFT = 0.013287674

if not MEM.exists():
    raise SystemExit(
        f"Missing required input: {MEM}. Run scripts/reproduce_core.py first "
        "or restore results/member_reconciliation.tsv (see README.md)."
    )
rows = list(csv.DictReader(open(MEM), delimiter="\t"))
elig = [r for r in rows if r["eligible"] == "True"]
assert len(rows) == 2207, len(rows)
assert len(elig) == 2076, len(elig)

out = []
for r in elig:
    s = float(r["signed_effect"])
    u = s - SHIFT
    out.append({
        "accession": r["accession"],
        "candidate_C337": int(r["candidate_C337"]),
        "signed_shifted": f"{s:.12f}",
        "signed_unshifted": f"{u:.12f}",
        "abs_unshifted": f"{abs(u):.12f}",
    })

df = pd.DataFrame(out)
df.to_csv(SRC / "fig4B_ecdf.csv", index=False)

cand = df[df["candidate_C337"] == 1]
non = df[df["candidate_C337"] == 0]
assert len(cand) == 337 and len(non) == 1739

checks = {
    "candidate_median_signed": (statistics.median(cand["signed_unshifted"].astype(float)), 1.06505113024698),
    "noncandidate_median_signed": (statistics.median(non["signed_unshifted"].astype(float)), -0.0176015291456379),
    "candidate_median_abs": (statistics.median(cand["abs_unshifted"].astype(float)), 1.650064639789893),
    "noncandidate_median_abs": (statistics.median(non["abs_unshifted"].astype(float)), 0.3776049777543268),
}
for name, (got, want) in checks.items():
    assert abs(got - want) < 5e-12, (name, got, want)
    print(f"{name}: {got:.12f} (S4b {want:.12f})")

print("wrote", SRC / "fig4B_ecdf.csv", "rows", len(df))
