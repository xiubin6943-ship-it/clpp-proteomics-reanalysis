#!/usr/bin/env python3
"""R1 supplementary check: cross-gene bootstrap intervals for the signed and
absolute rank-biserial effects of all seven categories in the eligible set.

This does NOT add a new inferential test and does NOT change any threshold.
It resamples genes (accessions) within the category and within the rest of the
eligible set, independently, and reports percentile intervals for the same
rank-biserial statistic already frozen in B1_SIGNED_VS_ABSOLUTE_TESTS.tsv.
The interval describes cross-gene uncertainty only; it is not a biological
replicate and it does not turn the data into a random sample of a population.
"""
from pathlib import Path
import hashlib
import platform
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(".")
EFFECTS = ROOT / "phase3_20261106" / "results" / "B1_PROTEIN_EFFECT_DATASET.tsv"
FROZEN = ROOT / "phase4_20261108" / "results" / "B1_SIGNED_VS_ABSOLUTE_TESTS.tsv"
OUT = ROOT / "phase5_R1" / "results" / "R1_EFFECT_CI.tsv"

SEED = 20261109
B = 5000
CATEGORIES = [
    "envelope_transport_secretion",
    "information_flow",
    "cofactor_heme_iron_respiration",
    "central_and_secondary_metabolism",
    "proteostasis_quality_control",
    "other_annotated",
    "unannotated",
]
TARGETS = [("eligible_2076", c, m) for c in CATEGORIES for m in ("signed", "absolute")]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rank_biserial(x, y):
    """2U/(n1*n2)-1 using average ranks, with x as the category sample."""
    n1, n2 = len(x), len(y)
    ranks = rankdata(np.concatenate([x, y]), method="average")
    u = ranks[:n1].sum() - n1 * (n1 + 1) / 2.0
    return 2.0 * u / (n1 * n2) - 1.0


def main():
    d = pd.read_csv(EFFECTS, sep="\t")
    frozen = pd.read_csv(FROZEN, sep="\t")
    rng = np.random.default_rng(SEED)
    rows = []

    for analysis_set, category, metric in TARGETS:
        sub = d[d["eligible"] == 1].copy()
        if analysis_set == "strict_1989":
            sub = d[d["strict"] == 1].copy()
        cat = sub.loc[sub["category"] == category, "effect"].to_numpy(float)
        rest = sub.loc[sub["category"] != category, "effect"].to_numpy(float)
        if metric == "absolute":
            cat_obs, rest_obs = np.abs(cat), np.abs(rest)
        else:
            cat_obs, rest_obs = cat, rest
        observed = rank_biserial(cat_obs, rest_obs)

        boots = np.empty(B, dtype=float)
        n1, n2 = len(cat_obs), len(rest_obs)
        for b in range(B):
            cx = cat_obs[rng.integers(0, n1, n1)]
            rx = rest_obs[rng.integers(0, n2, n2)]
            boots[b] = rank_biserial(cx, rx)
        lo, hi = np.percentile(boots, [2.5, 97.5])

        f = frozen[(frozen["analysis_set"] == analysis_set) &
                   (frozen["category"] == category)].iloc[0]
        if metric == "signed":
            p, q, frozen_rb = f["signed_p"], f["signed_q_BH7"], f["signed_rank_biserial"]
        else:
            p, q, frozen_rb = f["abs_p"], f["abs_q_BH7"], f["abs_rank_biserial"]
        if abs(observed - float(frozen_rb)) > 1e-12:
            sys.exit(f"observed RB mismatch for {category} {metric}: {observed} vs {frozen_rb}")

        rows.append({
            "analysis_set": analysis_set,
            "category": category,
            "metric": metric,
            "observed_rank_biserial": observed,
            "n_category": n1,
            "n_rest": n2,
            "bootstrap_B": B,
            "seed": SEED,
            "percentile_ci_low": lo,
            "percentile_ci_high": hi,
            "frozen_p": p,
            "frozen_q_BH7": q,
            "frozen_rank_biserial": frozen_rb,
            "note": "Cross-gene percentile bootstrap; descriptive uncertainty only; "
                    "not a random-sample CI and not biological replication.",
            "effect_source_sha256": sha256(EFFECTS),
            "frozen_test_sha256": sha256(FROZEN),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
        })

    OUT.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT, sep="\t", index=False)
    print(f"{len(rows)} rows -> {OUT}")
    for r in rows:
        print(f"{r['category']:34s} {r['metric']:8s} RB={r['observed_rank_biserial']: .6f} "
              f"CI=[{r['percentile_ci_low']: .6f}, {r['percentile_ci_high']: .6f}] "
              f"p={r['frozen_p']:.6g} q={r['frozen_q_BH7']:.6g}")


if __name__ == "__main__":
    main()
