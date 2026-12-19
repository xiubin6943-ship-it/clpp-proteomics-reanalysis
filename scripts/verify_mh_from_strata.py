#!/usr/bin/env python3
"""Later verification of the Information flow Mantel-Haenszel analysis.

The original stratified analysis is archived separately. This later script
recomputes the raw-cell and +0.5-per-cell Mantel-Haenszel OR, Robins-Breslow-
Greenland 95% CI, and continuity-corrected CMH P from the retained ten-stratum
2x2 table (Table_S3b_MH_strata.tsv).  The +0.5 sensitivity adds 0.5 to every
cell of every stratum (candidate-row total +1.0 per stratum).

Input : data/frozen/Table_S3b_MH_strata.tsv (ten absolute-effect deciles)
Output: results/MH_RECHECK_RESULTS.tsv, results/MH_STRATUM_ESTIMATES.tsv

The script deliberately computes four things separately:

A. the raw stratum counts, with no pseudo-count;
B. the same table after adding 0.5 to every cell of every stratum;
C. the Cochran-Mantel-Haenszel test with and without continuity correction;
D. the Robins-Breslow-Greenland (RBG) variance and 95% confidence interval.

Two implementations are used.  The RBG interval is computed by statsmodels
(StratifiedTable.oddsratio_pooled_confint), which implements the sparse-data
consistent variance of Robins, Breslow and Greenland (1986).  The same number
is recomputed from the closed-form expression in this file.  The CMH test is
recomputed from the summed observed-minus-expected statistic and from
statsmodels.  The closed-form and statsmodels results are compared explicitly
for OR, RBG 95% CI endpoints, RBG SE of log(OR), and CMH P values; the
predefined absolute-difference tolerance is 1e-9.  Disagreement is reported
and causes a non-zero exit; it is never silently reconciled.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

try:
    from statsmodels.stats.contingency_tables import StratifiedTable
except ImportError as exc:  # pragma: no cover
    raise SystemExit(
        "statsmodels is required for scripts/verify_mh_from_strata.py; "
        "install the dependencies with: python3 -m pip install -r requirements.txt"
    ) from exc

ROOT = Path(__file__).resolve().parent.parent
STRATA = ROOT / "data" / "frozen" / "Table_S3b_MH_strata.tsv"
if not STRATA.exists():
    raise SystemExit(
        f"Missing required input: {STRATA} (frozen ten-stratum Mantel-Haenszel table). "
        "See README.md."
    )
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)


def read_strata(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    required = {
        "stratum", "n", "a_category_candidate", "b_category_noncandidate",
        "c_nocategory_candidate", "d_nocategory_noncandidate",
    }
    missing = required - set(df.columns)
    if missing:
        raise SystemExit(f"Table S3b MH strata is missing required columns: {sorted(missing)}")
    return df


def conventional(df: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """Return (a,b,c,d) in the conventional candidate x category order.

    Conventional:
        a = candidate in category
        b = candidate outside category
        c = non-candidate in category
        d = non-candidate outside category

    The source TSV stores b as 'category, non-candidate' and c as
    'no category, candidate', so the columns are swapped on input.
    """
    a = df["a_category_candidate"].to_numpy(float)
    b = df["c_nocategory_candidate"].to_numpy(float)
    c = df["b_category_noncandidate"].to_numpy(float)
    d = df["d_nocategory_noncandidate"].to_numpy(float)
    return a, b, c, d


def mh_closed_form(a, b, c, d):
    """MH OR, full RBG variance, and CMH statistic from the closed form.

    The RBG variance is the sparse-data-consistent estimator of Robins,
    Breslow and Greenland (1986).  It contains the two marginal terms and a
    covariance term; using only the two marginal terms (the simpler
    sum((a+d)ad/n^2)/(2R^2) + sum((b+c)bc/n^2)/(2S^2) expression) gives a
    narrower interval and is not the RBG estimator.
    """
    n = a + b + c + d
    r = a * d / n
    s = b * c / n
    R, S = r.sum(), s.sum()
    or_mh = R / S
    adns = np.sum(a * d / n)
    bcns = np.sum(b * c / n)
    apd = a + d
    v_r = np.sum(apd * a * d / n**2)
    v_s = np.sum((1 - apd / n) * b * c / n)
    mid = np.sum(apd * b * c / n**2 + (1 - apd / n) * a * d / n)
    var = (v_r / adns**2 + mid / (adns * bcns) + v_s / bcns**2) / 2.0
    se = math.sqrt(var)
    # CMH score statistic: (sum(a) - sum(E))^2 / sum(V).
    exp = (a + b) * (a + c) / n
    var_i = (a + b) * (c + d) * (a + c) * (b + d) / (n**2 * (n - 1))
    # A stratum with a zero margin contributes zero information.
    var_i = np.where(np.isfinite(var_i), var_i, 0.0)
    delta = a.sum() - exp.sum()
    v_total = var_i.sum()
    chi_cc = max(abs(delta) - 0.5, 0.0) ** 2 / v_total
    chi_raw = delta**2 / v_total
    return {
        "or_mh": or_mh,
        "var_rbg": var,
        "se_rbg": se,
        "ci_lo": math.exp(math.log(or_mh) - 1.959963984540054 * se),
        "ci_hi": math.exp(math.log(or_mh) + 1.959963984540054 * se),
        "R": R,
        "S": S,
        "v_r": v_r,
        "v_s": v_s,
        "sum_observed": a.sum(),
        "sum_expected": exp.sum(),
        "sum_variance": v_total,
        "chi2_cc": chi_cc,
        "p_cc": chi2.sf(chi_cc, 1),
        "chi2_raw": chi_raw,
        "p_raw": chi2.sf(chi_raw, 1),
        "n_strata": int(len(a)),
        "n_zero_candidate": int(np.sum((a + b) == 0)),
        "n_zero_noncandidate": int(np.sum((c + d) == 0)),
    }


def statsmodels_check(tables):
    st = StratifiedTable(tables)
    lo, hi = st.oddsratio_pooled_confint()
    return {
        "or_mh": float(st.oddsratio_pooled),
        "se_rbg": float(st.logodds_pooled_se),
        "ci_lo": float(lo),
        "ci_hi": float(hi),
        "p_cc": float(st.test_null_odds(correction=True).pvalue),
        "p_raw": float(st.test_null_odds(correction=False).pvalue),
    }


def main() -> int:
    df = read_strata(STRATA)
    a, b, c, d = conventional(df)
    n = a + b + c + d
    if not np.allclose(n, df["n"].to_numpy(float)):
        raise SystemExit("row totals do not match the n column")

    tables = [[[int(a[i]), int(b[i])], [int(c[i]), int(d[i])]] for i in range(len(a))]
    a2, b2, c2, d2 = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    tables2 = [[[a2[i], b2[i]], [c2[i], d2[i]]] for i in range(len(a))]

    results = {}
    for label, tabs, arrs in (
        ("raw", tables, (a, b, c, d)),
        ("haldane_0.5", tables2, (a2, b2, c2, d2)),
    ):
        closed = mh_closed_form(*arrs)
        sm = statsmodels_check(tabs)
        results[label] = {"closed": closed, "statsmodels": sm}

    # Strata audit: show which strata carry information and how the +0.5
    # pseudo-count behaves in a stratum with no candidate.
    audit_rows = []
    for i, row in df.iterrows():
        ai, bi, ci, di = int(a[i]), int(b[i]), int(c[i]), int(d[i])
        ni = ai + bi + ci + di
        informative = (ai + bi) > 0 and (ci + di) > 0 and ai * di > 0 and bi * ci > 0
        audit_rows.append({
            "stratum": int(row["stratum"]),
            "n": ni,
            "candidate_total": ai + bi,
            "noncandidate_total": ci + di,
            "a_candidate_in_category": ai,
            "b_candidate_outside": bi,
            "c_noncandidate_in_category": ci,
            "d_noncandidate_outside": di,
            "raw_or": (ai * di) / (bi * ci) if bi * ci else "",
            "informative_for_candidate_or": "yes" if informative else "no",
            "reason_if_not_informative": (
                "" if informative else
                "no candidate in stratum (candidate total = 0); candidate-vs-noncandidate OR undefined"
            ),
            "haldane_or": ((ai + .5) * (di + .5)) / ((bi + .5) * (ci + .5)),
            # per-cell increment of the +0.5-per-cell sensitivity in a zero-candidate
            # stratum; the candidate row receives 0.5 + 0.5 = 1.0 in total
            "haldane_pseudo_per_cell": 0.5 if ai + bi == 0 else 0.0,
        })
    pd.DataFrame(audit_rows).to_csv(OUT / "MH_STRATUM_ESTIMATES.tsv", sep="\t", index=False)

    TOL = 1e-9
    comparison_fields = [
        ("OR", "or_mh", "or_mh"),
        ("95% CI lower", "ci_lo", "ci_lo"),
        ("95% CI upper", "ci_hi", "ci_hi"),
        ("RBG SE(log OR)", "se_rbg", "se_rbg"),
        ("CMH P", "p_cc", "p_cc"),
        ("CMH P uncorrected", "p_raw", "p_raw"),
    ]
    comparison_failures = []
    rows = []
    for label, res in results.items():
        c_ = res["closed"]
        s_ = res["statsmodels"]
        diffs = {name: c_[ckey] - s_[skey] for name, ckey, skey in comparison_fields}
        for name, diff in diffs.items():
            if abs(diff) > TOL:
                comparison_failures.append((label, name, diff, TOL))
        rows.append({
            "analysis": label,
            "n_strata": c_["n_strata"],
            "n_strata_without_candidates": c_["n_zero_candidate"],
            "sum_a": int(c_["sum_observed"]),
            "sum_b": int(b.sum() if label == "raw" else b2.sum()),
            "sum_c": int(c.sum() if label == "raw" else c2.sum()),
            "sum_d": int(d.sum() if label == "raw" else d2.sum()),
            "mh_or": c_["or_mh"],
            "rbg_ci_lo": c_["ci_lo"],
            "rbg_ci_hi": c_["ci_hi"],
            "rbg_se_log_or": c_["se_rbg"],
            "cmh_p_continuity_corrected": c_["p_cc"],
            "cmh_p_uncorrected": c_["p_raw"],
            "cmh_chi2_continuity_corrected": c_["chi2_cc"],
            "cmh_chi2_uncorrected": c_["chi2_raw"],
            "statsmodels_or": s_["or_mh"],
            "statsmodels_ci_lo": s_["ci_lo"],
            "statsmodels_ci_hi": s_["ci_hi"],
            "statsmodels_p_cc": s_["p_cc"],
            "statsmodels_p_uncorrected": s_["p_raw"],
            "or_difference_closed_minus_statsmodels": diffs["OR"],
            "ci_lo_difference_closed_minus_statsmodels": diffs["95% CI lower"],
            "ci_hi_difference_closed_minus_statsmodels": diffs["95% CI upper"],
            "se_difference_closed_minus_statsmodels": diffs["RBG SE(log OR)"],
            "p_difference_closed_minus_statsmodels": diffs["CMH P"],
            "p_uncorrected_difference_closed_minus_statsmodels": diffs["CMH P uncorrected"],
            "comparison_tolerance_abs": TOL,
        })
    if comparison_failures:
        raise SystemExit(
            "Closed-form vs statsmodels comparison exceeded tolerance: "
            + "; ".join(f"{lab} {name} diff={diff:g} (tol {tol:g})"
                        for lab, name, diff, tol in comparison_failures)
        )
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "MH_RECHECK_RESULTS.tsv", sep="\t", index=False)

    print(out.to_string(index=False))
    print(f"\nClosed-form vs statsmodels comparison: PASS "
          f"(absolute tolerance {TOL:g} for OR, 95% CI endpoints, SE, and CMH P)")
    print("\nStrata audit:")
    print(pd.DataFrame(audit_rows).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
