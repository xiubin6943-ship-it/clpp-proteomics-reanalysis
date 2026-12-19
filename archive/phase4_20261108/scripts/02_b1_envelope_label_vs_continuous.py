#!/usr/bin/env python3
"""P4-B1: reconcile published candidate-label enrichment with continuous
protein effects.

The Phase 3 B1 rank-biserial statistic used the signed log2 protein effect,
not absolute effect.  This script keeps that signed statistic as the primary
continuous question and adds the absolute-magnitude question explicitly.
All tests are descriptive; they do not treat proteins/genes as independent
biological replicates.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, mannwhitneyu

ROOT = Path(".")
P3 = ROOT / "phase3_20261106/results"
OUT = ROOT / "phase4_20261108/results"
LOGS = ROOT / "phase4_20261108/logs"
LOGS.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)
CATS = [
    "cofactor_heme_iron_respiration",
    "central_and_secondary_metabolism",
    "envelope_transport_secretion",
    "proteostasis_quality_control",
    "information_flow",
    "other_annotated",
    "unannotated",
]
LABEL = {
    "cofactor_heme_iron_respiration": "Cofactor/heme/iron/respiration",
    "central_and_secondary_metabolism": "Central/secondary metabolism",
    "envelope_transport_secretion": "Envelope/transport/secretion",
    "proteostasis_quality_control": "Proteostasis/QC",
    "information_flow": "Information flow",
    "other_annotated": "Other annotated",
    "unannotated": "Unannotated",
}


def bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for rank in range(n, 0, -1):
        idx = order[rank - 1]
        val = min(prev, p[idx] * n / rank)
        q[idx] = val
        prev = val
    return q


def rank_test(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x = x[np.isfinite(x)]
    y = y[np.isfinite(y)]
    if len(x) < 2 or len(y) < 2:
        return np.nan, np.nan, np.nan, len(x), len(y)
    res = mannwhitneyu(x, y, alternative="two-sided", method="asymptotic", use_continuity=True)
    u = float(res.statistic)
    rb = 2.0 * u / (len(x) * len(y)) - 1.0
    return u, rb, float(res.pvalue), len(x), len(y)


def or_haldane(a, b, c, d):
    a, b, c, d = float(a), float(b), float(c), float(d)
    return ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))


def mh_stratified(df, exposure_col, outcome_col, stratum_col):
    """Mantel-Haenszel OR and CMH p for 2x2 tables within strata.

    a = exposed & outcome; b = exposed & no outcome;
    c = unexposed & outcome; d = unexposed & no outcome.
    Returns a dict; zero cells are handled by Haldane correction only for the
    reported OR, while the CMH statistic uses observed/expected values.
    """
    sum_ad_n = 0.0
    sum_bc_n = 0.0
    sum_obs_minus_exp = 0.0
    sum_var = 0.0
    n_strata = 0
    zero_strata = 0
    rows = []
    for stratum, g in df.groupby(stratum_col, dropna=False):
        exp = g[exposure_col].astype(bool).values
        out = g[outcome_col].astype(bool).values
        n11 = int((exp & out).sum())
        n10 = int((exp & ~out).sum())
        n01 = int((~exp & out).sum())
        n00 = int((~exp & ~out).sum())
        n = n11 + n10 + n01 + n00
        n1 = n11 + n10
        n2 = n01 + n00
        m1 = n11 + n01
        m2 = n10 + n00
        if n < 2 or n1 == 0 or n2 == 0:
            continue
        n_strata += 1
        if min(n11, n10, n01, n00) == 0:
            zero_strata += 1
        # Haldane-corrected stratum OR for display.
        a, b, c, d = n11 + 0.5, n10 + 0.5, n01 + 0.5, n00 + 0.5
        sum_ad_n += a * d / (a + b + c + d)
        sum_bc_n += b * c / (a + b + c + d)
        expected = n1 * m1 / n
        var = (n1 * n2 * m1 * m2) / (n * n * (n - 1))
        sum_obs_minus_exp += n11 - expected
        sum_var += var
        rows.append({
            "stratum": str(stratum),
            "a_exposed_outcome": n11,
            "b_exposed_no_outcome": n10,
            "c_unexposed_outcome": n01,
            "d_unexposed_no_outcome": n00,
            "n": n,
            "stratum_or_haldane": (a * d) / (b * c),
            "stratum_zero_cell": int(min(n11, n10, n01, n00) == 0),
        })
    mh_or = sum_ad_n / sum_bc_n if sum_bc_n > 0 else np.nan
    if sum_var > 0:
        chi2 = (abs(sum_obs_minus_exp) - 0.5) ** 2 / sum_var
        # survival of chi-square with 1 df
        from scipy.stats import chi2 as chi2dist
        p = float(chi2dist.sf(chi2, 1))
    else:
        chi2, p = np.nan, np.nan
    return {
        "mh_or_haldane": mh_or,
        "cmh_chi2": chi2,
        "cmh_p": p,
        "n_strata": n_strata,
        "n_zero_cell_strata": zero_strata,
        "strata": rows,
    }


def describe(group, label):
    x = group.effect.values
    ax = np.abs(x)
    return {
        "analysis_set": label,
        "n": len(x),
        "candidate_count": int(group.candidate_C337.sum()),
        "candidate_fraction": float(group.candidate_C337.mean()),
        "median_signed_effect": float(np.median(x)),
        "q1_signed_effect": float(np.quantile(x, 0.25)),
        "q3_signed_effect": float(np.quantile(x, 0.75)),
        "mean_signed_effect": float(np.mean(x)),
        "median_abs_effect": float(np.median(ax)),
        "q1_abs_effect": float(np.quantile(ax, 0.25)),
        "q3_abs_effect": float(np.quantile(ax, 0.75)),
        "mean_abs_effect": float(np.mean(ax)),
        "prop_positive": float(np.mean(x > 0)),
        "prop_negative": float(np.mean(x < 0)),
        "prop_zero": float(np.mean(x == 0)),
        "candidate_median_signed": float(np.median(group.loc[group.candidate_C337 == 1, "effect"])),
        "noncandidate_median_signed": float(np.median(group.loc[group.candidate_C337 == 0, "effect"])),
        "candidate_median_abs": float(np.median(np.abs(group.loc[group.candidate_C337 == 1, "effect"]))),
        "noncandidate_median_abs": float(np.median(np.abs(group.loc[group.candidate_C337 == 0, "effect"]))),
    }


def main():
    b1 = pd.read_csv(P3 / "B1_PROTEIN_EFFECT_DATASET.tsv", sep="\t")
    b2 = pd.read_csv(P3 / "B2_ANALYSIS_DATASET_P3.tsv", sep="\t")
    d = b2.merge(b1[["accession", "effect", "strict", "eligible"]],
                 on="accession", how="inner", validate="one_to_one")
    assert len(d) == 2076, len(d)
    assert d.accession.is_unique and d.effect.notna().all()
    assert set(d.category) == set(CATS)
    d["abs_effect"] = d.effect.abs()
    sets = {
        "eligible_2076": d[d.eligible == 1].copy(),
        "strict_1989": d[d.strict == 1].copy(),
    }
    for name, s in sets.items():
        assert len(s) == (2076 if name == "eligible_2076" else 1989), (name, len(s))

    # 1. Distributions by category.
    dist_rows = []
    test_rows = []
    for set_name, s in sets.items():
        dist_rows.append(describe(s, set_name))
        for cat in CATS:
            inc = s.category.eq(cat)
            x = s.loc[inc, "effect"]
            y = s.loc[~inc, "effect"]
            u_s, rb_s, p_s, n_s, n_rest_s = rank_test(x, y)
            u_a, rb_a, p_a, n_a, n_rest_a = rank_test(x.abs(), y.abs())
            test_rows.append({
                "analysis_set": set_name, "category": cat, "category_label": LABEL[cat],
                "n_category": n_s, "n_rest": n_rest_s,
                "signed_U": u_s, "signed_rank_biserial": rb_s, "signed_p": p_s,
                "abs_U": u_a, "abs_rank_biserial": rb_a, "abs_p": p_a,
                "signed_definition": "signed log2(mean 119:118 over kept runs)",
                "absolute_definition": "absolute value of the signed protein effect",
            })
    dist = pd.DataFrame(dist_rows)
    tests = pd.DataFrame(test_rows)
    for set_name, g in tests.groupby("analysis_set"):
        tests.loc[g.index, "signed_q_BH7"] = bh(g.signed_p.values)
        tests.loc[g.index, "abs_q_BH7"] = bh(g.abs_p.values)
    tests["signed_significant_BH7"] = tests.signed_q_BH7 < 0.05
    tests["abs_significant_BH7"] = tests.abs_q_BH7 < 0.05
    tests["signed_direction"] = np.where(tests.signed_rank_biserial > 0, "higher_in_category",
                                          np.where(tests.signed_rank_biserial < 0, "lower_in_category", "neutral"))
    tests["abs_direction"] = np.where(tests.abs_rank_biserial > 0, "larger_magnitude_in_category",
                                       np.where(tests.abs_rank_biserial < 0, "smaller_magnitude_in_category", "neutral"))
    tests["note"] = "Two-sided Mann-Whitney U; rank-biserial 2U/(n1*n2)-1; BH7 within set. Descriptive, not biological replication."
    tests.to_csv(OUT / "B1_SIGNED_VS_ABSOLUTE_TESTS.tsv", sep="\t", index=False)
    dist.to_csv(OUT / "B1_CATEGORY_EFFECT_DISTRIBUTIONS.tsv", sep="\t", index=False)

    # 2. Candidate-label dependence on effect magnitude.
    dep_rows = []
    decile_rows = []
    for set_name, s in sets.items():
        cand = s[s.candidate_C337 == 1]
        non = s[s.candidate_C337 == 0]
        u_s, rb_s, p_s, n_c, n_n = rank_test(cand.effect, non.effect)
        u_a, rb_a, p_a, _, _ = rank_test(cand.effect.abs(), non.effect.abs())
        dep_rows.append({
            "analysis_set": set_name, "n_candidate": n_c, "n_noncandidate": n_n,
            "candidate_median_signed": float(cand.effect.median()),
            "noncandidate_median_signed": float(non.effect.median()),
            "candidate_median_abs": float(cand.effect.abs().median()),
            "noncandidate_median_abs": float(non.effect.abs().median()),
            "candidate_prop_positive": float((cand.effect > 0).mean()),
            "noncandidate_prop_positive": float((non.effect > 0).mean()),
            "signed_rank_biserial": rb_s, "signed_p": p_s,
            "abs_rank_biserial": rb_a, "abs_p": p_a,
            "interpretation": "Descriptive consequence of source-q candidate selection; not an independent test or biological validation.",
        })
        s = s.copy()
        s["abs_decile"] = pd.qcut(s.abs_effect, 10, labels=False, duplicates="drop") + 1
        s["signed_decile"] = pd.qcut(s.effect.rank(method="first"), 10, labels=False, duplicates="drop") + 1
        for dec_type in ["abs_decile", "signed_decile"]:
            for dec, g in s.groupby(dec_type):
                decile_rows.append({
                    "analysis_set": set_name, "decile_type": dec_type, "decile": int(dec),
                    "n": len(g), "candidate_count": int(g.candidate_C337.sum()),
                    "candidate_fraction": float(g.candidate_C337.mean()),
                    "min_effect": float(g.effect.min()), "max_effect": float(g.effect.max()),
                    "median_abs_effect": float(g.abs_effect.median()),
                })
    pd.DataFrame(dep_rows).to_csv(OUT / "B1_CANDIDATE_EFFECT_DEPENDENCE.tsv", sep="\t", index=False)
    pd.DataFrame(decile_rows).to_csv(OUT / "B1_CANDIDATE_FRACTION_BY_EFFECT_DECILE.tsv", sep="\t", index=False)

    # 2b. Category-level signed magnitude quantiles and direction proportions.
    quant_rows = []
    dir_rows = []
    for set_name, s in sets.items():
        for cat in CATS:
            for stratum_name, mask in [("all", pd.Series(True, index=s.index)),
                                       ("candidates", s.candidate_C337 == 1),
                                       ("noncandidates", s.candidate_C337 == 0)]:
                g = s[mask & s.category.eq(cat)]
                if len(g) == 0:
                    continue
                ax = g.effect.abs()
                quant_rows.append({
                    "analysis_set": set_name, "category": cat, "category_label": LABEL[cat],
                    "stratum": stratum_name, "n": len(g),
                    "signed_q10": float(g.effect.quantile(0.10)),
                    "signed_median": float(g.effect.median()),
                    "signed_q90": float(g.effect.quantile(0.90)),
                    "abs_q10": float(ax.quantile(0.10)),
                    "abs_q25": float(ax.quantile(0.25)),
                    "abs_median": float(ax.median()),
                    "abs_q75": float(ax.quantile(0.75)),
                    "abs_q90": float(ax.quantile(0.90)),
                })
            g = s[s.category.eq(cat)]
            for stratum_name, gg in [("all", g), ("candidates", g[g.candidate_C337 == 1]),
                                     ("noncandidates", g[g.candidate_C337 == 0])]:
                if len(gg) == 0:
                    continue
                n_pos = int((gg.effect > 0).sum())
                n_neg = int((gg.effect < 0).sum())
                n_zero = int((gg.effect == 0).sum())
                n_nonzero = n_pos + n_neg
                p_binom = float(binomtest(n_pos, n_nonzero, 0.5).pvalue) if n_nonzero >= 10 else np.nan
                dir_rows.append({
                    "analysis_set": set_name, "category": cat, "category_label": LABEL[cat],
                    "stratum": stratum_name, "n": len(gg),
                    "n_positive": n_pos, "n_negative": n_neg, "n_zero": n_zero,
                    "prop_positive": n_pos / len(gg), "prop_negative": n_neg / len(gg),
                    "binom_p_vs_0.5": p_binom,
                })
    quant = pd.DataFrame(quant_rows)
    quant.to_csv(OUT / "B1_CATEGORY_MAGNITUDE_QUANTILES.tsv", sep="\t", index=False)
    dirs = pd.DataFrame(dir_rows)
    dirs["binom_q_BH7"] = np.nan
    for (set_name, stratum_name), grp in dirs.groupby(["analysis_set", "stratum"]):
        valid = grp["binom_p_vs_0.5"].notna()
        if valid.sum() > 0:
            q = bh(grp.loc[valid, "binom_p_vs_0.5"].values)
            dirs.loc[grp.index[valid], "binom_q_BH7"] = q
    dirs["note"] = "Binomial sign test vs 0.5 within category/stratum; descriptive only; BH7 within set and stratum."
    dirs.to_csv(OUT / "B1_CATEGORY_DIRECTION_PROPORTIONS.tsv", sep="\t", index=False)

    # 3. Conditional category tests within candidates and within noncandidates.
    cond_rows = []
    for set_name, s in sets.items():
        for stratum_name, mask in [("candidates", s.candidate_C337 == 1),
                                   ("noncandidates", s.candidate_C337 == 0)]:
            sub = s[mask]
            for cat in CATS:
                inc = sub.category.eq(cat)
                if inc.sum() < 2 or (~inc).sum() < 2:
                    continue
                u_s, rb_s, p_s, n1, n0 = rank_test(sub.loc[inc, "effect"], sub.loc[~inc, "effect"])
                u_a, rb_a, p_a, _, _ = rank_test(sub.loc[inc, "effect"].abs(), sub.loc[~inc, "effect"].abs())
                cond_rows.append({
                    "analysis_set": set_name, "stratum": stratum_name,
                    "category": cat, "category_label": LABEL[cat],
                    "n_category": n1, "n_rest": n0,
                    "signed_rank_biserial": rb_s, "signed_p": p_s,
                    "abs_rank_biserial": rb_a, "abs_p": p_a,
                })
    cond = pd.DataFrame(cond_rows)
    for (set_name, stratum), g in cond.groupby(["analysis_set", "stratum"]):
        cond.loc[g.index, "signed_q_BH7"] = bh(g.signed_p.values)
        cond.loc[g.index, "abs_q_BH7"] = bh(g.abs_p.values)
    cond["note"] = "Within-stratum descriptive tests; small categories are uninformative. No claim of independent replication."
    cond.to_csv(OUT / "B1_CONDITIONAL_CATEGORY_TESTS.tsv", sep="\t", index=False)

    # 4. Effect-magnitude-stratified candidate~category association (MH/CMH).
    mh_rows = []
    mh_strata_rows = []
    for set_name, s in sets.items():
        s = s.copy()
        s["abs_decile"] = pd.qcut(s.abs_effect, 10, labels=False, duplicates="drop") + 1
        s["signed_decile"] = pd.qcut(s.effect.rank(method="first"), 10, labels=False, duplicates="drop") + 1
        for cat in CATS:
            s["exposure"] = s.category.eq(cat).astype(int)
            crude_a = int(((s.exposure == 1) & (s.candidate_C337 == 1)).sum())
            crude_b = int(((s.exposure == 1) & (s.candidate_C337 == 0)).sum())
            crude_c = int(((s.exposure == 0) & (s.candidate_C337 == 1)).sum())
            crude_d = int(((s.exposure == 0) & (s.candidate_C337 == 0)).sum())
            crude_or = or_haldane(crude_a, crude_b, crude_c, crude_d)
            for dec_type in ["abs_decile", "signed_decile"]:
                res = mh_stratified(s, "exposure", "candidate_C337", dec_type)
                mh_rows.append({
                    "analysis_set": set_name, "category": cat, "category_label": LABEL[cat],
                    "stratification": dec_type, "crude_or_haldane": crude_or,
                    "crude_a": crude_a, "crude_b": crude_b, "crude_c": crude_c, "crude_d": crude_d,
                    "mh_or_haldane": res["mh_or_haldane"], "cmh_chi2": res["cmh_chi2"],
                    "cmh_p": res["cmh_p"], "n_strata": res["n_strata"],
                    "n_zero_cell_strata": res["n_zero_cell_strata"],
                    "note": "Descriptive adjustment for absolute or signed effect magnitude; not causal control.",
                })
                for row in res["strata"]:
                    row.update({"analysis_set": set_name, "category": cat,
                                "stratification": dec_type})
                    mh_strata_rows.append(row)
    pd.DataFrame(mh_rows).to_csv(OUT / "B1_EFFECT_STRATIFIED_ENRICHMENT.tsv", sep="\t", index=False)
    pd.DataFrame(mh_strata_rows).to_csv(OUT / "B1_EFFECT_STRATIFIED_STRATA.tsv", sep="\t", index=False)

    # 2c. Consolidated Envelope table.
    env_rows = []
    for set_name, s in sets.items():
        env = s.category.eq("envelope_transport_secretion")
        tst = tests[(tests.analysis_set == set_name) &
                    (tests.category == "envelope_transport_secretion")].iloc[0]
        dep = [r for r in dep_rows if r["analysis_set"] == set_name][0]
        cond_env = cond[(cond.analysis_set == set_name) &
                        (cond.category == "envelope_transport_secretion")]
        mh_env = [r for r in mh_rows if r["analysis_set"] == set_name and
                  r["category"] == "envelope_transport_secretion"]
        env_rows.append({
            "analysis_set": set_name,
            "n_background": len(s), "n_envelope": int(env.sum()),
            "n_candidates": int(s.candidate_C337.sum()),
            "n_envelope_candidates": int((env & (s.candidate_C337 == 1)).sum()),
            "candidate_fraction_envelope": float(s.loc[env, "candidate_C337"].mean()),
            "candidate_fraction_non_envelope": float(s.loc[~env, "candidate_C337"].mean()),
            "signed_rank_biserial_envelope_vs_rest": float(tst.signed_rank_biserial),
            "signed_p": float(tst.signed_p), "signed_q_BH7": float(tst.signed_q_BH7),
            "abs_rank_biserial_envelope_vs_rest": float(tst.abs_rank_biserial),
            "abs_p": float(tst.abs_p), "abs_q_BH7": float(tst.abs_q_BH7),
            "signed_median_envelope": float(s.loc[env, "effect"].median()),
            "signed_median_rest": float(s.loc[~env, "effect"].median()),
            "abs_median_envelope": float(s.loc[env, "effect"].abs().median()),
            "abs_median_rest": float(s.loc[~env, "effect"].abs().median()),
            "prop_positive_envelope": float((s.loc[env, "effect"] > 0).mean()),
            "prop_positive_rest": float((s.loc[~env, "effect"] > 0).mean()),
            "candidate_vs_noncandidate_abs_rank_biserial": dep["abs_rank_biserial"],
            "candidate_vs_noncandidate_abs_p": dep["abs_p"],
            "conditional_candidates_signed_p": float(cond_env.loc[cond_env.stratum == "candidates", "signed_p"].iloc[0]),
            "conditional_candidates_abs_p": float(cond_env.loc[cond_env.stratum == "candidates", "abs_p"].iloc[0]),
            "conditional_noncandidates_signed_p": float(cond_env.loc[cond_env.stratum == "noncandidates", "signed_p"].iloc[0]),
            "conditional_noncandidates_abs_p": float(cond_env.loc[cond_env.stratum == "noncandidates", "abs_p"].iloc[0]),
            "mh_or_abs_decile": float([r for r in mh_env if r["stratification"] == "abs_decile"][0]["mh_or_haldane"]),
            "cmh_p_abs_decile": float([r for r in mh_env if r["stratification"] == "abs_decile"][0]["cmh_p"]),
            "mh_or_signed_decile": float([r for r in mh_env if r["stratification"] == "signed_decile"][0]["mh_or_haldane"]),
            "cmh_p_signed_decile": float([r for r in mh_env if r["stratification"] == "signed_decile"][0]["cmh_p"]),
            "reading": "Published candidate-label enrichment coexists with a null signed continuous association; absolute magnitude is larger in envelope, but this is a label-selection/magnitude phenomenon, not directional biology.",
        })
    pd.DataFrame(env_rows).to_csv(OUT / "B1_ENVELOPE_CONDITIONAL.tsv", sep="\t", index=False)

    summary = {
        "effect_definition_primary": "signed log2(mean 119:118 over kept runs); the Phase 3 B1 rank-biserial used this signed effect, not absolute effect",
        "n_eligible": len(sets["eligible_2076"]),
        "n_strict": len(sets["strict_1989"]),
        "category_tests": tests.to_dict(orient="records"),
        "distributions": dist.to_dict(orient="records"),
        "candidate_dependence": dep_rows,
        "direction_proportions": dirs.to_dict(orient="records"),
        "magnitude_quantiles": quant.to_dict(orient="records"),
        "envelope_consolidated": env_rows,
        "conditional_tests": cond.to_dict(orient="records"),
        "stratified_enrichment": [r for r in mh_rows if r["category"] in
                                   ("envelope_transport_secretion", "information_flow")],
        "interpretation_guardrails": [
            "Label enrichment and signed continuous location are different questions.",
            "Absolute magnitude is a third question and is strongly related to source-q selection.",
            "Tests are descriptive; proteins/genes are not independent biological replicates.",
            "No ClpP mechanism, substrate, degradation or pathogenic inference is permitted.",
        ],
    }
    (OUT / "PHASE4_B1_SUMMARY.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps({k: summary[k] for k in
                      ["n_eligible", "n_strict", "effect_definition_primary"]}, indent=2))
    print("\nSigned vs absolute tests:")
    print(tests[["analysis_set", "category", "n_category", "signed_rank_biserial", "signed_q_BH7",
                 "abs_rank_biserial", "abs_q_BH7"]].to_string(index=False))
    print("\nCandidate dependence:")
    print(pd.DataFrame(dep_rows).to_string(index=False))


if __name__ == "__main__":
    main()
