#!/usr/bin/env python3
"""Fair comparison of proteo_audit and clusterProfiler on identical inputs.

The two tools do not implement the same test. clusterProfiler's `enricher`
uses a one-sided hypergeometric upper-tail test and, when a custom TERM2GENE
is supplied, intersects the annotated genes with `universe`; unannotated
candidate and background IDs therefore do not enter its 2x2 table.
proteo_audit uses a two-sided Fisher exact test on the declared candidate and
background sets, including members without annotation.

To separate implementation/annotation handling from the test alternative we
reconstruct four cells on a common term set:

  annotated / one-sided   (clusterProfiler-equivalent)
  annotated / two-sided
  full      / one-sided
  full      / two-sided   (proteo_audit-equivalent)

The reconstruction is verified against clusterProfiler's reported p-values and
against proteo_audit's reported two-sided p-values before any comparison is
interpreted.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, hypergeom, spearmanr

from r3_common import bh_q, write_tsv

ROOT = Path(__file__).resolve().parents[1]
SPECS = ROOT / "results" / "specs"
AUDIT = ROOT / "results" / "audit" / "enrichment"
CP = ROOT / "results" / "clusterprofiler"
OUT = ROOT / "results" / "comparison"
OUT.mkdir(parents=True, exist_ok=True)


def ratio_parts(value: str) -> Tuple[int, int]:
    a, b = str(value).split("/")
    return int(a), int(b)


def safe_log2_haldane(a: float, b: float, c: float, d: float) -> float:
    return float(
        np.log2(((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5)))
    )


def two_sided(a: float, b: float, c: float, d: float) -> float:
    return float(fisher_exact([[a, b], [c, d]], alternative="two-sided")[1])


def one_sided(a: float, M: float, N: float, n: float) -> float:
    return float(hypergeom.sf(a - 1, N, M, n))


def read_spec(spec_dir: Path) -> Dict[str, object]:
    info = json.loads((spec_dir / "spec.json").read_text())
    terms = pd.read_csv(spec_dir / "terms.tsv", sep="\t", dtype=str)
    cand_full = pd.read_csv(spec_dir / "candidates_full.tsv", sep="\t", dtype=str)
    bg = pd.read_csv(spec_dir / "background.tsv", sep="\t", dtype=str)
    status = pd.read_csv(spec_dir / "status.tsv", sep="\t", dtype=str)
    status_cand = set(status.loc[status["candidate"] == "1", "unit_id"])
    ann_bg = set(terms["unit_id"])
    ann_cand = status_cand & ann_bg
    term_members = {
        go: set(g["unit_id"]) for go, g in terms.groupby("go_id", sort=False)
    }
    return {
        "info": info,
        "n_ann_bg": len(ann_bg),
        "n_ann_cand": len(ann_cand),
        "n_bg": len(bg),
        "n_cand": len(status_cand),
        "n_cand_full_definition": len(cand_full),
        "n_excluded_candidates": int(info.get(
            "n_excluded_candidates", len(cand_full) - len(status_cand)
        )),
        "term_members": term_members,
        "n_terms_input": int(terms["go_id"].nunique()),
        "n_status_rows": len(status),
    }


def compare_spec(spec_dir: Path) -> Tuple[Dict[str, object], List[Dict[str, object]]]:
    spec_id = spec_dir.name
    s = read_spec(spec_dir)
    info = s["info"]
    dataset = info["dataset"]
    contrast = info["contrast"]
    unit = info["params"]["unit"]
    elig = info["params"]["elig"]
    cand_def = info["params"]["cand"]
    bg_def = info["params"]["bg"]
    ann_def = info["params"]["ann"]

    cp = pd.read_csv(CP / f"{spec_id}.tsv", sep="\t", dtype={"ID": str})
    pr = pd.read_csv(AUDIT / spec_id / "enrichment_terms.tsv", sep="\t", dtype={"term_id": str})

    cp = cp.rename(columns={"ID": "term_id", "Description": "term_name"})
    cp["k"] = cp["GeneRatio"].map(lambda x: ratio_parts(x)[0])
    cp["n_cp"] = cp["GeneRatio"].map(lambda x: ratio_parts(x)[1])
    cp["M_cp"] = cp["BgRatio"].map(lambda x: ratio_parts(x)[0])
    cp["N_cp"] = cp["BgRatio"].map(lambda x: ratio_parts(x)[1])
    cp["p_cp"] = pd.to_numeric(cp["pvalue"], errors="coerce")
    cp["q_cp_native"] = pd.to_numeric(cp["p.adjust"], errors="coerce")
    cp["log2OR_cp"] = [
        safe_log2_haldane(k, n - k, M - k, N - M - n + k)
        for k, n, M, N in zip(cp["k"], cp["n_cp"], cp["M_cp"], cp["N_cp"])
    ]

    # Verify clusterProfiler's own test and BH adjustment from its reported
    # ratios. Any discrepancy here would invalidate the decomposition.
    cp["p_cp_reconstructed"] = [
        one_sided(k, M, N, n)
        for k, M, N, n in zip(cp["k"], cp["M_cp"], cp["N_cp"], cp["n_cp"])
    ]
    cp["q_cp_reconstructed"] = bh_q(cp["p_cp_reconstructed"])
    cp["p_diff_cp"] = (cp["p_cp"] - cp["p_cp_reconstructed"]).abs()
    cp["q_diff_cp"] = (cp["q_cp_native"] - cp["q_cp_reconstructed"]).abs()

    # Annotated counts derived independently from terms.tsv. These must match
    # clusterProfiler's GeneRatio/BgRatio if the annotation-drop explanation is
    # correct.
    status_cand = set(
        pd.read_csv(spec_dir / "status.tsv", sep="\t", dtype=str)
        .loc[lambda d: d["candidate"] == "1", "unit_id"]
    )
    cp["M_ann"] = cp["term_id"].map(
        lambda x: len(s["term_members"].get(x, set()))
    )
    cp["k_ann"] = cp["term_id"].map(
        lambda x: len(s["term_members"].get(x, set()) & status_cand)
    )
    cp["n_ann"] = s["n_ann_cand"]
    cp["N_ann"] = s["n_ann_bg"]
    cp["count_diff_M"] = (cp["M_ann"] - cp["M_cp"]).abs()
    cp["count_diff_k"] = (cp["k_ann"] - cp["k"]).abs()
    cp["count_diff_n"] = (cp["n_ann"] - cp["n_cp"]).abs()
    cp["count_diff_N"] = (cp["N_ann"] - cp["N_cp"]).abs()

    # Two-sided Fisher on the same annotated 2x2, to isolate the test
    # alternative from annotation handling.
    cp["p_ann_two"] = [
        two_sided(k, n - k, M - k, N - M - n + k)
        for k, n, M, N in zip(cp["k"], cp["n_cp"], cp["M_cp"], cp["N_cp"])
    ]
    cp["q_ann_two_native"] = bh_q(cp["p_ann_two"])
    cp["p_ann_one"] = cp["p_cp"]
    cp["q_ann_one_native"] = cp["q_cp_native"]
    cp["log2OR_ann"] = cp["log2OR_cp"]

    # proteo_audit full-background results.
    pr["a"] = pd.to_numeric(pr["n_candidate_term"], errors="raise")
    pr["b"] = pd.to_numeric(pr["n_candidate_not_term"], errors="raise")
    pr["c"] = pd.to_numeric(pr["n_noncandidate_term"], errors="raise")
    pr["d"] = pd.to_numeric(pr["n_noncandidate_not_term"], errors="raise")
    pr["N_p"] = pr["a"] + pr["b"] + pr["c"] + pr["d"]
    pr["n_p"] = pr["a"] + pr["b"]
    pr["M_p"] = pr["a"] + pr["c"]
    pr["p_proteo"] = pd.to_numeric(pr["p_value"], errors="raise")
    pr["q_proteo_native"] = pd.to_numeric(pr["q_value"], errors="raise")
    pr["p_full_two"] = pr["p_proteo"]
    pr["q_full_two_native"] = pr["q_proteo_native"]
    pr["p_full_one"] = [
        one_sided(a, M, N, n)
        for a, M, N, n in zip(pr["a"], pr["M_p"], pr["N_p"], pr["n_p"])
    ]
    pr["q_full_one_native"] = bh_q(pr["p_full_one"])
    pr["log2OR_full"] = [
        safe_log2_haldane(a, b, c, d)
        for a, b, c, d in zip(pr["a"], pr["b"], pr["c"], pr["d"])
    ]

    # Verify proteo_audit's reported two-sided p-values from its 2x2 cells.
    pr["p_proteo_reconstructed"] = [
        two_sided(a, b, c, d)
        for a, b, c, d in zip(pr["a"], pr["b"], pr["c"], pr["d"])
    ]
    pr["p_diff_proteo"] = (pr["p_proteo"] - pr["p_proteo_reconstructed"]).abs()

    cp_idx = cp.set_index("term_id")
    pr_idx = pr.set_index("term_id")
    shared = sorted(set(cp_idx.index) & set(pr_idx.index))
    cp_only = sorted(set(cp_idx.index) - set(pr_idx.index))
    pr_only = sorted(set(pr_idx.index) - set(cp_idx.index))

    # Common-family q values: recompute BH on the shared term set for all four
    # variants so that q-status attribution is not confounded by a one-term
    # difference in the multiple-testing family.
    cps = cp_idx.loc[shared]
    prs = pr_idx.loc[shared]
    q = pd.DataFrame(index=shared)
    q["q_ann_one_common"] = bh_q(cps["p_ann_one"])
    q["q_ann_two_common"] = bh_q(cps["p_ann_two"])
    q["q_full_one_common"] = bh_q(prs["p_full_one"])
    q["q_full_two_common"] = bh_q(prs["p_full_two"])
    q["q_cp_native"] = cps["q_cp_native"]
    q["q_proteo_native"] = prs["q_proteo_native"]
    q["q_ann_one_native"] = cps["q_ann_one_native"]
    q["q_ann_two_native"] = cps["q_ann_two_native"]
    q["q_full_one_native"] = prs["q_full_one_native"]
    q["q_full_two_native"] = prs["q_full_two_native"]
    q["cp_p_common"] = cps["p_ann_one"]
    q["cp_or_common"] = np.exp2(cps["log2OR_ann"])
    q["proteo_or_common"] = np.exp2(prs["log2OR_full"])

    q["sig_ann_one"] = q["q_ann_one_common"] < 0.05
    q["sig_ann_two"] = q["q_ann_two_common"] < 0.05
    q["sig_full_one"] = q["q_full_one_common"] < 0.05
    q["sig_full_two"] = q["q_full_two_common"] < 0.05
    q["sig_cp_native"] = q["q_cp_native"] < 0.05
    q["sig_proteo_native"] = q["q_proteo_native"] < 0.05

    def classify(row: pd.Series) -> str:
        if bool(row["sig_ann_one"]) == bool(row["sig_full_two"]):
            return "none"
        ann_eff = bool(row["sig_ann_one"]) != bool(row["sig_full_one"])
        test_ann = bool(row["sig_ann_one"]) != bool(row["sig_ann_two"])
        test_full = bool(row["sig_full_one"]) != bool(row["sig_full_two"])
        test_eff = test_ann or test_full
        if ann_eff and not test_eff:
            return "annotation_handling"
        if test_eff and not ann_eff:
            # clusterProfiler's one-sided upper tail is blind to depletion:
            # for OR < 1 its p-value is near 1, not merely about 2x the
            # two-sided p-value.
            if row["cp_or_common"] < 1 and row["cp_p_common"] > 0.5:
                return "one_sided_direction_depletion"
            return "two_sided_magnitude"
        if ann_eff and test_eff:
            return "both"
        return "interaction_or_family"

    q["crossing_class"] = q.apply(classify, axis=1)

    # Term-level output combines native q, common-family q and counts.
    term_rows: List[Dict[str, object]] = []
    for term_id in sorted(set(cp_idx.index) | set(pr_idx.index)):
        row: Dict[str, object] = {
            "dataset": dataset,
            "contrast": contrast,
            "spec_id": spec_id,
            "unit": unit,
            "eligibility": elig,
            "candidate_definition": cand_def,
            "background_definition": bg_def,
            "annotation_rule": ann_def,
            "term_id": term_id,
            "term_name": (
                cp_idx.loc[term_id, "term_name"] if term_id in cp_idx.index
                else pr_idx.loc[term_id, "term_name"]
            ),
        }
        if term_id in cp_idx.index:
            c = cp_idx.loc[term_id]
            row.update({
                "cp_present": 1,
                "cp_k": int(c["k"]), "cp_n": int(c["n_cp"]),
                "cp_M": int(c["M_cp"]), "cp_N": int(c["N_cp"]),
                "cp_p": float(c["p_cp"]), "cp_q_native": float(c["q_cp_native"]),
                "cp_log2OR_haldane": float(c["log2OR_cp"]),
            })
        else:
            row["cp_present"] = 0
        if term_id in pr_idx.index:
            p = pr_idx.loc[term_id]
            row.update({
                "proteo_present": 1,
                "proteo_a": int(p["a"]), "proteo_b": int(p["b"]),
                "proteo_c": int(p["c"]), "proteo_d": int(p["d"]),
                "proteo_n": int(p["n_p"]), "proteo_N": int(p["N_p"]),
                "proteo_M": int(p["M_p"]),
                "proteo_p": float(p["p_proteo"]),
                "proteo_q_native": float(p["q_proteo_native"]),
                "proteo_log2OR_haldane": float(p["log2OR_full"]),
            })
        else:
            row["proteo_present"] = 0
        if term_id in q.index:
            for col in [
                "q_ann_one_common", "q_ann_two_common", "q_full_one_common",
                "q_full_two_common", "q_cp_native", "q_proteo_native",
                "q_ann_one_native", "q_ann_two_native",
                "q_full_one_native", "q_full_two_native",
            ]:
                row[col] = float(q.loc[term_id, col])
            for col in ["sig_ann_one", "sig_ann_two", "sig_full_one",
                        "sig_full_two", "sig_cp_native", "sig_proteo_native"]:
                row[col] = int(bool(q.loc[term_id, col]))
            row["crossing_class"] = q.loc[term_id, "crossing_class"]
        term_rows.append(row)

    # Summary metrics.
    cp_sig_native = set(cp_idx.index[cp_idx["q_cp_native"] < 0.05])
    pr_sig_native = set(pr_idx.index[pr_idx["q_proteo_native"] < 0.05])
    common_sig_cp = set(q.index[q["sig_ann_one"]])
    common_sig_pr = set(q.index[q["sig_full_two"]])
    crossings = q[q["sig_ann_one"] != q["sig_full_two"]]
    class_counts = crossings["crossing_class"].value_counts().to_dict()

    if shared:
        neglog_cp = -np.log10(np.clip(cps["p_ann_one"].values.astype(float), 1e-300, 1))
        neglog_pr = -np.log10(np.clip(prs["p_full_two"].values.astype(float), 1e-300, 1))
        rho_p = float(spearmanr(neglog_cp, neglog_pr).statistic)
        rho_or = float(spearmanr(cps["log2OR_ann"].values.astype(float),
                                 prs["log2OR_full"].values.astype(float)).statistic)
        max_dq_native = float((cps["q_cp_native"] - prs["q_proteo_native"]).abs().max())
        max_dq_common = float((q["q_ann_one_common"] - q["q_full_two_common"]).abs().max())
        max_dor = float((cps["log2OR_ann"] - prs["log2OR_full"]).abs().max())
        union_sig = common_sig_cp | common_sig_pr
        jaccard = (len(common_sig_cp & common_sig_pr) / len(union_sig)) if union_sig else 1.0
    else:
        rho_p = rho_or = max_dq_native = max_dq_common = max_dor = float("nan")
        jaccard = float("nan")

    summary: Dict[str, object] = {
        "dataset": dataset,
        "contrast": contrast,
        "spec_id": spec_id,
        "unit": unit,
        "eligibility": elig,
        "candidate_definition": cand_def,
        "background_definition": bg_def,
        "annotation_rule": ann_def,
        "n_terms_cp": int(len(cp_idx)),
        "n_terms_proteo": int(len(pr_idx)),
        "n_shared_terms": len(shared),
        "n_cp_only_terms": len(cp_only),
        "n_proteo_only_terms": len(pr_only),
        "n_background_input": int(s["n_bg"]),
        "n_background_cp_effective": int(cp["N_cp"].iloc[0]) if len(cp) else 0,
        "n_unannotated_background_cp": int(s["n_bg"] - (cp["N_cp"].iloc[0] if len(cp) else 0)),
        "n_candidate_input": int(s["n_cand"]),
        "n_candidate_definition_full": int(s["n_cand_full_definition"]),
        "n_excluded_candidates": int(s["n_excluded_candidates"]),
        "n_candidate_cp_effective": int(cp["n_cp"].iloc[0]) if len(cp) else 0,
        "n_unannotated_candidates_cp": int(s["n_cand"] - s["n_ann_cand"]),
        "n_annotated_background": int(s["n_ann_bg"]),
        "n_annotated_candidates": int(s["n_ann_cand"]),
        "cp_q_lt_0_05_native": len(cp_sig_native),
        "proteo_q_lt_0_05_native": len(pr_sig_native),
        "n_q_status_agree_common": int(len(q) - len(crossings)),
        "n_q_crossings_common": int(len(crossings)),
        "n_crossings_annotation_handling": int(class_counts.get("annotation_handling", 0)),
        "n_crossings_one_sided_direction_depletion": int(class_counts.get("one_sided_direction_depletion", 0)),
        "n_crossings_two_sided_magnitude": int(class_counts.get("two_sided_magnitude", 0)),
        "n_crossings_test_alternative_total": int(
            class_counts.get("one_sided_direction_depletion", 0)
            + class_counts.get("two_sided_magnitude", 0)
        ),
        "n_crossings_both": int(class_counts.get("both", 0)),
        "n_crossings_interaction_or_family": int(class_counts.get("interaction_or_family", 0)),
        "n_cp_only_significant_native": len(cp_sig_native - pr_sig_native),
        "n_proteo_only_significant_native": len(pr_sig_native - cp_sig_native),
        "n_shared_significant_native": len(cp_sig_native & pr_sig_native),
        "jaccard_significant_common": jaccard,
        "spearman_neglog10p_shared": rho_p,
        "spearman_log2OR_shared": rho_or,
        "max_abs_delta_q_native": max_dq_native,
        "max_abs_delta_q_common": max_dq_common,
        "max_abs_delta_log2OR_haldane": max_dor,
        "max_abs_p_diff_cp_reconstruction": float(cp["p_diff_cp"].max()) if len(cp) else float("nan"),
        "max_abs_q_diff_cp_reconstruction": float(cp["q_diff_cp"].max()) if len(cp) else float("nan"),
        "max_abs_p_diff_proteo_reconstruction": float(pr["p_diff_proteo"].max()) if len(pr) else float("nan"),
        "max_count_diff_M": int(cp["count_diff_M"].max()) if len(cp) else 0,
        "max_count_diff_k": int(cp["count_diff_k"].max()) if len(cp) else 0,
        "max_count_diff_n": int(cp["count_diff_n"].max()) if len(cp) else 0,
        "max_count_diff_N": int(cp["count_diff_N"].max()) if len(cp) else 0,
    }
    return summary, term_rows


def main() -> None:
    spec_dirs = sorted(p for p in SPECS.iterdir() if p.is_dir())
    summaries: List[Dict[str, object]] = []
    term_rows: List[Dict[str, object]] = []
    for spec_dir in spec_dirs:
        s, t = compare_spec(spec_dir)
        summaries.append(s)
        term_rows.extend(t)
    summary_df = pd.DataFrame(summaries)
    terms_df = pd.DataFrame(term_rows)
    write_tsv(summary_df, OUT / "TOOL_COMPARISON_SUMMARY.tsv")
    write_tsv(terms_df, OUT / "TOOL_COMPARISON_TERMS.tsv")

    # Compact verification table: one row per spec x term with the four
    # reconstructed p/q values and counts.
    verify_cols = [
        "dataset", "contrast", "spec_id", "term_id", "term_name",
        "cp_present", "proteo_present", "cp_k", "cp_n", "cp_M", "cp_N",
        "proteo_a", "proteo_b", "proteo_c", "proteo_d",
        "cp_p", "cp_q_native", "proteo_p", "proteo_q_native",
        "q_ann_one_common", "q_ann_two_common", "q_full_one_common",
        "q_full_two_common", "sig_ann_one", "sig_ann_two",
        "sig_full_one", "sig_full_two", "crossing_class",
    ]
    verify = terms_df[[c for c in verify_cols if c in terms_df.columns]].copy()
    write_tsv(verify, OUT / "ONE_SIDED_VERIFICATION.tsv")

    print(summary_df[[
        "spec_id", "n_terms_cp", "n_terms_proteo", "n_shared_terms",
        "n_q_crossings_common", "n_crossings_annotation_handling",
        "n_crossings_one_sided_direction_depletion",
        "n_crossings_two_sided_magnitude", "n_crossings_both",
        "max_abs_p_diff_cp_reconstruction", "max_abs_p_diff_proteo_reconstruction",
    ]].to_string(index=False))
    print("\ncrossing classes:")
    print(summary_df[[
        "n_crossings_annotation_handling",
        "n_crossings_one_sided_direction_depletion",
        "n_crossings_two_sided_magnitude",
        "n_crossings_both", "n_crossings_interaction_or_family",
    ]].sum().to_string())


if __name__ == "__main__":
    main()
