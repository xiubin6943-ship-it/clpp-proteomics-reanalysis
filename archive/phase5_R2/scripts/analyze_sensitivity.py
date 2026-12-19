#!/usr/bin/env python3
"""Summarize the frozen PXD052252 audit sensitivity analyses.

All comparisons are descriptive. No enrichment result is selected as a
biological finding.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
OUT = RES

CONTRASTS = ["primary", "secondary"]
BACKGROUNDS = ["B_test", "B_quant"]
RULES = ["first", "union"]
KEYS = [f"{c}_{b}_{r}" for c in CONTRASTS for b in BACKGROUNDS for r in RULES]


def read_json(path: Path) -> dict:
    return json.loads(path.read_text())


def term_table(key: str) -> pd.DataFrame:
    p = RES / f"AUDIT_ENRICH_{key}" / "enrichment_terms.tsv"
    d = pd.read_csv(p, sep="\t")
    return d[["term_id", "term_name", "odds_ratio", "q_value", "p_value", "n_term", "n_candidate_term"]]


def compare(key_a: str, key_b: str) -> dict:
    a, b = term_table(key_a), term_table(key_b)
    m = a.merge(b, on="term_id", suffixes=("_a", "_b"), how="inner")
    if m.empty:
        return {"key_a": key_a, "key_b": key_b, "common_terms": 0}
    or_a = m["odds_ratio_a"].to_numpy(float)
    or_b = m["odds_ratio_b"].to_numpy(float)
    if np.allclose(or_a, or_b, equal_nan=True):
        rho = 1.0
    elif len(m) < 2 or np.nanstd(or_a) == 0 or np.nanstd(or_b) == 0:
        rho = None
    else:
        rho = float(stats.spearmanr(or_a, or_b, nan_policy="omit").correlation)
    delta = np.abs(np.log2(or_a) - np.log2(or_b))
    qa = m["q_value_a"].to_numpy(float)
    qb = m["q_value_b"].to_numpy(float)
    cross = np.isfinite(qa) & np.isfinite(qb) & ((qa < 0.05) != (qb < 0.05))
    return {
        "key_a": key_a,
        "key_b": key_b,
        "common_terms": int(len(m)),
        "terms_only_a": int(len(set(a["term_id"]) - set(b["term_id"]))),
        "terms_only_b": int(len(set(b["term_id"]) - set(a["term_id"]))),
        "spearman_OR": rho,
        "max_abs_delta_log2OR": float(np.nanmax(delta)) if len(delta) else None,
        "q_crossing_n": int(cross.sum()),
        "q_crossing_terms": sorted(m.loc[cross, "term_id"].tolist()),
        "q_lt_0_05_a": int((qa < 0.05).sum()),
        "q_lt_0_05_b": int((qb < 0.05).sum()),
    }


def main() -> None:
    summaries = {k: read_json(RES / f"AUDIT_ENRICH_{k}" / "enrichment_summary.json") for k in KEYS}

    comparisons = []
    for c in CONTRASTS:
        comparisons.append(compare(f"{c}_B_test_first", f"{c}_B_test_union"))
        comparisons.append(compare(f"{c}_B_quant_first", f"{c}_B_quant_union"))
        comparisons.append(compare(f"{c}_B_test_first", f"{c}_B_quant_first"))
        comparisons.append(compare(f"{c}_B_test_union", f"{c}_B_quant_union"))

    # Wide term table.
    wide = None
    for k in KEYS:
        d = term_table(k).rename(columns={
            "odds_ratio": f"OR_{k}",
            "q_value": f"q_{k}",
            "p_value": f"p_{k}",
            "n_term": f"nterm_{k}",
            "n_candidate_term": f"ncand_{k}",
        })
        d = d.drop(columns=["term_name"])
        wide = d if wide is None else wide.merge(d, on="term_id", how="outer")
    name = term_table(KEYS[0])[["term_id", "term_name"]]
    wide = name.merge(wide, on="term_id", how="right").sort_values("term_id")
    wide.to_csv(OUT / "EXTERNAL_TERM_COMPARISON.tsv", sep="\t", index=False)

    cross_rows = []
    for c in comparisons:
        if not c.get("q_crossing_terms"):
            continue
        a = term_table(c["key_a"]).set_index("term_id")
        b = term_table(c["key_b"]).set_index("term_id")
        for t in c["q_crossing_terms"]:
            qa = float(a.loc[t, "q_value"])
            qb = float(b.loc[t, "q_value"])
            cross_rows.append({
                "term_id": t,
                "term_name": a.loc[t, "term_name"],
                "contrast": c["key_a"].split("_")[0],
                "comparison": f"{c['key_a']} vs {c['key_b']}",
                "q_a": qa,
                "q_b": qb,
                "direction": "lost_significance" if qa < 0.05 else "gained_significance",
            })
    pd.DataFrame(cross_rows, columns=[
        "term_id", "term_name", "contrast", "comparison", "q_a", "q_b", "direction"
    ]).to_csv(OUT / "EXTERNAL_Q_CROSSINGS.tsv", sep="\t", index=False)

    identity = read_json(RES / "AUDIT_IDENTITY" / "identity_summary.json")
    effects = {c: read_json(RES / f"AUDIT_EFFECTS_{c}" / "effects_summary.json") for c in CONTRASTS}
    containment = {}
    for c in CONTRASTS:
        containment[c] = {}
        for b in ["B_test", "B_quant", "B_cc"]:
            containment[c][b] = read_json(RES / f"AUDIT_CONTAINMENT_{c}_{b}" / "containment_summary.json")
    dataset = read_json(RES / "EXTERNAL_CONTRASTS_SUMMARY.json")
    test_metrics = read_json(ROOT / "tool" / "tests" / "test_output" / "identity" / "identity_summary.json")["truth_metrics"]

    scorecard = {
        "dataset": dataset,
        "identity_audit": {
            "groups": identity["groups"],
            "accession_records": identity["accession_records"],
            "unique_accessions": identity["unique_accessions"],
            "multi_accession_groups": identity["multi_accession_groups"],
            "gene_symbol_records": identity["gene_symbol_records"],
            "unique_gene_symbols": identity["unique_gene_symbols"],
            "shared_gene_symbols": identity["shared_gene_symbols"],
            "shared_gene_symbol_rows": identity["shared_gene_symbol_rows"],
            "missing_gene_symbol_rows": identity["missing_gene_symbol_rows"],
            "reference_gene_mismatch_rows": int(identity["issue_counts"].get("reference_gene_mismatch", 0)),
            "interpretation": "shared gene symbols arise from the same 13 multi-accession groups, not 13 independent duplicate genes",
        },
        "containment": containment,
        "enrichment": summaries,
        "sensitivity": comparisons,
        "effects": effects,
        "artificial_error_test": test_metrics,
        "gates": {
            "B_test_ge_1000": dataset["gates"]["primary_B_test_ge_1000"],
            "primary_candidates_ge_20": dataset["gates"]["primary_candidates_ge_20"],
            "annotation_coverage_ge_0.5": dataset["gates"]["primary_annotation_coverage_ge_0.5"],
            "primary_containment_B_test": containment["primary"]["B_test"]["strict_subset"],
            "primary_containment_B_quant": containment["primary"]["B_quant"]["strict_subset"],
            "artificial_TPR_ge_0.95": all(
                v["TPR"] is not None and v["TPR"] >= 0.95
                for v in test_metrics["by_class"].values()
            ),
            "artificial_FPR_le_0.05": all(
                v["FPR"] is not None and v["FPR"] <= 0.05
                for v in test_metrics["by_class"].values()
            ),
        },
        "boundary": "methods/software audit only; no Brucella/ClpP biology; no source-author candidate reproduction; artificial errors are software tests only",
    }
    (OUT / "EXTERNAL_AUDIT_SCORECARD.json").write_text(
        json.dumps(scorecard, indent=2, sort_keys=True) + "\n"
    )
    (OUT / "EXTERNAL_SENSITIVITY.json").write_text(
        json.dumps({
            "comparisons": comparisons,
            "q_crossings_file": "EXTERNAL_Q_CROSSINGS.tsv",
            "term_comparison_file": "EXTERNAL_TERM_COMPARISON.tsv",
        }, indent=2, sort_keys=True) + "\n"
    )
    print(json.dumps({"comparisons": comparisons, "q_crossings": len(cross_rows)}, indent=2))


if __name__ == "__main__":
    main()
