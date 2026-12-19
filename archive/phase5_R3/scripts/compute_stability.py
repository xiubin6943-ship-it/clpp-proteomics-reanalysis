#!/usr/bin/env python3
"""Stability of enrichment conclusions across the frozen specification grid.

R0 is the reference specification. Every other specification changes one
pre-analysis choice (or a pre-declared combination). A q-status crossing is a
term that is significant at q < 0.05 in exactly one of R0 and the variant.
Crossings are attributed to member-level changes by mapping every protein or
gene unit back to its source MaxQuant protein group, so multi-accession
expansion is not mistaken for independent biological evidence.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from r3_common import write_tsv

ROOT = Path(__file__).resolve().parents[1]
SPECS = ROOT / "results" / "specs"
AUDIT = ROOT / "results" / "audit" / "enrichment"
OUT = ROOT / "results" / "stability"
OUT.mkdir(parents=True, exist_ok=True)

FACTOR = {
    "V1": ("identity_unit", "ACC instead of PG"),
    "V2": ("identity_unit", "GENE instead of PG; A_gene"),
    "V3": ("eligibility", "E_any instead of E_two"),
    "V4": ("eligibility", "E_complete instead of E_two"),
    "V5": ("candidate_definition", "C_q instead of C_label"),
    "V6": ("candidate_definition", "C_top10 instead of C_label"),
    "V7": ("background_definition", "B_annotated instead of B_all"),
    "V8": ("background_definition", "B_detected_any instead of B_all"),
    "V9": ("annotation_rule", "A_first instead of A_union"),
    "I1": ("combined", "ACC/E_any/C_q/B_annotated/A_union"),
    "I2": ("combined", "GENE/E_complete/C_top10/B_all/A_gene"),
}


def read_spec(spec_id: str) -> Dict[str, object]:
    d = SPECS / spec_id
    info = json.loads((d / "spec.json").read_text())
    stats = pd.read_csv(d / "stats.tsv", sep="\t", dtype={"unit_id": str})
    terms = pd.read_csv(AUDIT / spec_id / "enrichment_terms.tsv", sep="\t",
                        dtype={"term_id": str})
    members = pd.read_csv(AUDIT / spec_id / "enrichment_members.tsv", sep="\t",
                          dtype={"term_id": str, "protein_id": str})
    unit_to_group = dict(zip(stats["unit_id"].astype(str),
                             stats["source_group_id"].astype(str)))
    return {
        "info": info,
        "stats": stats,
        "terms": terms,
        "members": members,
        "unit_to_group": unit_to_group,
    }


def group_sets(members: pd.DataFrame, term_id: str,
               unit_to_group: Dict[str, str]) -> Tuple[Set[str], Set[str]]:
    m = members[members["term_id"] == term_id]
    groups = {unit_to_group.get(pid, pid) for pid in m["protein_id"].astype(str)}
    cand = {
        unit_to_group.get(pid, pid)
        for pid in m.loc[m["candidate"].astype(str) == "1", "protein_id"].astype(str)
    }
    return groups, cand


def member_attribution(r0: Dict[str, object], var: Dict[str, object],
                       term_id: str, t0: pd.DataFrame,
                       tv: pd.DataFrame) -> Dict[str, object]:
    r0_groups, r0_cand = group_sets(r0["members"], term_id, r0["unit_to_group"])
    v_groups, v_cand = group_sets(var["members"], term_id, var["unit_to_group"])
    gained_c = sorted(v_cand - r0_cand)
    lost_c = sorted(r0_cand - v_cand)
    gained_t = sorted(v_groups - r0_groups)
    lost_t = sorted(r0_groups - v_groups)
    cand_change = bool(gained_c or lost_c)
    term_change = bool(gained_t or lost_t)

    def int_val(frame: pd.DataFrame, col: str) -> Optional[int]:
        if term_id not in frame.index:
            return None
        return int(frame.loc[term_id, col])

    n_term_r0 = int_val(t0, "n_term")
    n_term_var = int_val(tv, "n_term")
    n_ct_r0 = int_val(t0, "n_candidate_term")
    n_ct_var = int_val(tv, "n_candidate_term")
    n_c_r0 = int(r0["info"]["n_candidate_tested"])
    n_c_var = int(var["info"]["n_candidate_tested"])
    n_bg_r0 = int(r0["info"]["n_background"])
    n_bg_var = int(var["info"]["n_background"])
    deltas = {
        "n_term_delta": (n_term_var - n_term_r0) if None not in (n_term_var, n_term_r0) else None,
        "n_candidate_term_delta": (
            (n_ct_var - n_ct_r0) if None not in (n_ct_var, n_ct_r0) else None
        ),
        "n_candidate_delta": n_c_var - n_c_r0,
        "n_background_delta": n_bg_var - n_bg_r0,
    }
    any_count_change = any(v not in (None, 0) for v in deltas.values())
    unit_type_var = var["info"]["params"]["unit"]
    unit_expansion = (
        unit_type_var in {"ACC", "GENE"}
        and not cand_change
        and not term_change
        and any_count_change
    )
    if cand_change and term_change:
        cls = "candidate_and_term_group_change"
    elif cand_change:
        cls = "candidate_group_change"
    elif term_change:
        cls = "term_group_change"
    elif unit_expansion:
        cls = "unit_expansion_only"
    elif any_count_change:
        cls = "denominator_change_only"
    else:
        cls = "statistic_only"
    return {
        "unit_type_r0": r0["info"]["params"]["unit"],
        "unit_type_var": unit_type_var,
        "n_term_groups_r0": len(r0_groups),
        "n_term_groups_var": len(v_groups),
        "n_candidate_groups_r0": len(r0_cand),
        "n_candidate_groups_var": len(v_cand),
        "candidate_groups_gained": ";".join(gained_c),
        "candidate_groups_lost": ";".join(lost_c),
        "term_groups_gained": ";".join(gained_t),
        "term_groups_lost": ";".join(lost_t),
        "n_candidate_groups_gained": len(gained_c),
        "n_candidate_groups_lost": len(lost_c),
        "n_term_groups_gained": len(gained_t),
        "n_term_groups_lost": len(lost_t),
        "unit_expansion": int(unit_expansion),
        "member_change_class": cls,
        **deltas,
    }


def compare(contrast: str, spec_id: str, r0: Dict[str, object],
            var: Dict[str, object]) -> Tuple[Dict[str, object], List[Dict[str, object]]]:
    t0 = r0["terms"].set_index("term_id")
    tv = var["terms"].set_index("term_id")
    shared = sorted(set(t0.index) & set(tv.index))
    r0_sig = set(t0.index[t0["q_value"] < 0.05])
    v_sig = set(tv.index[tv["q_value"] < 0.05])
    crossings = sorted(r0_sig ^ v_sig)
    gained = sorted(v_sig - r0_sig)
    lost = sorted(r0_sig - v_sig)

    if shared:
        p0 = np.clip(t0.loc[shared, "p_value"].astype(float).values, 1e-300, 1)
        pv = np.clip(tv.loc[shared, "p_value"].astype(float).values, 1e-300, 1)
        rho_p = float(spearmanr(-np.log10(p0), -np.log10(pv)).statistic)
        or0 = np.log2(t0.loc[shared, "odds_ratio"].astype(float).values)
        orv = np.log2(tv.loc[shared, "odds_ratio"].astype(float).values)
        rho_or = float(spearmanr(or0, orv).statistic)
        max_dor = float(np.nanmax(np.abs(or0 - orv)))
        max_dq = float((t0.loc[shared, "q_value"].astype(float) -
                        tv.loc[shared, "q_value"].astype(float)).abs().max())
    else:
        rho_p = rho_or = max_dor = max_dq = float("nan")

    factor, change = FACTOR[spec_id]
    summary: Dict[str, object] = {
        "dataset": r0["info"]["dataset"],
        "contrast": contrast,
        "spec_id": spec_id,
        "factor": factor,
        "change": change,
        "n_terms_r0": int(len(t0)),
        "n_terms_var": int(len(tv)),
        "n_terms_shared": len(shared),
        "n_significant_r0": len(r0_sig),
        "n_significant_var": len(v_sig),
        "n_shared_significant": len(r0_sig & v_sig),
        "n_q_gained": len(gained),
        "n_q_lost": len(lost),
        "n_q_crossings": len(crossings),
        "jaccard_significant": (
            len(r0_sig & v_sig) / len(r0_sig | v_sig) if (r0_sig | v_sig) else 1.0
        ),
        "spearman_neglog10p_shared": rho_p,
        "spearman_log2OR_shared": rho_or,
        "max_abs_delta_log2OR_shared": max_dor,
        "max_abs_delta_q_shared": max_dq,
    }

    crossing_rows: List[Dict[str, object]] = []
    n_member_change = 0
    n_candidate_change = 0
    n_term_change = 0
    n_unit_expansion = 0
    n_denominator_only = 0
    n_statistic_only = 0
    n_bh_redistribution = 0
    for term_id in crossings:
        row: Dict[str, object] = {
            "dataset": r0["info"]["dataset"],
            "contrast": contrast,
            "spec_id": spec_id,
            "factor": factor,
            "change": change,
            "term_id": term_id,
            "term_name": (t0.loc[term_id, "term_name"] if term_id in t0.index
                          else tv.loc[term_id, "term_name"]),
            "direction": "gained" if term_id in gained else "lost",
        }
        if term_id in t0.index:
            row.update({
                "q_r0": float(t0.loc[term_id, "q_value"]),
                "p_r0": float(t0.loc[term_id, "p_value"]),
                "or_r0": float(t0.loc[term_id, "odds_ratio"]),
                "log2OR_r0": float(np.log2(t0.loc[term_id, "odds_ratio"])),
                "n_term_r0": int(t0.loc[term_id, "n_term"]),
                "n_candidate_term_r0": int(t0.loc[term_id, "n_candidate_term"]),
                "n_candidate_r0": int(r0["info"]["n_candidate_tested"]),
                "n_background_r0": int(r0["info"]["n_background"]),
            })
        if term_id in tv.index:
            row.update({
                "q_var": float(tv.loc[term_id, "q_value"]),
                "p_var": float(tv.loc[term_id, "p_value"]),
                "or_var": float(tv.loc[term_id, "odds_ratio"]),
                "log2OR_var": float(np.log2(tv.loc[term_id, "odds_ratio"])),
                "n_term_var": int(tv.loc[term_id, "n_term"]),
                "n_candidate_term_var": int(tv.loc[term_id, "n_candidate_term"]),
                "n_candidate_var": int(var["info"]["n_candidate_tested"]),
                "n_background_var": int(var["info"]["n_background"]),
            })
        att = member_attribution(r0, var, term_id, t0, tv)
        row.update(att)
        p_r0 = row.get("p_r0")
        p_var = row.get("p_var")
        if p_r0 is not None and p_var is not None:
            row["own_p_change"] = "improved" if p_var < p_r0 else "worsened"
            row["bh_family_redistribution"] = int(
                (row["direction"] == "gained" and p_var > p_r0)
                or (row["direction"] == "lost" and p_var < p_r0)
            )
        else:
            row["own_p_change"] = "not_comparable"
            row["bh_family_redistribution"] = 0
        cls = att["member_change_class"]
        if cls in {"candidate_group_change", "candidate_and_term_group_change",
                   "term_group_change"}:
            n_member_change += 1
        if cls in {"candidate_group_change", "candidate_and_term_group_change"}:
            n_candidate_change += 1
        if cls in {"term_group_change", "candidate_and_term_group_change"}:
            n_term_change += 1
        if att["unit_expansion"]:
            n_unit_expansion += 1
        if cls == "denominator_change_only":
            n_denominator_only += 1
        if cls == "statistic_only":
            n_statistic_only += 1
        if row["bh_family_redistribution"]:
            n_bh_redistribution += 1
        crossing_rows.append(row)

    summary.update({
        "n_crossings_with_member_change": n_member_change,
        "n_crossings_candidate_change": n_candidate_change,
        "n_crossings_term_member_change": n_term_change,
        "n_crossings_unit_expansion": n_unit_expansion,
        "n_crossings_denominator_only": n_denominator_only,
        "n_crossings_statistic_only": n_statistic_only,
        "n_crossings_bh_family_redistribution": n_bh_redistribution,
    })
    return summary, crossing_rows


def main() -> None:
    summaries: List[Dict[str, object]] = []
    crossings: List[Dict[str, object]] = []
    coverage_rows: List[Dict[str, object]] = []

    for contrast in ["primary", "secondary"]:
        r0_id = f"PXD052252__{contrast}__R0"
        r0 = read_spec(r0_id)
        for spec in ["R0", "V1", "V2", "V3", "V4", "V5", "V6", "V7", "V8", "V9", "I1", "I2"]:
            sid = f"PXD052252__{contrast}__{spec}"
            var = read_spec(sid)
            info = var["info"]
            coverage_rows.append({
                "dataset": info["dataset"],
                "contrast": contrast,
                "spec_id": spec,
                "unit": info["params"]["unit"],
                "eligibility": info["params"]["elig"],
                "candidate_definition": info["params"]["cand"],
                "background_definition": info["params"]["bg"],
                "annotation_rule": info["params"]["ann"],
                "n_units_total": info["n_units_total"],
                "n_eligible": info["n_eligible"],
                "n_testable_eligible": info["n_testable_eligible"],
                "n_not_testable_eligible": info["n_not_testable_eligible"],
                "n_background": info["n_background"],
                "n_background_annotated": info["n_background_annotated"],
                "coverage_background": info["coverage_background"],
                "n_candidate_full": info["n_candidate_full"],
                "n_candidate_full_annotated": info["n_candidate_full_annotated"],
                "coverage_candidate_full": info["coverage_candidate_full"],
                "n_candidate_tested": info["n_candidate_tested"],
                "n_excluded_candidates": info["n_excluded_candidates"],
                "coverage_gap_pp": info["coverage_gap_pp"],
            })
            if spec == "R0":
                continue
            s, c = compare(contrast, spec, r0, var)
            summaries.append(s)
            crossings.extend(c)

    summary_df = pd.DataFrame(summaries)
    crossing_df = pd.DataFrame(crossings)
    coverage_df = pd.DataFrame(coverage_rows)
    write_tsv(summary_df, OUT / "STABILITY_METRICS.tsv")
    write_tsv(crossing_df, OUT / "Q_CROSSINGS.tsv")
    write_tsv(coverage_df, OUT / "ANNOTATION_COVERAGE.tsv")

    # Aggregate by factor across both contrasts.
    agg_rows: List[Dict[str, object]] = []
    for factor, g in summary_df.groupby("factor", sort=False):
        agg_rows.append({
            "factor": factor,
            "n_comparisons": len(g),
            "n_contrasts_with_crossing": int((g["n_q_crossings"] > 0).sum()),
            "total_q_crossings": int(g["n_q_crossings"].sum()),
            "total_q_gained": int(g["n_q_gained"].sum()),
            "total_q_lost": int(g["n_q_lost"].sum()),
            "total_candidate_change_crossings": int(g["n_crossings_candidate_change"].sum()),
            "total_term_member_change_crossings": int(g["n_crossings_term_member_change"].sum()),
            "total_unit_expansion_crossings": int(g["n_crossings_unit_expansion"].sum()),
            "total_denominator_only_crossings": int(g["n_crossings_denominator_only"].sum()),
            "total_statistic_only_crossings": int(g["n_crossings_statistic_only"].sum()),
            "max_abs_delta_q": float(g["max_abs_delta_q_shared"].max()),
            "min_spearman_neglog10p": float(g["spearman_neglog10p_shared"].min()),
        })
    agg_df = pd.DataFrame(agg_rows)
    write_tsv(agg_df, OUT / "CROSSING_SUMMARY_BY_FACTOR.tsv")

    print(summary_df[[
        "contrast", "spec_id", "factor", "n_significant_r0", "n_significant_var",
        "n_q_gained", "n_q_lost", "n_q_crossings", "n_crossings_candidate_change",
        "n_crossings_term_member_change", "n_crossings_unit_expansion",
        "n_crossings_denominator_only", "n_crossings_statistic_only",
        "max_abs_delta_q_shared", "spearman_neglog10p_shared",
    ]].to_string(index=False))
    print("\nby factor:")
    print(agg_df.to_string(index=False))
    print("\ncrossings:")
    if len(crossing_df):
        print(crossing_df[[
            "contrast", "spec_id", "factor", "term_id", "term_name", "direction",
            "q_r0", "q_var", "n_candidate_term_r0", "n_candidate_term_var",
            "member_change_class", "n_candidate_groups_gained",
            "n_candidate_groups_lost",
        ]].to_string(index=False))


if __name__ == "__main__":
    main()
