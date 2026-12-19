#!/usr/bin/env python3
"""P3-A4: specification-robustness matrix for the 17 PASS Phase 2 analyses.

This is an extraction/synthesis of the frozen Phase 2 results, not 17
independent replications. Pairwise overlaps are measured on the underlying
accessions represented by each identity unit.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p3_lib as L

OUT = L.RESULTS
CAT_LABEL = dict(L.CATEGORIES)
CAT_LABEL.update({"other_annotated": "Other annotated", "unannotated": "Unannotated"})

META = {
    "A01_primary_eligible_C337": dict(
        family="primary", unit="accession", candidate="C337", background="eligible_2076",
        detection="any valid 119 PVal + >=1 run Total>=1.5 with valid 119:118",
        annotation="keyword Table S2 on current NCBI products",
        description="Primary repaired analysis"),
    "A02_complete_C337": dict(
        family="background_accession", unit="accession", candidate="C337", background="complete_2007",
        detection="valid 119 and 121 in all three runs",
        annotation="keyword Table S2 on current NCBI products",
        description="Complete-case background"),
    "A03_strict_C337": dict(
        family="background_accession", unit="accession", candidate="C337", background="strict_1989",
        detection=">=2 kept runs (Total>=1.5, valid ratio)",
        annotation="keyword Table S2 on current NCBI products",
        description="Strict >=2 kept-run background"),
    "A04_identified_C337": dict(
        family="background_accession", unit="accession", candidate="C337", background="identified_2207",
        detection="identified in any run",
        annotation="keyword Table S2 on current NCBI products",
        description="All identified accessions"),
    "A05_any_C337": dict(
        family="background_accession", unit="accession", candidate="C337", background="any_2172",
        detection="any valid 119:118 ratio + any 119 PVal",
        annotation="keyword Table S2 on current NCBI products",
        description="Any-quantified background"),
    "A06_eligible_C332": dict(
        family="candidate_accession", unit="accession", candidate="C332", background="eligible_2076",
        detection="same as A01",
        annotation="keyword Table S2 on current NCBI products",
        description="Crosswalk-mapped 332 candidates"),
    "A07_eligible_C286": dict(
        family="candidate_accession", unit="accession", candidate="C286", background="eligible_2076",
        detection="same as A01",
        annotation="keyword Table S2 on current NCBI products",
        description="Historical contained 286 candidates"),
    "A08_eligible_C337_annotation_recovery": dict(
        family="annotation", unit="accession", candidate="C337", background="eligible_2076",
        detection="same as A01",
        annotation="keyword Table S2 + mmc4 candidate locus/symbol recovery",
        description="Candidate annotation recovery"),
    "A09_gene_eligible_C297": dict(
        family="identity_gene", unit="gene", candidate="C297", background="gene_eligible_1801",
        detection="gene has >=1 eligible accession",
        annotation="keyword Table S2 on current NCBI products",
        description="Unique-gene eligible"),
    "A10_gene_complete_C297": dict(
        family="background_gene", unit="gene", candidate="C297", background="gene_complete_1734",
        detection="gene has >=1 complete-case accession",
        annotation="keyword Table S2 on current NCBI products",
        description="Unique-gene complete-case"),
    "A11_gene_all_C297": dict(
        family="background_gene", unit="gene", candidate="C297", background="gene_all_1917",
        detection="all uniquely mapped genes",
        annotation="keyword Table S2 on current NCBI products",
        description="Unique-gene all mapped"),
    "A12_gene_eligible_C286genes": dict(
        family="candidate_gene", unit="gene", candidate="C286_genes", background="gene_eligible_1801",
        detection="gene has >=1 eligible accession",
        annotation="keyword Table S2 on current NCBI products",
        description="Historical 286 represented genes"),
    "A13_group_eligible_C337": dict(
        family="identity_group", unit="group", candidate="C337_groups", background="group_eligible_2069",
        detection="group has >=1 eligible accession",
        annotation="keyword Table S2 on current NCBI products",
        description="Identity-group eligible"),
    "A14_group_all_C337": dict(
        family="background_group", unit="group", candidate="C337_groups", background="group_all_2200",
        detection="all identity groups",
        annotation="keyword Table S2 on current NCBI products",
        description="Identity-group all"),
    "A15_hist_2202_C286": dict(
        family="candidate_gn", unit="gn", candidate="C286_GN", background="hist_2202",
        detection="ProteinPilot GN union across three runs",
        annotation="keyword Table S2 on current NCBI products",
        description="Historical GN 2,202 background, C286"),
    "A16_hist_2202_C337_PSGN": dict(
        family="identity_gn", unit="gn", candidate="C337_PSGN", background="hist_2202",
        detection="ProteinPilot GN union across three runs",
        annotation="keyword Table S2 on current NCBI products",
        description="Historical GN 2,202 background, C337"),
    "A19_hist_eligible_C337_PSGN": dict(
        family="background_gn", unit="gn", candidate="C337_PSGN", background="hist_eligible_2071",
        detection="GN has >=1 eligible accession",
        annotation="keyword Table S2 on current NCBI products",
        description="Historical GN eligible background, C337"),
}


def main():
    d, _ = L.build()
    e = pd.read_csv(L.P2 / "results/ENRICHMENT_REBUILT.tsv", sep="\t")
    grid = pd.read_csv(L.P2 / "results/BACKGROUND_CANDIDATE_GRID.tsv", sep="\t")
    members = pd.read_csv(L.P2 / "results/ENRICHMENT_MEMBERS.tsv", sep="\t")

    pass_ids = list(META)
    e = e[e.analysis_id.isin(pass_ids)].copy()
    grid = grid[grid.analysis_id.isin(pass_ids)].set_index("analysis_id")

    # Underlying accession maps.
    maps = {
        "accession": {a: {a} for a in d.accession},
        "gn": d.groupby("gn").accession.apply(lambda s: set(s)).to_dict(),
        "group": d.groupby("identity_group").accession.apply(lambda s: set(s)).to_dict(),
        "gene": d[d.gene_id != ""].groupby("gene_id").accession.apply(lambda s: set(s)).to_dict(),
    }
    prim_c = set(d.loc[d.candidate_C337 == 1, "accession"])
    prim_b = set(d.loc[d.eligible == 1, "accession"])

    ov = []
    cand_sets, bg_sets = {}, {}
    for aid, g in members[members.analysis_id.isin(pass_ids)].groupby("analysis_id"):
        ut = g.unit_type.iloc[0]
        cset = set().union(*[maps[ut][u] for u in g.loc[g.is_candidate == 1, "unit_id"]])
        bset = set().union(*[maps[ut][u] for u in g.unit_id])
        cand_sets[aid] = cset
        bg_sets[aid] = bset
        ov.append({
            "analysis_id": aid, "unit_type": ut,
            "candidate_units_n": int(g.is_candidate.sum()),
            "candidate_underlying_accessions": len(cset),
            "candidate_overlap_with_C337": len(cset & prim_c),
            "candidate_extra_accessions_not_in_C337": len(cset - prim_c),
            "background_units_n": len(g),
            "background_underlying_accessions": len(bset),
            "background_overlap_with_A01_eligible": len(bset & prim_b),
            "background_extra_accessions_not_in_A01": len(bset - prim_b),
            "candidate_jaccard_with_C337": len(cset & prim_c) / len(cset | prim_c),
            "background_jaccard_with_A01_eligible": len(bset & prim_b) / len(bset | prim_b),
        })
    ovdf = pd.DataFrame(ov).set_index("analysis_id")

    # Long specification matrix.
    rows = []
    for _, r in e.iterrows():
        meta = META[r.analysis_id]
        o = ovdf.loc[r.analysis_id]
        rows.append({
            "analysis_id": r.analysis_id, "analysis_family": meta["family"],
            "analysis_description": meta["description"], "unit_type": r.unit_type,
            "candidate_definition": meta["candidate"], "candidate_n": int(r.cand_n),
            "background_definition": meta["background"], "background_n": int(r.bg_n),
            "annotation_source": meta["annotation"], "detection_condition": meta["detection"],
            "candidate_units_n": int(o.candidate_units_n),
            "candidate_underlying_accessions": int(o.candidate_underlying_accessions),
            "candidate_extra_accessions_not_in_C337": int(o.candidate_extra_accessions_not_in_C337),
            "candidate_jaccard_with_C337": float(o.candidate_jaccard_with_C337),
            "background_underlying_accessions": int(o.background_underlying_accessions),
            "background_jaccard_with_A01_eligible": float(o.background_jaccard_with_A01_eligible),
            "category": r.category, "category_label": CAT_LABEL.get(r.category, r.category),
            "a": int(r.cell_a_candidate_in_category),
            "b": int(r.cell_b_candidate_outside),
            "c": int(r.cell_c_background_non_candidate_in_category),
            "d": int(r.cell_d_background_non_candidate_outside),
            "OR": float(r.OR_haldane), "ci_lo": float(r.ci_lo), "ci_hi": float(r.ci_hi),
            "p": float(r.p_two_sided), "q_BH7": float(r.q_BH7),
            "direction": "enriched" if r.OR_haldane > 1 else ("depleted" if r.OR_haldane < 1 else "neutral"),
            "q_lt_0.05": bool(r.q_BH7 < 0.05) if r.status == "PASS" else False,
            "testable": bool(r.status == "PASS"), "phase2_row_status": r.status,
            "cells_sum": int(r.cell_a_candidate_in_category + r.cell_b_candidate_outside +
                             r.cell_c_background_non_candidate_in_category +
                             r.cell_d_background_non_candidate_outside),
        })
    matrix = pd.DataFrame(rows)
    # Verify counts/containment from the Phase 2 grid.
    for aid in pass_ids:
        g = matrix[matrix.analysis_id == aid]
        gg = grid.loc[aid]
        if not (g.background_n.nunique() == 1 and int(g.background_n.iloc[0]) == int(gg.bg_n)):
            raise RuntimeError(f"{aid}: background count mismatch")
        if not (g.candidate_n.nunique() == 1 and int(g.candidate_n.iloc[0]) == int(gg.candidate_n)):
            raise RuntimeError(f"{aid}: candidate count mismatch")
        if not (g.cells_sum == g.background_n).all():
            raise RuntimeError(f"{aid}: cells do not sum to background")
    L.write(matrix, OUT / "SPECIFICATION_ROBUSTNESS_MATRIX.tsv")

    # Summary by robustness domain.
    domains = {
        "candidate_definition_accession": ["A01_primary_eligible_C337", "A06_eligible_C332", "A07_eligible_C286"],
        "background_accession": ["A01_primary_eligible_C337", "A02_complete_C337", "A03_strict_C337",
                                 "A04_identified_C337", "A05_any_C337"],
        "background_gene": ["A09_gene_eligible_C297", "A10_gene_complete_C297", "A11_gene_all_C297"],
        "background_group": ["A13_group_eligible_C337", "A14_group_all_C337"],
        "background_GN": ["A16_hist_2202_C337_PSGN", "A19_hist_eligible_C337_PSGN"],
        "identity_current_candidate": ["A01_primary_eligible_C337", "A09_gene_eligible_C297",
                                       "A13_group_eligible_C337", "A16_hist_2202_C337_PSGN"],
        "annotation_rule": ["A01_primary_eligible_C337", "A08_eligible_C337_annotation_recovery"],
    }
    notes = {
        "candidate_definition_accession": "C337, C332 and C286 are nested candidate subsets at the same 2,076 background; not independent.",
        "background_accession": "Five overlapping accession backgrounds; A02/A03 are subsets of A01/A04 while A05 is any-quantified.",
        "background_gene": "Three gene backgrounds sharing the C297 candidate genes; nested/overlapping definitions.",
        "background_group": "Two group backgrounds sharing C337; eligible versus all groups.",
        "background_GN": "Historical GN backgrounds sharing C337; 2,202 all versus 2,071 eligible.",
        "identity_current_candidate": "Accession, gene, group and GN representations of the same source candidate labels; the gene level excludes 40 candidates without a unique gene. Not independent datasets.",
        "annotation_rule": "Same units and candidate membership; candidate annotation recovery changes category assignment. For information flow the 2x2 cells are unchanged, so its q difference is a BH7 family-composition effect, not a changed association.",
    }
    srows = []
    for dom, ids in domains.items():
        sub = matrix[matrix.analysis_id.isin(ids)]
        for cat in L.CAT_DISPLAY:
            x = sub[(sub.category == cat) & sub.testable]
            if len(x) == 0:
                continue
            dirs = sorted(set(x.direction))
            srows.append({
                "domain": dom, "analyses": ";".join(ids), "n_analyses": len(ids),
                "category": cat, "category_label": CAT_LABEL.get(cat, cat),
                "n_testable": len(x), "n_significant": int(x["q_lt_0.05"].sum()),
                "OR_min": x.OR.min(), "OR_max": x.OR.max(), "OR_median": x.OR.median(),
                "q_min": x.q_BH7.min(), "q_max": x.q_BH7.max(),
                "directions": ";".join(dirs),
                "direction_consistency": "consistent" if len(dirs) == 1 else "mixed",
                "domain_note": notes[dom],
                "OR_by_analysis": "; ".join(f"{r.analysis_id}={r.OR:.4f}" for _, r in x.iterrows()),
                "q_by_analysis": "; ".join(f"{r.analysis_id}={r.q_BH7:.4g}" for _, r in x.iterrows()),
            })
    summary = pd.DataFrame(srows)
    L.write(summary, OUT / "SPECIFICATION_ROBUSTNESS_SUMMARY.tsv")

    # Interdependence summary.
    inter = []
    for dom, ids in domains.items():
        inter.append({
            "family": dom, "n_analyses": len(ids), "analyses": ";".join(ids),
            "shared_candidate_units": int(matrix[matrix.analysis_id.isin(ids)].groupby("analysis_id").candidate_n.first().nunique() == 1),
            "n_candidate_definitions": int(matrix[matrix.analysis_id.isin(ids)].groupby("analysis_id").candidate_definition.first().nunique()),
            "n_background_definitions": int(matrix[matrix.analysis_id.isin(ids)].groupby("analysis_id").background_definition.first().nunique()),
            "n_unit_types": int(matrix[matrix.analysis_id.isin(ids)].groupby("analysis_id").unit_type.first().nunique()),
            "n_annotation_rules": int(matrix[matrix.analysis_id.isin(ids)].groupby("analysis_id").annotation_source.first().nunique()),
            "varied_factor": notes[dom],
        })
    inter.append({
        "family": "ALL_17", "n_analyses": len(pass_ids), "analyses": ";".join(pass_ids),
        "shared_candidate_units": 0, "n_candidate_definitions": 5,
        "n_background_definitions": int(matrix.groupby("analysis_id").background_definition.first().nunique()),
        "n_unit_types": int(matrix.groupby("analysis_id").unit_type.first().nunique()),
        "n_annotation_rules": int(matrix.groupby("analysis_id").annotation_source.first().nunique()),
        "varied_factor": "All 17 specifications reuse the same 2,207 accessions, the same source q labels and the same three ProteinSummary runs; they are sensitivity specifications, not independent experiments or biological replicates.",
    })
    interdf = pd.DataFrame(inter)
    L.write(interdf, OUT / "SPECIFICATION_INTERDEPENDENCE.tsv")

    # Pairwise underlying-accession overlap.
    pair = []
    aids = list(ovdf.index)
    for a in aids:
        for b in aids:
            ca, cb = cand_sets[a], cand_sets[b]
            ba, bb = bg_sets[a], bg_sets[b]
            pair.append({
                "analysis_a": a, "analysis_b": b,
                "candidate_shared_accessions": len(ca & cb),
                "candidate_jaccard": len(ca & cb) / len(ca | cb) if (ca | cb) else np.nan,
                "background_shared_accessions": len(ba & bb),
                "background_jaccard": len(ba & bb) / len(ba | bb) if (ba | bb) else np.nan,
                "same_unit_type": int(ovdf.loc[a, "unit_type"] == ovdf.loc[b, "unit_type"]),
            })
    L.write(pd.DataFrame(pair), OUT / "SPECIFICATION_PAIRWISE_OVERLAP.tsv")

    summary_json = {
        "n_analyses": len(pass_ids),
        "n_matrix_rows": len(matrix),
        "n_testable_rows": int(matrix.testable.sum()),
        "n_noninterpretable_rows": int((~matrix.testable).sum()),
        "n_unique_candidate_definitions": int(matrix.groupby("analysis_id").candidate_definition.first().nunique()),
        "n_underlying_candidate_sets": 5,
        "n_unique_background_definitions": int(matrix.groupby("analysis_id").background_definition.first().nunique()),
        "n_unique_unit_types": int(matrix.groupby("analysis_id").unit_type.first().nunique()),
        "n_unique_annotation_rules": int(matrix.groupby("analysis_id").annotation_source.first().nunique()),
        "independent_datasets": 1,
        "interdependence": interdf.to_dict(orient="records"),
        "category_summary": summary.to_dict(orient="records"),
    }
    with open(OUT / "PHASE3_A4_SUMMARY.json", "w") as fh:
        json.dump(summary_json, fh, indent=2)
    print(json.dumps({k: v for k, v in summary_json.items() if k not in ("category_summary", "interdependence")}, indent=2))
    print("\nSummary by domain/category:")
    print(summary[["domain", "category", "n_testable", "n_significant", "OR_min", "OR_max",
                   "q_min", "q_max", "direction_consistency"]].to_string(index=False))


if __name__ == "__main__":
    main()
