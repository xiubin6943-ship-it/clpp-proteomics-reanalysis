#!/usr/bin/env python3
"""Build the frozen R3 specification tables for PXD052252.

This script computes differential analysis and candidate/background sets only.
It does not compute enrichment. Each specification directory is self-contained
and is the input to both proteo_audit and clusterProfiler.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List, Sequence, Set, Tuple

import numpy as np
import pandas as pd

from r3_common import (
    add_eligibility,
    compute_stats,
    read_obo_bp,
    read_uniprot_go,
    write_tsv,
)

ROOT = Path(__file__).resolve().parents[1]
UNITS = ROOT / "results" / "units"
SPECS = ROOT / "results" / "specs"
SPECS.mkdir(parents=True, exist_ok=True)

UNIPROT_GO = Path("./phase5_R2/inputs/external/uniprot_ecoli_go.tsv")
OBO = Path("./phase5_R2/inputs/external/go-basic.obo.gz")

CONTRASTS = {
    "primary": {
        "a": ["WT_1", "WT_2", "WT_3"],
        "b": ["mnmA_1", "mnmA_2", "mnmA_3"],
        "label": "WT_vs_mnmA",
    },
    "secondary": {
        "a": ["WT_1", "WT_2", "WT_3"],
        "b": ["tusA_1", "tusA_2", "tusA_3"],
        "label": "WT_vs_tusA",
    },
}

SPEC_DEFS: List[Tuple[str, Dict[str, str]]] = [
    ("R0", {"unit": "PG", "elig": "E_two", "cand": "C_label", "bg": "B_all", "ann": "A_union"}),
    ("V1", {"unit": "ACC", "elig": "E_two", "cand": "C_label", "bg": "B_all", "ann": "A_union"}),
    ("V2", {"unit": "GENE", "elig": "E_two", "cand": "C_label", "bg": "B_all", "ann": "A_gene"}),
    ("V3", {"unit": "PG", "elig": "E_any", "cand": "C_label", "bg": "B_all", "ann": "A_union"}),
    ("V4", {"unit": "PG", "elig": "E_complete", "cand": "C_label", "bg": "B_all", "ann": "A_union"}),
    ("V5", {"unit": "PG", "elig": "E_two", "cand": "C_q", "bg": "B_all", "ann": "A_union"}),
    ("V6", {"unit": "PG", "elig": "E_two", "cand": "C_top10", "bg": "B_all", "ann": "A_union"}),
    ("V7", {"unit": "PG", "elig": "E_two", "cand": "C_label", "bg": "B_annotated", "ann": "A_union"}),
    ("V8", {"unit": "PG", "elig": "E_two", "cand": "C_label", "bg": "B_detected_any", "ann": "A_union"}),
    ("V9", {"unit": "PG", "elig": "E_two", "cand": "C_label", "bg": "B_all", "ann": "A_first"}),
    ("I1", {"unit": "ACC", "elig": "E_any", "cand": "C_q", "bg": "B_annotated", "ann": "A_union"}),
    ("I2", {"unit": "GENE", "elig": "E_complete", "cand": "C_top10", "bg": "B_all", "ann": "A_gene"}),
]

CAND_COL = {
    "C_label": "candidate_label",
    "C_q": "candidate_q",
    "C_top10": "candidate_top10",
}


def split_ids(value: object) -> List[str]:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return []
    return [x.strip() for x in str(value).split(";") if x.strip()]


def annotation_map(
    unit_df: pd.DataFrame,
    unit_type: str,
    ann_rule: str,
    entry_go: Dict[str, Set[str]],
    gene_go: Dict[str, Set[str]],
    bp_names: Dict[str, str],
) -> Dict[str, Set[str]]:
    out: Dict[str, Set[str]] = {}
    for _, r in unit_df.iterrows():
        uid = str(r["unit_id"])
        go: Set[str] = set()
        if unit_type == "PG":
            if ann_rule == "A_union":
                accs = split_ids(r["annotation_accessions"])
            elif ann_rule == "A_first":
                accs = [str(r["first_accession"])] if str(r["first_accession"]) else []
            else:
                raise ValueError(f"annotation rule {ann_rule} not valid for PG")
            for acc in accs:
                go.update(entry_go.get(acc, set()))
        elif unit_type == "ACC":
            if ann_rule != "A_union":
                raise ValueError(f"annotation rule {ann_rule} not valid for ACC")
            go.update(entry_go.get(uid, set()))
        elif unit_type == "GENE":
            if ann_rule != "A_gene":
                raise ValueError(f"annotation rule {ann_rule} not valid for GENE")
            gene = str(r["annotation_gene"])
            if gene:
                go.update(gene_go.get(gene, set()))
                if not go:
                    # Fallback: the selected group's accessions. This is only
                    # used when the UniProt primary-gene map has no entry.
                    for acc in split_ids(r["annotation_accessions"]):
                        go.update(entry_go.get(acc, set()))
        else:
            raise ValueError(f"unknown unit type: {unit_type}")
        out[uid] = {g for g in go if g in bp_names}
    return out


def build_spec(
    unit_df: pd.DataFrame,
    stats: pd.DataFrame,
    elig: str,
    cand: str,
    bg: str,
    ann_go: Dict[str, Set[str]],
    bp_names: Dict[str, str],
    n_a: int,
    n_b: int,
    spec_id: str,
    contrast: str,
    params: Dict[str, str],
) -> Dict[str, object]:
    d = unit_df.merge(stats, on="unit_id", how="left", validate="one_to_one")
    d = add_eligibility(d, "unit_id", elig, n_a, n_b)
    selected_col = CAND_COL[cand]
    d["candidate_selected"] = d[selected_col].astype(int)

    if bg == "B_all":
        bg_mask = d["eligible"] == 1
    elif bg == "B_annotated":
        bg_mask = (d["eligible"] == 1) & d["unit_id"].map(lambda u: bool(ann_go.get(str(u)))).astype(bool)
    elif bg == "B_detected_any":
        bg_mask = (d["n_valid_a"] >= 1) | (d["n_valid_b"] >= 1)
    else:
        raise ValueError(f"unknown background: {bg}")
    d["in_background"] = bg_mask.astype(int)

    candidate_full = (d["eligible"] == 1) & (d["candidate_selected"] == 1)
    candidate_tested = candidate_full & (d["in_background"] == 1)
    d["candidate_full"] = candidate_full.astype(int)
    d["candidate_tested"] = candidate_tested.astype(int)
    d["excluded_by_background"] = (candidate_full & ~bg_mask).astype(int)

    outdir = SPECS / f"PXD052252__{contrast}__{spec_id}"
    outdir.mkdir(parents=True, exist_ok=True)

    status = d.loc[d["in_background"] == 1, [
        "unit_id", "candidate_tested", "eligible", "n_valid_a", "n_valid_b",
        "log2FC", "p_value", "q_value", "test_status",
    ]].rename(columns={"candidate_tested": "candidate"})
    status = status.sort_values("unit_id")
    write_tsv(status, outdir / "status.tsv")
    write_tsv(pd.DataFrame({"unit_id": sorted(d.loc[d["in_background"] == 1, "unit_id"])}),
              outdir / "background.tsv")
    write_tsv(pd.DataFrame({"unit_id": sorted(d.loc[candidate_tested, "unit_id"])}),
              outdir / "candidates.tsv")
    write_tsv(pd.DataFrame({"unit_id": sorted(d.loc[candidate_full, "unit_id"])}),
              outdir / "candidates_full.tsv")
    write_tsv(pd.DataFrame({"unit_id": sorted(d.loc[d["excluded_by_background"] == 1, "unit_id"])}),
              outdir / "excluded_candidates.tsv")

    term_rows = []
    for uid in sorted(d.loc[d["in_background"] == 1, "unit_id"]):
        for go_id in sorted(ann_go.get(str(uid), set())):
            term_rows.append({
                "unit_id": uid,
                "go_id": go_id,
                "go_name": bp_names.get(go_id, ""),
                "candidate": 0,
            })
    terms = pd.DataFrame(term_rows, columns=["unit_id", "go_id", "go_name", "candidate"])
    write_tsv(terms, outdir / "terms.tsv")

    stats_out = d[[
        "unit_id", "unit_type", "source_group_id", "n_accessions",
        "n_gene_symbols", "accessions", "gene_symbols", "first_accession",
        "annotation_accessions", "annotation_gene", "peptides", "total_lfq",
        "fasta_species", "truth_species", "n_valid_a", "n_valid_b",
        "mean_log2_a", "mean_log2_b", "log2FC", "p_value", "q_value",
        "test_status", "eligible", "testable", "candidate_label",
        "candidate_q", "candidate_top10", "candidate_selected", "in_background",
        "candidate_full", "candidate_tested", "excluded_by_background",
    ]].copy()
    write_tsv(stats_out.sort_values("unit_id"), outdir / "stats.tsv")

    n_bg = int((d["in_background"] == 1).sum())
    n_bg_ann = int(sum(bool(ann_go.get(str(u))) for u in d.loc[d["in_background"] == 1, "unit_id"]))
    n_cand_full = int(candidate_full.sum())
    n_cand_tested = int(candidate_tested.sum())
    n_cand_ann = int(sum(bool(ann_go.get(str(u))) for u in d.loc[candidate_full, "unit_id"]))
    n_terms = int(terms["go_id"].nunique())
    spec = {
        "spec_id": spec_id,
        "dataset": "PXD052252",
        "contrast": contrast,
        "params": params,
        "n_units_total": int(len(d)),
        "n_eligible": int((d["eligible"] == 1).sum()),
        "n_testable_eligible": int(((d["eligible"] == 1) & (d["testable"] == 1)).sum()),
        "n_not_testable_eligible": int(((d["eligible"] == 1) & (d["testable"] == 0)).sum()),
        "n_background": n_bg,
        "n_background_annotated": n_bg_ann,
        "n_candidate_full": n_cand_full,
        "n_candidate_tested": n_cand_tested,
        "n_excluded_candidates": int((candidate_full & ~bg_mask).sum()),
        "n_candidate_full_annotated": n_cand_ann,
        "n_terms": n_terms,
        "coverage_background": (n_bg_ann / n_bg) if n_bg else None,
        "coverage_candidate_full": (n_cand_ann / n_cand_full) if n_cand_full else None,
        "coverage_gap_pp": (100.0 * (n_cand_ann / n_cand_full - n_bg_ann / n_bg)) if n_bg and n_cand_full else None,
    }
    (outdir / "spec.json").write_text(json.dumps(spec, indent=2, sort_keys=True) + "\n")
    return spec


def main() -> None:
    bp_names = read_obo_bp(OBO)
    entry_go, gene_go, _ = read_uniprot_go(UNIPROT_GO)

    registry = []
    for contrast, cdef in CONTRASTS.items():
        a, b = cdef["a"], cdef["b"]
        for spec_id, params in SPEC_DEFS:
            unit_df = pd.read_csv(
                UNITS / f"PXD052252_{params['unit']}.tsv",
                sep="\t", dtype={"unit_id": str}, low_memory=False,
            )
            stats = compute_stats(unit_df, "unit_id", a, b)
            ann_go = annotation_map(
                unit_df, params["unit"], params["ann"], entry_go, gene_go, bp_names
            )
            spec = build_spec(
                unit_df, stats, params["elig"], params["cand"], params["bg"],
                ann_go, bp_names, len(a), len(b), spec_id, contrast, params,
            )
            spec["contrast_label"] = cdef["label"]
            registry.append(spec)

    reg = pd.DataFrame(registry)
    write_tsv(reg, SPECS / "SPEC_REGISTRY.tsv")
    print(reg[[
        "spec_id", "contrast", "n_units_total", "n_eligible", "n_testable_eligible",
        "n_not_testable_eligible", "n_background", "n_background_annotated",
        "n_candidate_full", "n_candidate_tested", "n_excluded_candidates",
        "n_terms", "coverage_background", "coverage_candidate_full", "coverage_gap_pp",
    ]].to_string(index=False))


if __name__ == "__main__":
    main()
