#!/usr/bin/env python3
"""Known-truth candidate performance on PXD003881.

Truth is species membership from the deposited FASTA headers: E. coli proteins
change with spike level; human proteins do not. Metrics are benchmark-specific
and are not estimates of real-world error prevalence.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

from r3_common import add_eligibility, compute_stats, write_tsv

ROOT = Path(__file__).resolve().parents[1]
UNITS = ROOT / "results" / "units"
OUT = ROOT / "results" / "known_truth"
OUT.mkdir(parents=True, exist_ok=True)

CONTRASTS = {
    "E_vs_A": {"a": ["A_1", "A_2", "A_3", "A_4"], "b": ["E_1", "E_2", "E_3", "E_4"], "label": "3x_vs_1x"},
    "C_vs_A": {"a": ["A_1", "A_2", "A_3", "A_4"], "b": ["C_1", "C_2", "C_3", "C_4"], "label": "2x_vs_1x"},
}
ELIGS = ["E_any", "E_two", "E_complete"]
CANDS = ["candidate_label", "candidate_q", "candidate_top10"]


def metrics_row(d: pd.DataFrame, cand_col: str) -> Dict[str, object]:
    e = d[(d["eligible"] == 1) & d["truth_species"].isin(["EC", "HS"])].copy()
    pos = e[e["truth_species"] == "EC"]
    neg = e[e["truth_species"] == "HS"]
    tp = int(((e[cand_col] == 1) & (e["truth_species"] == "EC")).sum())
    fp = int(((e[cand_col] == 1) & (e["truth_species"] == "HS")).sum())
    fn = int(((e[cand_col] == 0) & (e["truth_species"] == "EC")).sum())
    tn = int(((e[cand_col] == 0) & (e["truth_species"] == "HS")).sum())
    return {
        "n_truth_pos_eligible": int(len(pos)),
        "n_truth_neg_eligible": int(len(neg)),
        "n_truth_pos_candidate": tp,
        "n_truth_neg_candidate": fp,
        "tp": tp,
        "fp": fp,
        "fn": fn,
        "tn": tn,
        "recall": (tp / (tp + fn)) if (tp + fn) else None,
        "fpr": (fp / (fp + tn)) if (fp + tn) else None,
        "precision": (tp / (tp + fp)) if (tp + fp) else None,
        "candidate_total_eligible": int((d.loc[d["eligible"] == 1, cand_col] == 1).sum()),
        "n_eligible": int((d["eligible"] == 1).sum()),
        "n_not_testable_eligible": int(((d["eligible"] == 1) & (d["testable"] == 0)).sum()),
        "n_mixed_unknown_eligible": int(
            ((d["eligible"] == 1) & ~d["truth_species"].isin(["EC", "HS"])).sum()
        ),
    }


def main() -> None:
    rows: List[Dict[str, object]] = []
    label_rows: List[Dict[str, object]] = []
    medians: Dict[str, object] = {}

    for unit in ["PG", "ACC", "GENE"]:
        df = pd.read_csv(
            UNITS / f"PXD003881_{unit}.tsv",
            sep="\t", dtype={"unit_id": str}, low_memory=False,
        )
        label_rows.append({
            "dataset": "PXD003881",
            "unit_type": unit,
            "n_units": int(len(df)),
            "EC": int((df["truth_species"] == "EC").sum()),
            "HS": int((df["truth_species"] == "HS").sum()),
            "MIXED": int((df["truth_species"] == "MIXED").sum()),
            "UNKNOWN": int((df["truth_species"] == "UNKNOWN").sum()),
            "multi_accession_units": int((pd.to_numeric(df["n_accessions"], errors="coerce") > 1).sum()),
            "missing_gene_units": int(df["unit_id"].astype(str).str.startswith("GENE_MISSING_").sum()),
        })
        for contrast, cdef in CONTRASTS.items():
            stats = compute_stats(df, "unit_id", cdef["a"], cdef["b"])
            for elig in ELIGS:
                d = df.merge(stats, on="unit_id", how="left", validate="one_to_one")
                d = add_eligibility(d, "unit_id", elig, len(cdef["a"]), len(cdef["b"]))
                # Descriptive median effects for the reference unit/eligibility.
                if unit == "PG" and elig == "E_two":
                    for sp in ["EC", "HS"]:
                        vals = d.loc[(d["eligible"] == 1) & (d["truth_species"] == sp), "log2FC"].dropna()
                        medians[f"{contrast}_{sp}_median_log2FC"] = float(np.median(vals)) if len(vals) else None
                        medians[f"{contrast}_{sp}_n"] = int(len(vals))
                for cand_col in CANDS:
                    row = {
                        "dataset": "PXD003881",
                        "unit_type": unit,
                        "contrast": contrast,
                        "contrast_label": cdef["label"],
                        "eligibility": elig,
                        "candidate_definition": cand_col,
                    }
                    row.update(metrics_row(d, cand_col))
                    rows.append(row)

    out = pd.DataFrame(rows)
    write_tsv(out, OUT / "KNOWN_TRUTH_PERFORMANCE.tsv")
    write_tsv(pd.DataFrame(label_rows), OUT / "TRUTH_LABEL_AUDIT.tsv")
    (OUT / "KNOWN_TRUTH_SUMMARY.json").write_text(
        json.dumps({
            "truth_definition": "EC = Escherichia coli-only FASTA header; HS = Homo sapiens-only; MIXED/UNKNOWN excluded from truth metrics",
            "median_effects_PG_E_two": medians,
            "note": "Benchmark-specific; not real-world error prevalence.",
        }, indent=2, sort_keys=True) + "\n"
    )
    print(out.to_string(index=False))
    print(json.dumps(medians, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
