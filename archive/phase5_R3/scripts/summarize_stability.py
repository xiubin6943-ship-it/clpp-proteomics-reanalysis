#!/usr/bin/env python3
"""Summarise which GO terms remain significant across the specification grid.

A term is 'always significant' only if it is tested in every specification and
has q < 0.05 in every specification. A term that is not tested in a
specification is not silently counted as non-significant; it is recorded as
not testable in that specification.
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, List

import pandas as pd

from r3_common import write_tsv

ROOT = Path(__file__).resolve().parents[1]
AUDIT = ROOT / "results" / "audit" / "enrichment"
OUT = ROOT / "results" / "stability"
OUT.mkdir(parents=True, exist_ok=True)

SPECS = ["R0", "V1", "V2", "V3", "V4", "V5", "V6", "V7", "V8", "V9", "I1", "I2"]


def main() -> None:
    matrix_rows: List[Dict[str, object]] = []
    summary_rows: List[Dict[str, object]] = []
    for contrast in ["primary", "secondary"]:
        tables: Dict[str, pd.DataFrame] = {}
        names: Dict[str, str] = {}
        for spec in SPECS:
            sid = f"PXD052252__{contrast}__{spec}"
            t = pd.read_csv(AUDIT / sid / "enrichment_terms.tsv", sep="\t",
                            dtype={"term_id": str})
            tables[spec] = t.set_index("term_id")
            names.update(dict(zip(t["term_id"], t["term_name"])))
        all_terms = sorted(set().union(*(set(t.index) for t in tables.values())))
        for term_id in all_terms:
            row: Dict[str, object] = {
                "contrast": contrast,
                "term_id": term_id,
                "term_name": names.get(term_id, ""),
            }
            tested = 0
            sig = 0
            sig_specs: List[str] = []
            qvals: List[float] = []
            for spec in SPECS:
                t = tables[spec]
                if term_id in t.index:
                    q = float(t.loc[term_id, "q_value"])
                    row[f"q_{spec}"] = q
                    row[f"status_{spec}"] = int(q < 0.05)
                    tested += 1
                    qvals.append(q)
                    if q < 0.05:
                        sig += 1
                        sig_specs.append(spec)
                else:
                    row[f"q_{spec}"] = None
                    row[f"status_{spec}"] = None
            row["n_specs_tested"] = tested
            row["n_specs_significant"] = sig
            row["specs_significant"] = ";".join(sig_specs)
            row["q_min"] = min(qvals) if qvals else None
            row["q_max"] = max(qvals) if qvals else None
            row["always_significant_if_tested"] = int(tested == len(SPECS) and sig == len(SPECS))
            row["never_significant_if_tested"] = int(tested == len(SPECS) and sig == 0)
            row["variable_if_tested"] = int(tested == len(SPECS) and 0 < sig < len(SPECS))
            row["tested_in_all_specs"] = int(tested == len(SPECS))
            matrix_rows.append(row)

        m = pd.DataFrame([r for r in matrix_rows if r["contrast"] == contrast])
        summary_rows.append({
            "contrast": contrast,
            "n_terms_union": len(m),
            "n_terms_tested_in_all_specs": int(m["tested_in_all_specs"].sum()),
            "n_always_significant_if_tested": int(m["always_significant_if_tested"].sum()),
            "n_never_significant_if_tested": int(m["never_significant_if_tested"].sum()),
            "n_variable_if_tested": int(m["variable_if_tested"].sum()),
            "n_significant_R0": int((m["status_R0"] == 1).sum()),
            "n_R0_significant_lost_in_at_least_one_spec": int(
                ((m["status_R0"] == 1) & (m["n_specs_significant"] < m["n_specs_tested"])).sum()
            ),
            "n_R0_nonsignificant_gained_in_at_least_one_spec": int(
                ((m["status_R0"] == 0) & (m["n_specs_significant"] > 0)).sum()
            ),
        })

    matrix = pd.DataFrame(matrix_rows)
    summary = pd.DataFrame(summary_rows)
    write_tsv(matrix, OUT / "TERM_STABILITY_MATRIX.tsv")
    write_tsv(summary, OUT / "STABLE_TERMS_SUMMARY.tsv")

    print(summary.to_string(index=False))
    print("\nalways significant (tested in all specs):")
    print(matrix[matrix["always_significant_if_tested"] == 1][
        ["contrast", "term_id", "term_name", "n_specs_significant", "q_min", "q_max"]
    ].to_string(index=False))
    print("\nvariable terms (tested in all specs):")
    print(matrix[matrix["variable_if_tested"] == 1][
        ["contrast", "term_id", "term_name", "n_specs_significant", "specs_significant"]
    ].to_string(index=False))


if __name__ == "__main__":
    main()
