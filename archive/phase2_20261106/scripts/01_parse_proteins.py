#!/usr/bin/env python3
"""Build PROTEIN_IDENTITY_MASTER.tsv from the three ProteinSummary files."""
from __future__ import annotations

import json
from collections import Counter

import numpy as np
import pandas as pd

from phase2_common import (
    LOGS, RESULTS, build_master, write_tsv,
)


def main():
    master, parse_log, gn_set, pub = build_master()

    checks = []

    def check(name, observed, expected, rule="eq"):
        if rule == "eq":
            ok = observed == expected
        elif rule == "ge":
            ok = observed >= expected
        elif rule == "le":
            ok = observed <= expected
        else:
            ok = False
        checks.append({
            "check": name, "observed": observed, "expected": expected,
            "rule": rule, "status": "PASS" if ok else "FAIL",
        })
        return ok

    check("unique_accessions", len(master), 2207)
    check("unique_GN_strings", len(gn_set), 2202)
    check("candidate_published_C337", int(master["candidate_published_C337"].sum()), 337)
    check("candidate_C332", int(master["candidate_C332"].sum()), 332)
    check("candidate_C286_historical", int(master["candidate_C286_historical"].sum()), 286)
    check("candidate_C297_genes", int(master.loc[master["candidate_published_C337"] == 1, "ncbi_gene_id"].replace("", np.nan).nunique()), 297)
    check("candidates_with_mmc3_record", int(master.loc[master["candidate_published_C337"] == 1, "candidate_has_mmc3_record"].sum()), 332)
    check("eligible_2076", int(master["eligible_2076"].sum()), 2076)
    check("strict_1989", int(master["strict_1989"].sum()), 1989)
    check("complete_case_119_2007", int(master["complete_case_119"].sum()), 2007)
    check("quantified_2172", int(master["quantified_2172"].sum()), 2172)
    check("candidates_all_eligible", int(master.loc[master["candidate_published_C337"] == 1, "eligible_2076"].sum()), 337)
    check("candidates_all_complete119", int(master.loc[master["candidate_published_C337"] == 1, "complete_case_119"].sum()), 337)
    check("mapped_unique_gene_units", int(master.loc[master["ncbi_gene_id"] != "", "ncbi_gene_id"].nunique()), 1917)
    # Unmapped accessions that share the same symbol collapse into one GN group
    # (fur x3, potA x3, ddl x2); 1,917 genes + 283 unmapped GN groups = 2,200.
    expected_groups = int(master.loc[master["ncbi_gene_id"] != "", "ncbi_gene_id"].nunique()) + int(
        master.loc[master["ncbi_gene_id"] == "", "gn_raw"].nunique()
    )
    check("identity_groups", int(master["identity_group"].nunique()), expected_groups)
    check("accession_to_GN_collapse_events", len(master) - len(gn_set), 5)
    check("ambiguous_symbol_accessions", int((master["mapping_method"] == "symbol_ambiguous").sum()), 3)

    # Published FC reconstruction: all 337 should match within 3e-8 after the
    # fixed constant, using only runs with Total >= 1.5.
    cand = master[master["candidate_published_C337"] == 1]
    resid = cand["fc_residual"].dropna()
    check("fc_reconstruction_n", len(resid), 337)
    check("fc_reconstruction_max_abs_residual_lt_1e-6", float(resid.abs().max()), 1e-6, rule="le")

    methods = master["mapping_method"].value_counts().to_dict()
    ns = master["gn_namespace"].value_counts().to_dict()

    write_tsv(master, RESULTS / "PROTEIN_IDENTITY_MASTER.tsv")
    write_tsv(pd.DataFrame(checks), RESULTS / "PROTEIN_IDENTITY_VALIDATION.tsv")

    parse_log_path = LOGS / "protein_parse_log.txt"
    with open(parse_log_path, "w") as fh:
        fh.write("\n".join(parse_log) if parse_log else "no parse anomalies\n")

    summary = {
        "n_accessions": int(len(master)),
        "n_unique_gn": int(len(gn_set)),
        "gn_namespace": ns,
        "mapping_methods": methods,
        "mapping_confidence": master["mapping_confidence"].value_counts().to_dict(),
        "unique_genes": int(master.loc[master["ncbi_gene_id"] != "", "ncbi_gene_id"].nunique()),
        "unmapped_accessions": int((master["ncbi_gene_id"] == "").sum()),
        "identity_groups": int(master["identity_group"].nunique()),
        "candidates": {
            "C337": int(master["candidate_published_C337"].sum()),
            "C332": int(master["candidate_C332"].sum()),
            "C286": int(master["candidate_C286_historical"].sum()),
            "C297_genes": int(master.loc[master["candidate_published_C337"] == 1, "ncbi_gene_id"].replace("", np.nan).nunique()),
        },
        "measurement": {
            "identified": 2207,
            "quantified_or_p_2172": int(master["quantified_2172"].sum()),
            "eligible_2076": int(master["eligible_2076"].sum()),
            "strict_1989": int(master["strict_1989"].sum()),
            "complete_119_2007": int(master["complete_case_119"].sum()),
            "complete_121_2007": int(master["complete_case_121"].sum()),
        },
        "fc_reconstruction": {
            "n": int(len(resid)),
            "median_residual": float(resid.median()),
            "max_abs_residual": float(resid.abs().max()),
            "rule": "log2(mean(119:118 over runs with Total>=1.5)) + 0.013287674",
        },
        "checks_pass": all(c["status"] == "PASS" for c in checks),
        "checks": checks,
        "parse_log_lines": len(parse_log),
    }
    with open(RESULTS / "PROTEIN_IDENTITY_SUMMARY.json", "w") as fh:
        json.dump(summary, fh, indent=2, default=str)

    print(json.dumps(summary, indent=2, default=str))
    if not summary["checks_pass"]:
        raise SystemExit("PROTEIN_IDENTITY_VALIDATION has FAIL checks")


if __name__ == "__main__":
    main()
