#!/usr/bin/env python3
"""Final invariant checks for the Phase 2 deliverables.

This script does not re-fit models. It checks that the saved outputs satisfy
the structural conditions used in the status and GO/NO-GO documents.
"""
from __future__ import annotations

import hashlib
from pathlib import Path

import pandas as pd

from phase2_common import RESULTS, write_tsv

ROOT = Path(".")
P2 = RESULTS.parent


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    rows = []

    def check(name, observed, expected, status, note=""):
        rows.append({"check": name, "observed": observed, "expected": expected,
                     "status": status, "note": note})

    m = pd.read_csv(RESULTS / "PROTEIN_IDENTITY_MASTER.tsv", sep="\t")
    check("master_accessions", len(m), 2207, "PASS" if len(m) == 2207 else "FAIL")
    check("unique_GN_strings", m["gn_raw"].nunique(), 2202,
          "PASS" if m["gn_raw"].nunique() == 2202 else "FAIL")
    check("identity_groups", m["identity_group"].nunique(), 2200,
          "PASS" if m["identity_group"].nunique() == 2200 else "FAIL")
    check("unique_mapped_genes", m["ncbi_gene_id"].nunique(), 1917,
          "PASS" if m["ncbi_gene_id"].nunique() == 1917 else "FAIL")
    for flag, expected in [("candidate_published_C337", 337),
                           ("candidate_C332", 332),
                           ("candidate_C286_historical", 286),
                           ("candidate_C297", 297)]:
        obs = int(m[flag].sum())
        check(f"count_{flag}", obs, expected, "PASS" if obs == expected else "FAIL")
    check("candidates_all_eligible", int(m.loc[m.candidate_published_C337 == 1, "eligible_2076"].sum()),
          337, "PASS" if int(m.loc[m.candidate_published_C337 == 1, "eligible_2076"].sum()) == 337 else "FAIL")
    check("candidates_all_complete119", int(m.loc[m.candidate_published_C337 == 1, "n_valid_119"].eq(3).sum()),
          337, "PASS" if int(m.loc[m.candidate_published_C337 == 1, "n_valid_119"].eq(3).sum()) == 337 else "FAIL")
    check("fc_max_abs_residual_le_1e-6", float(m["fc_residual"].abs().max()), 1e-6,
          "PASS" if float(m["fc_residual"].abs().max()) <= 1e-6 else "FAIL")

    # Enrichment structure.
    e = pd.read_csv(RESULTS / "ENRICHMENT_REBUILT.tsv", sep="\t")
    a01 = e[e["analysis_id"] == "A01_primary_eligible_C337"]
    check("A01_category_count", len(a01), 7, "PASS" if len(a01) == 7 else "FAIL")
    cells = ["cell_a_candidate_in_category", "cell_b_candidate_outside",
             "cell_c_background_non_candidate_in_category",
             "cell_d_background_non_candidate_outside"]
    check("A01_cells_sum_2076", int(a01[cells].sum(axis=1).iloc[0]), 2076,
          "PASS" if int(a01[cells].sum(axis=1).iloc[0]) == 2076 else "FAIL")
    passing = e[e["status"] == "PASS"]["analysis_id"].nunique()
    check("enrichment_pass_analyses", passing, 17,
          "PASS" if passing == 17 else "FAIL",
          "A17/A18 are intentional containment failures and are excluded")
    grid = pd.read_csv(RESULTS / "BACKGROUND_CANDIDATE_GRID.tsv", sep="\t")
    fail_containment = int(grid["status"].eq("FAIL_CONTAINMENT").sum())
    check("enrichment_expected_containment_failures", fail_containment, 2,
          "PASS" if fail_containment == 2 else "FAIL")

    # RNA model verification: no FAIL rows.
    rv = pd.read_csv(RESULTS / "RNA_MANUSCRIPT_VERIFICATION.tsv", sep="\t")
    rv_bad = rv[rv["status"].eq("FAIL")]
    check("RNA_verification_no_FAIL", len(rv_bad), 0,
          "PASS" if len(rv_bad) == 0 else "FAIL")

    # C1 models all converged.
    c1 = pd.read_csv(RESULTS / "C1_LOGISTIC_ADJUSTED.tsv", sep="\t")
    check("C1_models_all_converged", bool(c1["converged"].all()), True,
          "PASS" if bool(c1["converged"].all()) else "FAIL")
    check("C1_n", int(c1["n"].iloc[0]), 2076,
          "PASS" if int(c1["n"].iloc[0]) == 2076 else "FAIL")

    # C2 non-empty 2x2 cells sum to 1801.
    c2 = pd.read_csv(RESULTS / "C2_ENRICHMENT_COMPARISON.tsv", sep="\t")
    c2cells = ["cell_a_candidate_in_category", "cell_b_candidate_outside",
               "cell_c_background_noncandidate_in_category",
               "cell_d_background_noncandidate_outside"]
    nonempty = c2[c2["cells_sum_status"] == "PASS"]
    bad_c2 = nonempty[nonempty[c2cells].sum(axis=1) != 1801]
    check("C2_nonempty_cells_sum_1801", len(bad_c2), 0,
          "PASS" if len(bad_c2) == 0 else "FAIL")
    check("C2_sources", c2["source"].nunique(), 3,
          "PASS" if c2["source"].nunique() == 3 else "FAIL")
    check("C2_categories_per_source", c2.groupby("source").size().min(), 7,
          "PASS" if c2.groupby("source").size().min() == 7 else "FAIL")

    # C3 primary n.
    c3 = pd.read_csv(RESULTS / "C3_CORRELATION.tsv", sep="\t")
    cand = c3[c3["analysis_set"] == "candidate_C297"]
    check("C3_candidate_n", int(cand["n"].iloc[0]), 296,
          "PASS" if int(cand["n"].iloc[0]) == 296 else "FAIL")
    bg = c3[c3["analysis_set"] == "background_eligible"]
    check("C3_background_n", int(bg["n"].iloc[0]), 1534,
          "PASS" if int(bg["n"].iloc[0]) == 1534 else "FAIL")

    # Input manifest hashes.
    man = pd.read_csv(RESULTS / "INPUT_VERSION_MANIFEST.tsv", sep="\t")
    checked = 0
    bad = 0
    for _, r in man.iterrows():
        p = ROOT / r["path"] if isinstance(r["path"], str) and r["path"] else None
        if p and p.exists():
            checked += 1
            if sha256(p) != r["sha256"]:
                bad += 1
    expected_paths = int(man["path"].notna().sum())
    check("manifest_files_checked", checked, expected_paths,
          "PASS" if checked == expected_paths and bad == 0 else "FAIL",
          f"{bad} hash mismatches")

    out = pd.DataFrame(rows)
    write_tsv(out, RESULTS / "PHASE2_VALIDATION.tsv")
    print(out.to_string(index=False))
    print("FAIL rows:", len(out[out["status"] == "FAIL"]))


if __name__ == "__main__":
    main()
