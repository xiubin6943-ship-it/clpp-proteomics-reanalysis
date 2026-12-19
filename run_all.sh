#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

echo "== JPR public code package: core reconstruction =="
echo "root: $(pwd)"
echo "Running the table-based reconstruction. Archived scripts are stored separately."

PS_COUNT=$(ls data/public/protein_summary/*ProteinSummary.txt 2>/dev/null | wc -l || true)
if [ "$PS_COUNT" -lt 3 ]; then
  echo "ERROR: expected 3 ProteinSummary files in data/public/protein_summary/; found $PS_COUNT."
  echo "See DATA_ACQUISITION.md for the three source files and both external workbooks."
  exit 1
fi

python3 - <<'PY'
import hashlib
import sys
from pathlib import Path

root = Path(".")
expected_ps = {
    "20200915-PG1-20060012_3iTRAQ_set1_ProteinSummary.txt": "8ff7bf2b73c27fe98160a1f43990d03b84bf68551f31a2cb6a950986eb09e5bb",
    "20200916-PG1-20060012_3iTRAQ_set2_ProteinSummary.txt": "4194fcdf13a332296eef1a9685a54678a5d20615538f60a54a93497332913348",
    "20200918-PG1-20060012_3iTRAQ_set3_ProteinSummary.txt": "4af92e821010594bc40622d25e2fb954eaf1601877d6627314ea829b8923c703",
}
expected_workbooks = {
    "data/public/mmc5.xlsx": "79e89f8b76743c586ddab92390d9f7afc50a773520d2d4ac5098686730613d11",
    "data/public/MOESM7.xlsx": "428b4497e5f9568708507508c0c531555d1b69aa87debdd375c193880eb9f00d",
}
problems = []
for name, want in expected_ps.items():
    path = root / "data/public/protein_summary" / name
    if not path.exists():
        problems.append(f"missing {path}")
    else:
        got = hashlib.sha256(path.read_bytes()).hexdigest()
        if got != want:
            problems.append(f"SHA256 mismatch for {path}: got {got}, expected {want}")
for rel, want in expected_workbooks.items():
    path = root / rel
    if not path.exists():
        problems.append(f"missing {path}")
    else:
        got = hashlib.sha256(path.read_bytes()).hexdigest()
        if got != want:
            problems.append(f"SHA256 mismatch for {path}: got {got}, expected {want}")
expected_optional_obo = {
    "data/public/go/go-basic_2026-03-25.obo": "a77e356737dab39a4f620dce35fc4d6eb531c4b6153af6cacaaa322b49b804bd",
    "data/public/go/go-basic_princeton_2026-07-26.obo": "b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc",
}
for rel, want in expected_optional_obo.items():
    path = root / rel
    if path.exists():
        got = hashlib.sha256(path.read_bytes()).hexdigest()
        if got != want:
            problems.append(f"SHA256 mismatch for {path}: got {got}, expected {want}")
if problems:
    print("ERROR: external input verification failed; do not run analysis on invalid or error-page files:")
    for item in problems:
        print(" -", item)
    print("See README.md and DATA_ACQUISITION.md.")
    sys.exit(1)
print("External input SHA256 verification passed (3 ProteinSummary files, mmc5.xlsx and MOESM7.xlsx).")
PY

echo "-- 1. core counts and A01 (recomputed in this run)"
python3 scripts/reproduce_core.py

echo "-- 2. C286 reconstruction and C332 audit (recomputed in this run)"
python3 scripts/reconstruct_c332_c286.py

OBO1=data/public/go/go-basic_2026-03-25.obo
OBO2=data/public/go/go-basic_princeton_2026-07-26.obo
GO_RAN=0
if [ -f "$OBO1" ] && [ -f "$OBO2" ]; then
  echo "-- 3. GO version comparison (recomputed in this run)"
  python3 scripts/go_version_sensitivity.py "$OBO1" "$OBO2"
  GO_RAN=1
else
  echo "-- 3. GO version comparison NOT RUN: one or both OBO files are missing."
  echo "    Any existing results/GO_VERSION_SENSITIVITY.tsv is a precomputed table"
  echo "    and is not re-derived by this run. See DATA_ACQUISITION.md."
fi
export GO_RAN

echo "-- 4. core assertions against the results generated above"
python3 - <<'PY'
import json
import os

import pandas as pd

counts = pd.read_csv("results/core_counts.tsv", sep="\t")
c = dict(zip(counts["quantity"], counts["value"]))
expected = {
    "identified_accessions": 2207, "unique_GN_strings": 2202,
    "identity_groups_reconstructed": 2200, "mapped_accessions": 1919,
    "unique_mapped_genes": 1917, "quantified": 2172, "eligible": 2076,
    "strict": 1989, "complete_case": 2007, "C337": 337, "C337_up": 182,
    "C337_down": 155, "C332": 332, "C286": 286,
    "crosswalk_missing_5": 5, "namespace_join_46": 46,
}
for key, value in expected.items():
    assert int(c[key]) == value, (key, c[key], value)

a01 = pd.read_csv("results/a01_recomputed.tsv", sep="\t")
ref = pd.read_csv("data/frozen/Table_S1_primary_enrichment_A01.tsv", sep="\t")
label_to_key = {
    "Proteostasis and protein quality control": "proteostasis_quality_control",
    "Cofactor, heme, iron and respiration": "cofactor_heme_iron_respiration",
    "Envelope, transport and secretion": "envelope_transport_secretion",
    "Information flow": "information_flow",
    "Central and secondary metabolism": "central_and_secondary_metabolism",
    "Other annotated": "other_annotated",
    "Unannotated": "unannotated",
}
ref["category"] = ref["category_label"].map(label_to_key)
assert ref["category"].notna().all() and len(ref) == 7
m = a01.merge(ref[["category", "cell_a_candidate_in_category",
                    "cell_b_candidate_outside",
                    "cell_c_background_non_candidate_in_category",
                    "cell_d_background_non_candidate_outside",
                    "OR_haldane", "ci_lo", "ci_hi", "p_two_sided",
                    "q_BH7"]], on="category", how="outer", indicator=True)
assert (m["_merge"] == "both").all(), m.loc[m["_merge"] != "both", "category"].tolist()
assert len(m) == 7
for col in ["a", "b", "c", "d"]:
    refcol = {"a": "cell_a_candidate_in_category",
              "b": "cell_b_candidate_outside",
              "c": "cell_c_background_non_candidate_in_category",
              "d": "cell_d_background_non_candidate_outside"}[col]
    assert (m[col].astype(int) == m[refcol].astype(int)).all(), (col, m[col].tolist(), m[refcol].tolist())
tol = 1e-9
max_diffs = {}
for col, refcol in [("OR", "OR_haldane"), ("CI_lo", "ci_lo"),
                    ("CI_hi", "ci_hi"), ("p", "p_two_sided"),
                    ("q", "q_BH7")]:
    diff = (m[col].astype(float) - m[refcol].astype(float)).abs()
    max_diffs[col] = float(diff.max())
    assert max_diffs[col] <= tol, (col, max_diffs[col], tol)
print("A01 all 7 categories checked against Table S1; max |difference| =",
      max_diffs, "tolerance =", tol)

with open("results/C332_C286_RECONSTRUCTION_SUMMARY.json") as handle:
    summary = json.load(handle)
assert summary["C286_reconstruction"]["exact"] is True
assert summary["n_C286_recon"] == 286 and summary["n_outside_C286_recon"] == 51
assert summary["mmc4_locus_agreement_46"] == 46

if os.environ.get("GO_RAN") == "1":
    go = pd.read_csv("results/GO_VERSION_SENSITIVITY.tsv", sep="\t")
    info = go[go.category == "information_flow"]
    assert len(info) == 2, len(info)
    for _, row in info.iterrows():
        assert int(row["a"]) == 21 and int(row["b"]) == 276
        assert int(row["c"]) == 164 and int(row["d"]) == 1340
        assert abs(row["OR"] - 0.6336424146820053) < 1e-9
        assert abs(row["p"] - 0.04701525267661477) < 1e-9
        assert abs(row["q"] - 0.3291067687363034) < 1e-9
    print("GO comparison was recomputed and checked in this run.")
else:
    print("GO comparison was not run; no GO result was re-derived or re-checked.")

print("Core assertions passed for the results generated in this run.")
PY

echo "Core analysis completed. Outputs are in results/."
echo "Optional: verify the retained Mantel-Haenszel estimates from the strata table with:"
echo "  python3 scripts/verify_mh_from_strata.py"
echo "Optional: regenerate the figures with: bash figures/run_figures.sh"
