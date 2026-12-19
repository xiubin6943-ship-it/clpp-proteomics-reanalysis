#!/usr/bin/env python3
"""Compare six reference tables with the repository input checksums."""
from __future__ import annotations

import csv
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = ROOT.parent / "INPUT_MANIFEST.tsv"
FROZEN = ROOT.parent / "data" / "frozen"

REFERENCE_TABLES = [
    "Table_S1_primary_enrichment_A01.tsv",
    "Table_S2_identity_level_sensitivity.tsv",
    "Table_S4_envelope_signed_vs_absolute.tsv",
    "Table_S4b_candidate_effect_dependence.tsv",
    "Table_S4c_constant_sensitivity.tsv",
    "Table_S8_excluded_46_member_audit.tsv",
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    with MANIFEST.open(encoding="utf-8", newline="") as stream:
        hashes = {row["local_path"]: row["sha256"]
                  for row in csv.DictReader(stream, delimiter="\t")}
    problems = []
    for name in REFERENCE_TABLES:
        frozen = FROZEN / name
        expected = hashes.get(f"data/frozen/{name}")
        if not frozen.is_file():
            problems.append(f"Missing reference table: {name}")
        elif sha256(frozen) != expected:
            problems.append(f"Checksum mismatch: {name}")
    if problems:
        print("Reference-table verification FAILED:")
        for problem in problems:
            print(" -", problem)
        return 1
    print(f"Reference-table verification PASSED: {len(REFERENCE_TABLES)} tables "
          "match INPUT_MANIFEST.tsv.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
