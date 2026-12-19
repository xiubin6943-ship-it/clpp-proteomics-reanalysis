#!/usr/bin/env bash
# Reproduce the core protein-identity, excluded-46 and enrichment results.
# No network access is required; all inputs are in ./inputs.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${PYTHON:-python3}"

mkdir -p "$HERE/results" "$HERE/logs"
export PYTHONPATH="$HERE/scripts"

for step in 01_parse_proteins 02_excluded46_audit 03_enrichment_rebuild; do
  echo "[run] ${step}"
  "$PY" "$HERE/scripts/${step}.py" > "$HERE/logs/${step}.log" 2>&1
done

echo "[verify] comparing outputs with OUTPUT_EXPECTED_SHA256.tsv"
"$PY" - "$HERE" <<'PY'
import csv, hashlib, sys
from pathlib import Path
here = Path(sys.argv[1])
bad = 0
with open(here / "OUTPUT_EXPECTED_SHA256.tsv", newline="") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        p = here / "results" / row["output_file"]
        if not p.exists():
            print(f"MISSING {row['output_file']}")
            bad += 1
            continue
        got = hashlib.sha256(p.read_bytes()).hexdigest()
        if got == row["sha256"]:
            print(f"OK      {row['output_file']}")
        else:
            print(f"DIFF    {row['output_file']} expected={row['sha256'][:12]} got={got[:12]}")
            bad += 1
sys.exit(1 if bad else 0)
PY

echo "[done] 14/14 outputs byte-identical to the frozen Phase 2 results."
