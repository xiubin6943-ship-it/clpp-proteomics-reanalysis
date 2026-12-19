#!/usr/bin/env python3
"""Run proteo_audit identity, containment, enrichment and reference effects.

The tool is reused from phase5_R2 without modification. All commands are
sequential; no cluster submission and no background daemon.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Dict, List

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
AUDIT = ROOT / "results" / "audit"
AUDIT_INPUTS = AUDIT / "inputs"
UNITS = ROOT / "results" / "units"
SPECS = ROOT / "results" / "specs"
TOOL = Path("./phase5_R2/tool/proteo_audit.py")
PY = "python3"
TIMESTAMP = "2026-11-09T00:00:00Z"


def parse_time(path: Path) -> Dict[str, object]:
    out: Dict[str, object] = {}
    if not path.exists():
        return out
    for line in path.read_text(errors="replace").splitlines():
        m = re.match(r"\s*([^:]+):\s*(.+)$", line)
        if not m:
            continue
        key, val = m.group(1).strip(), m.group(2).strip()
        if key in {"Elapsed (wall clock) time (h:mm:ss or m:ss)", "User time (seconds)",
                   "System time (seconds)", "Maximum resident set size (kbytes)"}:
            out[key] = val
    return out


def run_cmd(cmd: List[str], outdir: Path, label: str) -> Dict[str, object]:
    outdir.mkdir(parents=True, exist_ok=True)
    timefile = outdir / f"{label}_time.txt"
    full = ["/usr/bin/time", "-v", "-o", str(timefile)] + cmd
    proc = subprocess.run(full, capture_output=True, text=True)
    (outdir / f"{label}.stdout.txt").write_text(proc.stdout)
    (outdir / f"{label}.stderr.txt").write_text(proc.stderr)
    rec = {
        "label": label,
        "returncode": int(proc.returncode),
        "command": " ".join(cmd),
        "time": parse_time(timefile),
    }
    if proc.returncode != 0:
        rec["error"] = (proc.stderr or proc.stdout)[-2000:]
    return rec


def build_identity_inputs() -> List[Path]:
    AUDIT_INPUTS.mkdir(parents=True, exist_ok=True)
    paths = []
    for dataset in ["PXD052252", "PXD003881"]:
        for unit in ["PG", "ACC", "GENE"]:
            p = UNITS / f"{dataset}_{unit}.tsv"
            df = pd.read_csv(p, sep="\t", dtype={"unit_id": str}, low_memory=False)
            idf = pd.DataFrame({
                "protein_id": df["unit_id"].astype(str),
                "group_id": df["source_group_id"].astype(str),
                "accession": df["first_accession"].fillna("").astype(str),
                "gene_symbol": df["annotation_gene"].fillna("").astype(str),
                "n_accessions": df["n_accessions"],
                "n_gene_symbols": df["n_gene_symbols"],
                "all_accessions": df["accessions"].fillna("").astype(str),
                "all_gene_symbols": df["gene_symbols"].fillna("").astype(str),
            })
            out = AUDIT_INPUTS / f"{dataset}_{unit}_identity.tsv"
            idf.to_csv(out, sep="\t", index=False)
            paths.append(out)
    return paths


def main() -> None:
    records: List[Dict[str, object]] = []
    identity_inputs = build_identity_inputs()
    for p in identity_inputs:
        dataset, unit = p.stem.replace("_identity", "").split("_", 1)
        outdir = AUDIT / "identity" / f"{dataset}_{unit}"
        cmd = [
            PY, str(TOOL), "identity",
            "--input", str(p),
            "--protein-id", "protein_id",
            "--group-id", "group_id",
            "--accession", "accession",
            "--gene-symbol", "gene_symbol",
            "--n-accessions", "n_accessions",
            "--outdir", str(outdir),
            "--timestamp", TIMESTAMP,
        ]
        records.append(run_cmd(cmd, outdir, "identity"))

    spec_dirs = sorted(p for p in SPECS.iterdir() if p.is_dir())
    for spec_dir in spec_dirs:
        spec_id = spec_dir.name
        # Containment uses the unrestricted candidate set. For B_annotated this
        # intentionally reports candidates that are absent from the annotated
        # background.
        outdir = AUDIT / "containment" / spec_id
        cmd = [
            PY, str(TOOL), "containment",
            "--candidates", str(spec_dir / "candidates_full.tsv"),
            "--background", str(spec_dir / "background.tsv"),
            "--candidate-id", "unit_id",
            "--background-id", "unit_id",
            "--outdir", str(outdir),
            "--timestamp", TIMESTAMP,
        ]
        records.append(run_cmd(cmd, outdir, "containment"))

    # Check the reference specification before enrichment.
    for contrast in ["primary", "secondary"]:
        spec_id = f"PXD052252__{contrast}__R0"
        summary_path = AUDIT / "containment" / spec_id / "containment_summary.json"
        if not summary_path.exists():
            raise SystemExit(f"missing R0 containment summary: {summary_path}")
        s = json.loads(summary_path.read_text())
        if s.get("missing_candidates", 0) != 0:
            raise SystemExit(
                f"R0 containment failed for {spec_id}: "
                f"{s.get('missing_candidates')} missing candidates"
            )

    for spec_dir in spec_dirs:
        spec_id = spec_dir.name
        outdir = AUDIT / "enrichment" / spec_id
        cmd = [
            PY, str(TOOL), "enrich",
            "--input", str(spec_dir / "terms.tsv"),
            "--protein-id", "unit_id",
            "--term", "go_id",
            "--term-name", "go_name",
            "--candidate", "candidate",
            "--status", str(spec_dir / "status.tsv"),
            "--status-id", "unit_id",
            "--status-candidate", "candidate",
            "--min-term-size", "5",
            "--min-candidate-term", "1",
            "--outdir", str(outdir),
            "--timestamp", TIMESTAMP,
        ]
        records.append(run_cmd(cmd, outdir, "enrichment"))

    # Effects endpoint is defined for the reference candidate definition only.
    for contrast in ["primary", "secondary"]:
        spec_dir = SPECS / f"PXD052252__{contrast}__R0"
        stats = pd.read_csv(spec_dir / "stats.tsv", sep="\t", dtype={"unit_id": str})
        eff = stats.loc[stats["eligible"] == 1, ["unit_id", "candidate_label", "log2FC"]].copy()
        eff_path = spec_dir / "effects_input.tsv"
        eff.to_csv(eff_path, sep="\t", index=False)
        outdir = AUDIT / "effects" / f"PXD052252__{contrast}__R0"
        cmd = [
            PY, str(TOOL), "effects",
            "--input", str(eff_path),
            "--protein-id", "unit_id",
            "--candidate", "candidate_label",
            "--effect", "log2FC",
            "--outdir", str(outdir),
            "--timestamp", TIMESTAMP,
        ]
        records.append(run_cmd(cmd, outdir, "effects"))

    (AUDIT / "RUNTIME_RECORDS.json").write_text(
        json.dumps(records, indent=2, sort_keys=True) + "\n"
    )
    failures = [r for r in records if r["returncode"] != 0]
    print(json.dumps({
        "commands": len(records),
        "failures": len(failures),
        "failure_labels": [r["label"] + ":" + r["command"].split(" ")[2] for r in failures],
    }, indent=2))
    if failures:
        for r in failures:
            print(r["label"], r.get("error", ""), file=sys.stderr)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
