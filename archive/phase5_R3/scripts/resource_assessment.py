#!/usr/bin/env python3
"""Actual CPU, wall-time, memory and storage use for the R3 pilot."""
from __future__ import annotations

import json
import os
import platform
import re
import subprocess
from pathlib import Path
from typing import Dict, List

import pandas as pd

from r3_common import write_tsv

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
OUT.mkdir(parents=True, exist_ok=True)


def parse_time_file(path: Path) -> Dict[str, object]:
    text = path.read_text(errors="replace")
    rec: Dict[str, object] = {}
    patterns = {
        "wall": r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\):\s*([0-9:.]+)",
        "user": r"User time \(seconds\):\s*([0-9.]+)",
        "system": r"System time \(seconds\):\s*([0-9.]+)",
        "rss_kb": r"Maximum resident set size \(kbytes\):\s*([0-9]+)",
    }
    for key, pat in patterns.items():
        m = re.search(pat, text)
        if m:
            rec[key] = m.group(1)
    return rec


def wall_to_seconds(value: str) -> float:
    parts = str(value).split(":")
    if len(parts) == 3:
        h, m, s = parts
        return int(h) * 3600 + int(m) * 60 + float(s)
    if len(parts) == 2:
        m, s = parts
        return int(m) * 60 + float(s)
    return float(value)


def directory_size(path: Path) -> int:
    total = 0
    for p in path.rglob("*"):
        if p.is_file():
            try:
                total += p.stat().st_size
            except OSError:
                pass
    return total


def main() -> None:
    rows: List[Dict[str, object]] = []
    audit_rows: List[Dict[str, object]] = []
    for p in sorted((ROOT / "results" / "audit").rglob("*_time.txt")):
        label = p.parent.name
        kind = p.parent.parent.name
        rec = parse_time_file(p)
        if not rec:
            continue
        audit_rows.append({
            "kind": kind,
            "label": label,
            "wall_s": wall_to_seconds(rec["wall"]),
            "user_s": float(rec["user"]),
            "system_s": float(rec["system"]),
            "peak_rss_mb": int(rec["rss_kb"]) / 1024.0,
        })
    audit = pd.DataFrame(audit_rows)
    for kind, g in audit.groupby("kind"):
        rows.append({
            "stage": f"proteo_audit_{kind}",
            "n_runs": len(g),
            "wall_s_total": float(g["wall_s"].sum()),
            "wall_s_mean": float(g["wall_s"].mean()),
            "wall_s_max": float(g["wall_s"].max()),
            "user_s_total": float(g["user_s"].sum()),
            "system_s_total": float(g["system_s"].sum()),
            "peak_rss_mb_max": float(g["peak_rss_mb"].max()),
            "note": f"{kind} commands, sequential",
        })

    pipeline = [
        ("build_units", "logs/time_build_units.txt", "unit tables from MaxQuant matrices"),
        ("build_specs", "logs/time_build_specs.txt", "24 specification directories"),
        ("known_truth", "logs/time_known_truth.txt", "PXD003881 candidate grid"),
        ("compare_tools", "logs/time_compare_tools.txt", "tool comparison and reconstruction"),
        ("compute_stability", "logs/time_compute_stability.txt", "q-status stability and member attribution"),
        ("summarize_stability", "logs/time_summarize_stability.txt", "stable-term matrix"),
        ("identity_metrics", "logs/time_identity_metrics.txt", "identity namespace metrics"),
    ]
    for name, rel, note in pipeline:
        rec = parse_time_file(ROOT / rel)
        if not rec:
            continue
        rows.append({
            "stage": name,
            "n_runs": 1,
            "wall_s_total": wall_to_seconds(rec["wall"]),
            "wall_s_mean": wall_to_seconds(rec["wall"]),
            "wall_s_max": wall_to_seconds(rec["wall"]),
            "user_s_total": float(rec["user"]),
            "system_s_total": float(rec["system"]),
            "peak_rss_mb_max": int(rec["rss_kb"]) / 1024.0,
            "note": note,
        })

    cp = parse_time_file(ROOT / "logs" / "clusterprofiler_rerun.time.txt")
    if cp:
        rows.append({
            "stage": "clusterProfiler_enricher",
            "n_runs": 24,
            "wall_s_total": wall_to_seconds(cp["wall"]),
            "wall_s_mean": wall_to_seconds(cp["wall"]) / 24.0,
            "wall_s_max": wall_to_seconds(cp["wall"]),
            "user_s_total": float(cp["user"]),
            "system_s_total": float(cp["system"]),
            "peak_rss_mb_max": int(cp["rss_kb"]) / 1024.0,
            "note": "24 enricher calls in one R process; startup included",
        })

    out = pd.DataFrame(rows)
    write_tsv(out, OUT / "COMPUTATIONAL_RESOURCE_ASSESSMENT.tsv")

    size_rows: List[Dict[str, object]] = []
    for name, path in [
        ("inputs", ROOT / "inputs"),
        ("results", ROOT / "results"),
        ("scripts", ROOT / "scripts"),
        ("logs", ROOT / "logs"),
    ]:
        size_rows.append({
            "path": name,
            "bytes": directory_size(path),
            "mb": directory_size(path) / (1024.0 * 1024.0),
        })
    for sub in sorted((ROOT / "results").iterdir()):
        if sub.is_dir():
            size_rows.append({
                "path": f"results/{sub.name}",
                "bytes": directory_size(sub),
                "mb": directory_size(sub) / (1024.0 * 1024.0),
            })
    sizes = pd.DataFrame(size_rows)
    write_tsv(sizes, OUT / "COMPUTATIONAL_STORAGE.tsv")

    mem_kb = 0
    for line in Path("/proc/meminfo").read_text().splitlines():
        if line.startswith("MemTotal:"):
            mem_kb = int(line.split()[1])
            break
    try:
        nproc_available = int(subprocess.check_output(["nproc"], text=True).strip())
    except Exception:
        nproc_available = os.cpu_count()
    summary = {
        "cpu_logical_host": os.cpu_count(),
        "nproc_available": nproc_available,
        "memory_total_gib": mem_kb / (1024.0 * 1024.0),
        "platform": platform.platform(),
        "python": platform.python_version(),
        "pandas": pd.__version__,
        "numpy": __import__("numpy").__version__,
        "scipy": __import__("scipy").__version__,
        "r_version": "4.3.3",
        "clusterprofiler_version": "4.8.1",
        "proteo_audit_version": "0.1.1",
        "total_measured_wall_s": float(out["wall_s_total"].sum()),
        "max_peak_rss_mb": float(out["peak_rss_mb_max"].max()),
        "storage_mb": float(sizes.loc[sizes["path"] == "results", "mb"].iloc[0]),
        "note": "Wall times are sequential /usr/bin/time -v measurements; no cluster, GPU, sbatch or nohup.",
    }
    (OUT / "RESOURCE_SUMMARY.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )
    print(out.to_string(index=False))
    print("\nstorage:")
    print(sizes.to_string(index=False))
    print("\nsummary:")
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
