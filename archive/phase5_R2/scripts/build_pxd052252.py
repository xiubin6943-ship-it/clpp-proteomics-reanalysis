#!/usr/bin/env python3
"""Build the frozen PXD052252 audit tables.

This script performs only the pre-specified differential analysis. It does not
read or compute any enrichment result. Inputs and outputs are text; no data are
modified in place.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
EXT = ROOT / "inputs" / "external"
OUT = ROOT / "results"
OUT.mkdir(parents=True, exist_ok=True)

PROTEIN_GROUPS = EXT / "PXD052252_proteinGroups.txt"
UNIPROT_GO = EXT / "uniprot_ecoli_go.tsv"
OBO = EXT / "go-basic.obo.gz"

SAMPLES = {
    "WT": ["LFQ intensity_WT_1", "LFQ intensity_WT_2", "LFQ intensity_WT_3"],
    "mnmA": ["LFQ intensity_?mnmA_1", "LFQ intensity_?mnmA_2", "LFQ intensity_?mnmA_3"],
    "tusA": ["LFQ intensity_?tusA_1", "LFQ intensity_?tusA_2", "LFQ intensity_?tusA_3"],
    "tusA_dipyr": [
        "LFQ intensity_?tusA with dipyr_1",
        "LFQ intensity_?tusA with dipyr_2",
        "LFQ intensity_?tusA with dipyr_3",
    ],
}
CONTRASTS = {
    "primary": ("WT", "mnmA"),
    "secondary": ("WT", "tusA"),
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_obo(path: Path) -> dict[str, dict[str, str]]:
    terms: dict[str, dict[str, str]] = {}
    cur: dict[str, str] | None = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("["):
                if cur and "id" in cur:
                    terms[cur["id"]] = cur
                cur = {} if line == "[Term]" else None
            elif cur is not None and line.startswith("id: "):
                cur["id"] = line[4:].strip()
            elif cur is not None and line.startswith("name: "):
                cur["name"] = line[6:].strip()
            elif cur is not None and line.startswith("namespace: "):
                cur["namespace"] = line[11:].strip()
    if cur and "id" in cur:
        terms[cur["id"]] = cur
    return terms


def bh(pvals: pd.Series) -> pd.Series:
    q = pd.Series(np.nan, index=pvals.index, dtype=float)
    valid = pvals.notna()
    p = pvals[valid].astype(float)
    if p.empty:
        return q
    order = np.argsort(p.values)
    ranked = p.iloc[order]
    m = len(ranked)
    adj = ranked.values * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.minimum(adj, 1.0)
    tmp = pd.Series(adj, index=ranked.index)
    q.loc[tmp.index] = tmp
    return q


def parse_ids(value: object) -> list[str]:
    if pd.isna(value):
        return []
    return [normalize_accession(x) for x in str(value).split(";") if x.strip()]


def parse_gn(value: object) -> list[str]:
    if pd.isna(value):
        return []
    return re.findall(r"GN=([^\s;]+)", str(value))


def normalize_accession(value: str) -> str:
    """Convert sp|P00350|6PGD_ECOLI to P00350; leave other IDs unchanged."""
    value = value.strip()
    parts = value.split("|")
    if len(parts) >= 3 and parts[0] in {"sp", "tr"}:
        return parts[1]
    return value


def welch_row(a: np.ndarray, b: np.ndarray) -> tuple[float, float, str]:
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    if len(a) < 2 or len(b) < 2:
        return np.nan, np.nan, "insufficient_replicates"
    if np.nanvar(a, ddof=1) == 0 and np.nanvar(b, ddof=1) == 0:
        if np.nanmean(a) == np.nanmean(b):
            return 0.0, 1.0, "zero_variance_equal"
        return float(np.nanmean(b) - np.nanmean(a)), 0.0, "zero_variance_different"
    t, p = stats.ttest_ind(a, b, equal_var=False, nan_policy="omit")
    return float(np.nanmean(b) - np.nanmean(a)), float(p), "ok"


def main() -> None:
    for p in [PROTEIN_GROUPS, UNIPROT_GO, OBO]:
        if not p.exists():
            raise SystemExit(f"missing input: {p}")

    df = pd.read_csv(PROTEIN_GROUPS, sep="\t", low_memory=False)
    required = {
        "Protein IDs", "Majority protein IDs", "Fasta headers",
        "Reverse", "Potential contaminant", "Only identified by site",
    } | {c for cols in SAMPLES.values() for c in cols}
    missing = required - set(df.columns)
    if missing:
        raise SystemExit(f"missing columns: {sorted(missing)}")

    flag = (
        df["Reverse"].astype(str).str.contains(r"\+", regex=True)
        | df["Potential contaminant"].astype(str).str.contains(r"\+", regex=True)
        | df["Only identified by site"].astype(str).str.contains(r"\+", regex=True)
    )
    df = df.loc[~flag].copy().reset_index(drop=True)
    df.insert(0, "group_id", [f"pg{i:04d}" for i in range(1, len(df) + 1)])

    # UniProt reference: gene names and GO IDs.
    uni = pd.read_csv(UNIPROT_GO, sep="\t", dtype=str).fillna("")
    uni["Entry"] = uni["Entry"].str.strip()
    uni = uni.drop_duplicates("Entry")
    uni_gene: dict[str, str] = {}
    uni_locus: dict[str, str] = {}
    uni_go: dict[str, list[str]] = {}
    for _, r in uni.iterrows():
        entry = r["Entry"]
        tokens = str(r["Gene Names"]).split()
        uni_gene[entry] = tokens[0] if tokens else ""
        loci = [t for t in tokens if re.fullmatch(r"b\d{4}", t)]
        if not loci:
            loci = [t for t in tokens if re.fullmatch(r"JW\d{4}", t)]
        uni_locus[entry] = loci[0] if loci else ""
        uni_go[entry] = [g.strip() for g in str(r["Gene Ontology IDs"]).split(";") if g.strip()]

    obo = read_obo(OBO)
    bp = {k: v for k, v in obo.items() if v.get("namespace") == "biological_process"}
    bp_names = {k: v.get("name", "") for k, v in bp.items()}

    # Long identity table and group metadata.
    long_rows = []
    group_meta = []
    for _, r in df.iterrows():
        gid = r["group_id"]
        pids = parse_ids(r["Protein IDs"])
        mids = parse_ids(r["Majority protein IDs"])
        first_acc = (mids or pids or [""])[0]
        gns = parse_gn(r["Fasta headers"])
        gene_symbol = gns[0] if gns else ""
        locus_tags = [uni_locus.get(a, "") for a in pids]
        locus_tags = [x for x in locus_tags if x]
        group_meta.append({
            "group_id": gid,
            "protein_ids": ";".join(pids),
            "majority_protein_ids": ";".join(mids),
            "first_accession": first_acc,
            "n_accessions": len(pids),
            "n_majority_accessions": len(mids),
            "gene_symbol": gene_symbol,
            "n_gene_symbols": len(set(gns)),
            "locus_tags": ";".join(sorted(set(locus_tags))),
            "n_locus_tags": len(set(locus_tags)),
            "uniprot_primary_gene": uni_gene.get(first_acc, ""),
            "fasta_headers": "" if pd.isna(r["Fasta headers"]) else str(r["Fasta headers"]),
            "protein_ids_multi": int(len(pids) > 1),
        })
        seen = set()
        for acc in pids:
            if acc in seen:
                continue
            seen.add(acc)
            long_rows.append({
                "group_id": gid,
                "protein_id": gid,
                "accession": acc,
                "gene_symbol": gene_symbol,
                "locus_tag": uni_locus.get(acc, ""),
                "uniprot_primary_gene": uni_gene.get(acc, ""),
                "reference_gene_first": uni_gene.get(first_acc, "") if acc == first_acc else gene_symbol,
                "is_first_accession": int(acc == first_acc),
                "n_accessions_in_group": len(pids),
            })
    meta = pd.DataFrame(group_meta)
    long = pd.DataFrame(long_rows)
    long.to_csv(OUT / "EXTERNAL_IDENTITY_ALL_FILTERED.tsv", sep="\t", index=False)

    # Quantitative matrix.
    for group, cols in SAMPLES.items():
        for c in cols:
            df[c] = pd.to_numeric(df[c], errors="coerce")
            df.loc[df[c] <= 0, c] = np.nan
            df[c] = np.log2(df[c])

    results = []
    for cid, (ga, gb) in CONTRASTS.items():
        a_cols, b_cols = SAMPLES[ga], SAMPLES[gb]
        rows = []
        for _, r in df.iterrows():
            a = r[a_cols].to_numpy(dtype=float)
            b = r[b_cols].to_numpy(dtype=float)
            n_a = int(np.isfinite(a).sum())
            n_b = int(np.isfinite(b).sum())
            log2fc, p, status = welch_row(a, b)
            rows.append({
                "group_id": r["group_id"],
                "n_valid_a": n_a,
                "n_valid_b": n_b,
                "in_B_quant": int(n_a >= 1 and n_b >= 1),
                "in_B_test": int(n_a >= 2 and n_b >= 2),
                "in_B_cc": int(n_a == 3 and n_b == 3),
                "mean_log2_a": float(np.nanmean(a)) if n_a else np.nan,
                "mean_log2_b": float(np.nanmean(b)) if n_b else np.nan,
                "log2FC": log2fc,
                "p_value": p,
                "test_status": status,
            })
        d = pd.DataFrame(rows)
        d["q_value"] = bh(d["p_value"])
        d["candidate"] = (
            (d["q_value"] < 0.05) & (d["log2FC"].abs() >= 1.0)
        ).astype(int)
        d["abs_log2FC"] = d["log2FC"].abs()
        d["contrast"] = cid
        out = meta.merge(d, on="group_id", how="left")
        out.to_csv(OUT / f"EXTERNAL_GROUPS_{cid}.tsv", sep="\t", index=False)
        results.append(out)

    # Primary candidate and background tables.
    prim = results[0]
    prim[["group_id", "gene_symbol", "n_accessions", "log2FC", "p_value", "q_value", "candidate"]].to_csv(
        OUT / "EXTERNAL_CANDIDATES_primary.tsv", sep="\t", index=False
    )
    sec = results[1]
    sec[["group_id", "gene_symbol", "n_accessions", "log2FC", "p_value", "q_value", "candidate"]].to_csv(
        OUT / "EXTERNAL_CANDIDATES_secondary.tsv", sep="\t", index=False
    )
    for cid, out in zip(CONTRASTS, results):
        out[["group_id", "in_B_quant", "in_B_test", "in_B_cc", "candidate"]].to_csv(
            OUT / f"EXTERNAL_BACKGROUNDS_{cid}.tsv", sep="\t", index=False
        )
    # Combined file is a convenience view only; per-contrast files are the
    # authoritative inputs because the membership flags differ by contrast.
    bg = prim[["group_id", "in_B_quant", "in_B_test", "in_B_cc", "candidate"]].rename(
        columns={"candidate": "candidate_primary"}
    )
    bg = bg.merge(
        sec[["group_id", "candidate"]].rename(columns={"candidate": "candidate_secondary"}),
        on="group_id", how="left",
    )
    bg.to_csv(OUT / "EXTERNAL_BACKGROUNDS.tsv", sep="\t", index=False)

    # Identity audit universe: groups with at least one valid value in each
    # group. All-missing rows (including three malformed numeric-only rows in
    # the deposited file) are not measured groups and are not audited as if
    # they were protein identities.
    measured_ids = set(bg.loc[bg["in_B_quant"] == 1, "group_id"])
    long_measured = long[long["group_id"].isin(measured_ids)].copy()
    long_measured.to_csv(OUT / "EXTERNAL_IDENTITY_LONG.tsv", sep="\t", index=False)
    meta_measured = meta[meta["group_id"].isin(measured_ids)].copy()

    # GO annotation tables.
    for rule in ["first", "union"]:
        rows = []
        for _, r in df.iterrows():
            gid = r["group_id"]
            pids = parse_ids(r["Protein IDs"])
            mids = parse_ids(r["Majority protein IDs"])
            first_acc = (mids or pids or [""])[0]
            use = [first_acc] if rule == "first" else sorted(set(pids + mids))
            go = set()
            for a in use:
                go.update(uni_go.get(a, []))
            go = sorted(g for g in go if g in bp_names)
            for g in go:
                rows.append({"group_id": gid, "go_id": g, "go_name": bp_names[g], "rule": rule})
        pd.DataFrame(rows).to_csv(OUT / f"EXTERNAL_GO_{rule}.tsv", sep="\t", index=False)

    pd.DataFrame(
        [{"go_id": k, "go_name": v} for k, v in sorted(bp_names.items())]
    ).to_csv(OUT / "EXTERNAL_GO_TERMS.tsv", sep="\t", index=False)

    # Frozen gate summary.
    summary = {
        "dataset": "PXD052252",
        "input_sha256": {p.name: sha256(p) for p in [PROTEIN_GROUPS, UNIPROT_GO, OBO]},
        "rows_after_filter": int(len(df)),
        "groups": int(meta["group_id"].nunique()),
        "measured_groups_B_quant_primary": int(len(meta_measured)),
        "accessions_measured": int(long_measured["accession"].nunique()),
        "protein_groups_multi_accession_measured": int(
            (meta_measured["n_accessions"] > 1).sum()
        ),
        "zero_valid_B_quant": int((prim["in_B_quant"] == 0).sum()),
        "contrasts": {},
        "gates": {},
    }
    for cid, out in zip(CONTRASTS, results):
        n_test = int(out["in_B_test"].sum())
        n_quant = int(out["in_B_quant"].sum())
        n_cc = int(out["in_B_cc"].sum())
        n_cand = int(out["candidate"].sum())
        summary["contrasts"][cid] = {
            "group_a": CONTRASTS[cid][0],
            "group_b": CONTRASTS[cid][1],
            "B_quant": n_quant,
            "B_test": n_test,
            "B_cc": n_cc,
            "candidates": n_cand,
            "candidates_positive": int(((out["candidate"] == 1) & (out["log2FC"] > 0)).sum()),
            "candidates_negative": int(((out["candidate"] == 1) & (out["log2FC"] < 0)).sum()),
            "test_status_counts": out["test_status"].value_counts().to_dict(),
        }
    for rule in ["first", "union"]:
        go = pd.read_csv(OUT / f"EXTERNAL_GO_{rule}.tsv", sep="\t")
        for cid, out in zip(CONTRASTS, results):
            test_ids = set(out.loc[out["in_B_test"] == 1, "group_id"])
            quant_ids = set(out.loc[out["in_B_quant"] == 1, "group_id"])
            for bname, ids in [("B_test", test_ids), ("B_quant", quant_ids)]:
                cov = len(set(go["group_id"]) & ids)
                summary["gates"][f"{cid}_{bname}_{rule}_coverage"] = (
                    cov / len(ids) if ids else 0.0
                )
    summary["gates"]["primary_B_test_ge_1000"] = bool(
        summary["contrasts"]["primary"]["B_test"] >= 1000
    )
    summary["gates"]["primary_candidates_ge_20"] = bool(
        summary["contrasts"]["primary"]["candidates"] >= 20
    )
    summary["gates"]["primary_annotation_coverage_ge_0.5"] = bool(
        max(
            summary["gates"][f"primary_B_test_{r}_coverage"]
            for r in ["first", "union"]
        ) >= 0.5
    )
    summary["status"] = (
        "ELIGIBLE" if all([
            summary["gates"]["primary_B_test_ge_1000"],
            summary["gates"]["primary_candidates_ge_20"],
            summary["gates"]["primary_annotation_coverage_ge_0.5"],
        ]) else "NO_GO"
    )
    (OUT / "EXTERNAL_CONTRASTS_SUMMARY.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )

    manifest = {}
    for p in sorted(OUT.glob("EXTERNAL_*")):
        manifest[p.name] = sha256(p)
    (OUT / "EXTERNAL_OUTPUT_SHA256.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
