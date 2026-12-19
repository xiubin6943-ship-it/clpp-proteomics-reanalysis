#!/usr/bin/env python3
"""Shared deterministic helpers for the R3 pilot.

No function here computes enrichment. The module only prepares identity units,
annotation maps and differential-analysis tables that are frozen by the R3
plan before any enrichment is run.
"""
from __future__ import annotations

import gzip
import hashlib
import math
import re
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd
from scipy import stats


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def normalize_accession(value: object) -> str:
    value = "" if value is None or (isinstance(value, float) and np.isnan(value)) else str(value)
    value = value.strip()
    parts = value.split("|")
    if len(parts) >= 3 and parts[0] in {"sp", "tr"}:
        return parts[1].strip()
    return value


def parse_ids(value: object) -> List[str]:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return []
    out: List[str] = []
    seen: Set[str] = set()
    for token in str(value).split(";"):
        acc = normalize_accession(token)
        if acc and acc not in seen:
            seen.add(acc)
            out.append(acc)
    return out


def parse_gn(value: object) -> List[str]:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return []
    out: List[str] = []
    seen: Set[str] = set()
    for token in re.findall(r"GN=([^\s;]+)", str(value)):
        token = token.strip()
        if token and token not in seen:
            seen.add(token)
            out.append(token)
    return out


def parse_headers(value: object) -> List[str]:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return []
    return [h.strip() for h in str(value).split(";") if h.strip()]


def species_from_header(header: str) -> str:
    ec = "OS=Escherichia coli" in header
    hs = "OS=Homo sapiens" in header
    if ec and not hs:
        return "EC"
    if hs and not ec:
        return "HS"
    if ec and hs:
        return "MIXED"
    return "UNKNOWN"


def group_species(headers: Sequence[str]) -> str:
    labels = {species_from_header(h) for h in headers}
    labels.discard("UNKNOWN")
    if labels == {"EC"}:
        return "EC"
    if labels == {"HS"}:
        return "HS"
    if "EC" in labels and "HS" in labels:
        return "MIXED"
    return "UNKNOWN"


def bh_q(pvals: pd.Series) -> pd.Series:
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


def welch_row(a: np.ndarray, b: np.ndarray) -> Tuple[float, float, str]:
    """Welch t-test on finite log2 values; b minus a.

    Zero-variance cases follow the frozen R2 rule. A unit with fewer than two
    finite values in either group is not testable by Welch and receives NaN p.
    """
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    if len(a) == 0 or len(b) == 0:
        return float("nan"), float("nan"), "no_valid_values"
    mean_a = float(np.mean(a))
    mean_b = float(np.mean(b))
    log2fc = mean_b - mean_a
    if len(a) < 2 or len(b) < 2:
        return log2fc, float("nan"), "insufficient_replicates"
    var_a = float(np.var(a, ddof=1))
    var_b = float(np.var(b, ddof=1))
    if var_a == 0.0 and var_b == 0.0:
        if mean_a == mean_b:
            return 0.0, 1.0, "zero_variance_equal"
        return log2fc, 0.0, "zero_variance_different"
    t, p = stats.ttest_ind(a, b, equal_var=False, nan_policy="omit")
    return float(log2fc), float(p), "ok"


def top_fraction_ids(
    df: pd.DataFrame,
    id_col: str,
    effect_col: str,
    q_col: str,
    eligible_col: str,
    testable_col: str,
    fraction: float = 0.10,
) -> Set[str]:
    """Top fraction by absolute effect among testable eligible units.

    Ties are broken by lower q then lexicographic ID. The count is ceil(n * f),
    fixed before looking at results.
    """
    d = df[(df[eligible_col] == 1) & (df[testable_col] == 1)].copy()
    d = d[d[effect_col].notna()]
    if d.empty:
        return set()
    n = int(math.ceil(fraction * len(d)))
    n = max(1, min(n, len(d)))
    d["_abs"] = d[effect_col].abs()
    d = d.sort_values(["_abs", q_col, id_col], ascending=[False, True, True])
    return set(d.head(n)[id_col].astype(str))


def candidate_columns(
    df: pd.DataFrame,
    id_col: str,
    effect_col: str,
    q_col: str,
    eligible_col: str,
    testable_col: str,
) -> pd.DataFrame:
    """Add the three frozen candidate labels used by the pilot."""
    out = df.copy()
    out["candidate_label"] = (
        (out[eligible_col] == 1)
        & (out[q_col] < 0.05)
        & (out[effect_col].abs() >= 1.0)
    ).astype(int)
    out["candidate_q"] = (
        (out[eligible_col] == 1) & (out[q_col] < 0.05)
    ).astype(int)
    top_ids = top_fraction_ids(
        out, id_col, effect_col, q_col, eligible_col, testable_col, 0.10
    )
    out["candidate_top10"] = out[id_col].astype(str).isin(top_ids).astype(int)
    return out


def compute_stats(
    df: pd.DataFrame,
    id_col: str,
    sample_a: Sequence[str],
    sample_b: Sequence[str],
) -> pd.DataFrame:
    rows = []
    for _, r in df.iterrows():
        a = pd.to_numeric(r[list(sample_a)], errors="coerce").to_numpy(dtype=float)
        b = pd.to_numeric(r[list(sample_b)], errors="coerce").to_numpy(dtype=float)
        n_a = int(np.isfinite(a).sum())
        n_b = int(np.isfinite(b).sum())
        log2fc, p, status = welch_row(a, b)
        rows.append({
            id_col: r[id_col],
            "n_valid_a": n_a,
            "n_valid_b": n_b,
            "mean_log2_a": float(np.nanmean(a)) if n_a else np.nan,
            "mean_log2_b": float(np.nanmean(b)) if n_b else np.nan,
            "log2FC": log2fc,
            "p_value": p,
            "test_status": status,
        })
    out = pd.DataFrame(rows)
    out["q_value"] = bh_q(out["p_value"])
    return out


def add_eligibility(
    stats_df: pd.DataFrame,
    id_col: str,
    eligibility: str,
    n_replicates_a: int,
    n_replicates_b: int,
) -> pd.DataFrame:
    out = stats_df.copy()
    if eligibility == "E_any":
        out["eligible"] = ((out["n_valid_a"] >= 1) & (out["n_valid_b"] >= 1)).astype(int)
    elif eligibility == "E_two":
        out["eligible"] = ((out["n_valid_a"] >= 2) & (out["n_valid_b"] >= 2)).astype(int)
    elif eligibility == "E_complete":
        out["eligible"] = (
            (out["n_valid_a"] == n_replicates_a)
            & (out["n_valid_b"] == n_replicates_b)
        ).astype(int)
    else:
        raise ValueError(f"unknown eligibility: {eligibility}")
    out["testable"] = ((out["n_valid_a"] >= 2) & (out["n_valid_b"] >= 2)).astype(int)
    out["candidate_label"] = 0
    out["candidate_q"] = 0
    out["candidate_top10"] = 0
    # Candidate labels are computed on the eligible/testable subset below.
    d = out[out["eligible"] == 1].copy()
    d = candidate_columns(
        d, id_col, "log2FC", "q_value", "eligible", "testable"
    )
    for col in ["candidate_label", "candidate_q", "candidate_top10"]:
        out[col] = out[id_col].map(d.set_index(id_col)[col]).fillna(0).astype(int)
    return out


def read_obo_bp(path: Path) -> Dict[str, str]:
    """Return GO BP ID -> term name from a go-basic OBO file."""
    terms: Dict[str, str] = {}
    cur: Optional[Dict[str, str]] = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("["):
                if cur and cur.get("namespace") == "biological_process" and "id" in cur:
                    terms[cur["id"]] = cur.get("name", "")
                cur = {} if line == "[Term]" else None
            elif cur is not None and line.startswith("id: "):
                cur["id"] = line[4:].strip()
            elif cur is not None and line.startswith("name: "):
                cur["name"] = line[6:].strip()
            elif cur is not None and line.startswith("namespace: "):
                cur["namespace"] = line[11:].strip()
    if cur and cur.get("namespace") == "biological_process" and "id" in cur:
        terms[cur["id"]] = cur.get("name", "")
    return terms


def read_uniprot_go(path: Path) -> Tuple[Dict[str, Set[str]], Dict[str, Set[str]], Dict[str, str]]:
    """Return entry->GO, primary_gene->GO, entry->primary_gene."""
    uni = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    uni = uni.drop_duplicates("Entry")
    entry_go: Dict[str, Set[str]] = {}
    gene_go: Dict[str, Set[str]] = {}
    entry_gene: Dict[str, str] = {}
    for _, r in uni.iterrows():
        entry = str(r["Entry"]).strip()
        if not entry:
            continue
        tokens = str(r["Gene Names"]).split()
        gene = tokens[0] if tokens else ""
        entry_gene[entry] = gene
        go = {g.strip() for g in str(r["Gene Ontology IDs"]).split(";") if g.strip()}
        entry_go[entry] = go
        if gene:
            gene_go.setdefault(gene, set()).update(go)
    return entry_go, gene_go, entry_gene


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)
