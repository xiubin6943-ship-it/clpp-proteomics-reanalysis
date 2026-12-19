#!/usr/bin/env python3
"""Identity-namespace metrics for the two usable datasets.

The metrics are computed from the actual unit tables used by the enrichment
grid, not from the raw MaxQuant files. Group-level counts collapse multiple
accession or gene units back to their source MaxQuant protein group, which is
the unit that was measured.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Set

import pandas as pd

from r3_common import write_tsv

ROOT = Path(__file__).resolve().parents[1]
UNITS = ROOT / "results" / "units"
AUDIT_ID = ROOT / "results" / "audit" / "identity"
OUT = ROOT / "results" / "identity"
OUT.mkdir(parents=True, exist_ok=True)


def split_set(value: object) -> Set[str]:
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return set()
    return {x.strip() for x in str(value).split(";") if x.strip()}


def metrics(dataset: str, unit: str) -> Dict[str, object]:
    df = pd.read_csv(UNITS / f"{dataset}_{unit}.tsv", sep="\t",
                     dtype={"unit_id": str, "source_group_id": str},
                     low_memory=False)
    df["unit_id"] = df["unit_id"].astype(str)
    df["source_group_id"] = df["source_group_id"].astype(str)
    for c in ["accessions", "gene_symbols", "annotation_gene", "annotation_accessions"]:
        if c not in df.columns:
            df[c] = ""
    n_units = len(df)
    groups = df["source_group_id"].nunique()
    acc_by_group: Dict[str, Set[str]] = {}
    gene_by_group: Dict[str, Set[str]] = {}
    units_by_group: Dict[str, Set[str]] = {}
    for _, r in df.iterrows():
        g = r["source_group_id"]
        acc_by_group.setdefault(g, set()).update(split_set(r["accessions"]))
        gene_by_group.setdefault(g, set()).update(split_set(r["gene_symbols"]))
        units_by_group.setdefault(g, set()).add(r["unit_id"])

    unit_gene_sets = [split_set(v) for v in df["gene_symbols"]]
    symbol_units: Dict[str, Set[str]] = {}
    for uid, genes in zip(df["unit_id"], unit_gene_sets):
        for gene in genes:
            symbol_units.setdefault(gene, set()).add(uid)
    shared_symbols = {s for s, u in symbol_units.items() if len(u) > 1}
    shared_rows = sum(1 for genes in unit_gene_sets if genes & shared_symbols)
    missing_gene = int(
        ((df["annotation_gene"].fillna("").astype(str).str.strip() == "")
         | df["unit_id"].str.startswith("GENE_MISSING_")).sum()
    )
    collisions_path = UNITS / "UNIT_COLLISIONS.tsv"
    collisions = 0
    if collisions_path.exists():
        c = pd.read_csv(collisions_path, sep="\t", dtype=str)
        collisions = int(((c["dataset"] == dataset) & (c["unit_type"] == unit)).sum())

    max_acc_group = max((len(v) for v in acc_by_group.values()), default=0)
    max_gene_group = max((len(v) for v in gene_by_group.values()), default=0)
    max_units_group = max((len(v) for v in units_by_group.values()), default=0)
    return {
        "dataset": dataset,
        "unit_type": unit,
        "n_units": n_units,
        "n_unique_source_groups": groups,
        "n_accessions_total": int(pd.to_numeric(df["n_accessions"], errors="coerce").fillna(0).sum()),
        "n_unique_accessions": len(set().union(*acc_by_group.values())) if acc_by_group else 0,
        "n_units_with_multiple_accessions": int(
            (pd.to_numeric(df["n_accessions"], errors="coerce").fillna(0) > 1).sum()
        ),
        "n_groups_with_multiple_accessions": int(
            sum(1 for v in acc_by_group.values() if len(v) > 1)
        ),
        "max_accessions_per_group": max_acc_group,
        "n_unique_gene_symbols": len(set().union(*gene_by_group.values())) if gene_by_group else 0,
        "n_units_with_multiple_gene_symbols": int(
            (pd.to_numeric(df["n_gene_symbols"], errors="coerce").fillna(0) > 1).sum()
        ),
        "n_groups_with_multiple_gene_symbols": int(
            sum(1 for v in gene_by_group.values() if len(v) > 1)
        ),
        "max_gene_symbols_per_group": max_gene_group,
        "n_groups_with_multiple_units": int(
            sum(1 for v in units_by_group.values() if len(v) > 1)
        ),
        "max_units_per_group": max_units_group,
        "n_shared_gene_symbols": len(shared_symbols),
        "n_rows_with_shared_gene_symbol": shared_rows,
        "shared_gene_symbols": ";".join(sorted(shared_symbols)),
        "n_missing_gene_symbol_rows": missing_gene,
        "n_duplicate_protein_id_rows": n_units - int(df["unit_id"].nunique()),
        "n_gene_collisions": collisions,
        "n_mixed_species_units": int((df["truth_species"] == "MIXED").sum())
        if "truth_species" in df.columns else 0,
        "n_unknown_species_units": int((df["truth_species"] == "UNKNOWN").sum())
        if "truth_species" in df.columns else 0,
        "n_ec_units": int((df["truth_species"] == "EC").sum())
        if "truth_species" in df.columns else 0,
        "n_hs_units": int((df["truth_species"] == "HS").sum())
        if "truth_species" in df.columns else 0,
    }


def expansion(dataset: str, unit: str) -> pd.DataFrame:
    df = pd.read_csv(UNITS / f"{dataset}_{unit}.tsv", sep="\t",
                     dtype={"unit_id": str, "source_group_id": str},
                     low_memory=False)
    recs: List[Dict[str, object]] = []
    for g, sub in df.groupby("source_group_id", sort=False):
        acc = set().union(*(split_set(v) for v in sub["accessions"]))
        genes = set().union(*(split_set(v) for v in sub["gene_symbols"]))
        if len(sub) > 1 or len(acc) > 1 or len(genes) > 1:
            recs.append({
                "dataset": dataset,
                "unit_type": unit,
                "source_group_id": str(g),
                "n_units": len(sub),
                "n_unique_accessions": len(acc),
                "n_unique_gene_symbols": len(genes),
                "unit_ids": ";".join(sub["unit_id"].astype(str)),
                "accessions": ";".join(sorted(acc)),
                "gene_symbols": ";".join(sorted(genes)),
            })
    out = pd.DataFrame(recs)
    if len(out):
        out = out.sort_values(
            ["n_unique_accessions", "n_units", "n_unique_gene_symbols", "source_group_id"],
            ascending=[False, False, False, True],
        )
    return out


def main() -> None:
    rows: List[Dict[str, object]] = []
    exp_rows: List[pd.DataFrame] = []
    for dataset in ["PXD052252", "PXD003881"]:
        for unit in ["PG", "ACC", "GENE"]:
            rows.append(metrics(dataset, unit))
            e = expansion(dataset, unit)
            if len(e):
                exp_rows.append(e)
    out = pd.DataFrame(rows)
    write_tsv(out, OUT / "IDENTITY_METRICS.tsv")
    if exp_rows:
        write_tsv(pd.concat(exp_rows, ignore_index=True), OUT / "IDENTITY_GROUP_EXPANSION.tsv")

    issue_rows: List[Dict[str, object]] = []
    for dataset in ["PXD052252", "PXD003881"]:
        for unit in ["PG", "ACC", "GENE"]:
            p = AUDIT_ID / f"{dataset}_{unit}" / "identity_summary.json"
            s = json.loads(p.read_text())
            for issue, count in sorted(s.get("issue_counts", {}).items()):
                issue_rows.append({
                    "dataset": dataset,
                    "unit_type": unit,
                    "issue": issue,
                    "count": count,
                    "count_unit": "rows",
                    "note": {
                        "multi_accession_group": "unit rows belonging to a group with >1 accession",
                        "shared_gene_symbol": "unit rows sharing a gene symbol with another row",
                        "missing_gene_symbol": "unit rows without a gene symbol",
                    }.get(issue, ""),
                })
            issue_rows.extend([
                {"dataset": dataset, "unit_type": unit, "issue": "multi_accession_groups",
                 "count": s.get("multi_accession_groups", 0), "count_unit": "groups",
                 "note": "source groups with more than one accession"},
                {"dataset": dataset, "unit_type": unit, "issue": "duplicate_protein_id_rows",
                 "count": s.get("duplicate_protein_id_rows", 0), "count_unit": "rows",
                 "note": "rows with a duplicated unit ID"},
                {"dataset": dataset, "unit_type": unit, "issue": "unique_accessions",
                 "count": s.get("unique_accessions", 0), "count_unit": "accessions",
                 "note": "distinct accessions represented"},
                {"dataset": dataset, "unit_type": unit, "issue": "unique_gene_symbols",
                 "count": s.get("unique_gene_symbols", 0), "count_unit": "symbols",
                 "note": "distinct gene symbols represented"},
            ])
    write_tsv(pd.DataFrame(issue_rows), OUT / "IDENTITY_ISSUE_SUMMARY.tsv")
    print(out.to_string(index=False))
    print("\nissue summary rows:", len(issue_rows))


if __name__ == "__main__":
    main()
