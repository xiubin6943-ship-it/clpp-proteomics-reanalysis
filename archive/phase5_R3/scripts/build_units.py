#!/usr/bin/env python3
"""Build PG, ACC and GENE unit tables for the R3 pilot.

The script reads the two deposited MaxQuant protein-group matrices read-only.
It does not compute differential analysis or enrichment.
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

from r3_common import (
    group_species,
    normalize_accession,
    parse_gn,
    parse_headers,
    parse_ids,
    read_uniprot_go,
    sha256_file,
    species_from_header,
    write_tsv,
)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "units"
OUT.mkdir(parents=True, exist_ok=True)

PXD052252 = Path("./phase5_R2/inputs/external/PXD052252_proteinGroups.txt")
PXD003881 = ROOT / "inputs" / "ionstar_pxd003881" / "proteinGroups.txt"
UNIPROT_GO = Path("./phase5_R2/inputs/external/uniprot_ecoli_go.tsv")
OBO = Path("./phase5_R2/inputs/external/go-basic.obo.gz")
SDRF = ROOT / "inputs" / "PXD003881_community_annotated.sdrf.tsv"
PARAMS = ROOT / "inputs" / "ionstar_pxd003881" / "parameters.txt"

PXD052252_ORIGINAL = {
    "WT": ["LFQ intensity_WT_1", "LFQ intensity_WT_2", "LFQ intensity_WT_3"],
    "mnmA": ["LFQ intensity_?mnmA_1", "LFQ intensity_?mnmA_2", "LFQ intensity_?mnmA_3"],
    "tusA": ["LFQ intensity_?tusA_1", "LFQ intensity_?tusA_2", "LFQ intensity_?tusA_3"],
    "tusA_dipyr": [
        "LFQ intensity_?tusA with dipyr_1",
        "LFQ intensity_?tusA with dipyr_2",
        "LFQ intensity_?tusA with dipyr_3",
    ],
}
PXD052252_SAMPLES = {
    "WT": ["WT_1", "WT_2", "WT_3"],
    "mnmA": ["mnmA_1", "mnmA_2", "mnmA_3"],
    "tusA": ["tusA_1", "tusA_2", "tusA_3"],
    "tusA_dipyr": ["tusA_dipyr_1", "tusA_dipyr_2", "tusA_dipyr_3"],
}
PXD052252_MAP = {
    orig: short
    for group, orig_cols in PXD052252_ORIGINAL.items()
    for orig, short in zip(orig_cols, PXD052252_SAMPLES[group])
}


def log2_value(value: object) -> float:
    try:
        v = float(value)
    except (TypeError, ValueError):
        return float("nan")
    if not np.isfinite(v) or v <= 0:
        return float("nan")
    return float(math.log2(v))


def read_matrix(path: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    df = pd.read_csv(path, sep="\t", dtype=str, low_memory=False)
    required = {
        "Protein IDs", "Majority protein IDs", "Fasta headers", "Peptides",
        "Reverse", "Potential contaminant", "Only identified by site",
    }
    missing = required - set(df.columns)
    if missing:
        raise SystemExit(f"{path}: missing columns {sorted(missing)}")
    flag = (
        df["Reverse"].fillna("").astype(str).str.contains(r"\+", regex=True)
        | df["Potential contaminant"].fillna("").astype(str).str.contains(r"\+", regex=True)
        | df["Only identified by site"].fillna("").astype(str).str.contains(r"\+", regex=True)
    )
    df = df.loc[~flag].copy().reset_index(drop=True)

    # Three rows in the deposited PXD052252 matrix contain long numeric-only
    # protein-ID lists, no FASTA headers, no peptide count and no LFQ values.
    # They are not protein identities; exclude them and report them rather
    # than letting them expand into thousands of spurious accessions.
    lfq_cols = [c for c in df.columns if c.startswith("LFQ intensity ")]
    numeric_only = df["Protein IDs"].map(
        lambda v: bool(parse_ids(v)) and all(re.fullmatch(r"\d+", x) for x in parse_ids(v))
    )
    no_header = df["Fasta headers"].map(lambda v: len(parse_headers(v)) == 0)
    no_peptides = df["Peptides"].fillna("").astype(str).str.strip().eq("")
    all_missing = pd.Series(True, index=df.index)
    for c in lfq_cols:
        all_missing &= pd.to_numeric(df[c], errors="coerce").fillna(0.0) <= 0
    malformed = numeric_only & no_header & no_peptides & all_missing
    malformed_df = pd.DataFrame({
        "dataset": Path(path).name,
        "source_row": (df.index[malformed] + 2).astype(int),
        "protein_ids_first": df.loc[malformed, "Protein IDs"].astype(str).str.slice(0, 200),
        "n_numeric_ids": df.loc[malformed, "Protein IDs"].map(lambda v: len(parse_ids(v))).astype(int),
        "n_fasta_headers": df.loc[malformed, "Fasta headers"].map(lambda v: len(parse_headers(v))).astype(int),
        "peptides": df.loc[malformed, "Peptides"].astype(str),
    })
    df = df.loc[~malformed].copy().reset_index(drop=True)
    df.insert(0, "group_id", [f"pg{i:04d}" for i in range(1, len(df) + 1)])
    return df, malformed_df


def pxd003881_samples(df: pd.DataFrame) -> Tuple[Dict[str, List[str]], List[Tuple[str, str, str]]]:
    lfq_cols = [c for c in df.columns if c.startswith("LFQ intensity ")]
    by_letter: Dict[str, List[Tuple[int, str]]] = {k: [] for k in "ABCDE"}
    for order, c in enumerate(lfq_cols):
        m = re.search(r"_([A-E])_3ul", c)
        if not m:
            raise SystemExit(f"cannot parse sample letter from LFQ column: {c}")
        by_letter[m.group(1)].append((order, c))
    samples: Dict[str, List[str]] = {}
    mapping: List[Tuple[str, str, str]] = []
    for letter in "ABCDE":
        cols = [c for _, c in sorted(by_letter[letter])]
        if len(cols) != 4:
            raise SystemExit(f"expected 4 LFQ columns for {letter}, got {len(cols)}")
        new_cols = []
        for i, c in enumerate(cols, start=1):
            new = f"{letter}_{i}"
            new_cols.append(new)
            mapping.append((letter, new, c))
        samples[letter] = new_cols
    return samples, mapping


def matrix_values(row: pd.Series, mapping: Dict[str, str]) -> Dict[str, float]:
    out = {}
    for original, new in mapping.items():
        out[new] = log2_value(row[original])
    return out


def unit_rows(
    df: pd.DataFrame,
    dataset: str,
    sample_map: Dict[str, List[str]],
    original_to_new: Dict[str, str],
    entry_gene: Dict[str, str],
) -> Dict[str, List[dict]]:
    records: Dict[str, List[dict]] = {"PG": [], "ACC": [], "GENE": []}
    sample_cols = [c for cols in sample_map.values() for c in cols]

    for _, r in df.iterrows():
        gid = str(r["group_id"])
        pids = parse_ids(r["Protein IDs"])
        mids = parse_ids(r["Majority protein IDs"])
        headers = parse_headers(r["Fasta headers"])
        gns = parse_gn(r["Fasta headers"])
        first_acc = (mids or pids or [""])[0]
        gsp = group_species(headers)
        acc_species: Dict[str, str] = {}
        if len(headers) == len(pids) and pids:
            for acc, h in zip(pids, headers):
                acc_species[acc] = species_from_header(h)
        else:
            for acc in pids:
                acc_species[acc] = gsp
        lfq = matrix_values(r, original_to_new)
        total_lfq = float(np.nansum(list(lfq.values()))) if lfq else 0.0
        try:
            peptides = float(r["Peptides"])
        except (TypeError, ValueError):
            peptides = 0.0
        base = {
            "dataset": dataset,
            "source_group_id": gid,
            "peptides": peptides,
            "total_lfq": total_lfq,
            "fasta_species": gsp,
            **lfq,
        }
        # PG
        records["PG"].append({
            **base,
            "unit_id": gid,
            "unit_type": "PG",
            "n_accessions": len(pids),
            "n_gene_symbols": len(set(gns)),
            "accessions": ";".join(pids),
            "gene_symbols": ";".join(gns),
            "first_accession": first_acc,
            "annotation_accessions": ";".join(pids),
            "annotation_gene": (gns[0] if gns else entry_gene.get(first_acc, "")),
            "truth_species": gsp,
        })
        # ACC
        for acc in pids:
            records["ACC"].append({
                **base,
                "unit_id": acc,
                "unit_type": "ACC",
                "n_accessions": 1,
                "n_gene_symbols": len(set(gns)),
                "accessions": acc,
                "gene_symbols": ";".join(gns),
                "first_accession": acc,
                "annotation_accessions": acc,
                "annotation_gene": entry_gene.get(acc, ""),
                "truth_species": acc_species.get(acc, gsp),
            })
        # GENE
        if gns:
            for gn in gns:
                records["GENE"].append({
                    **base,
                    "unit_id": gn,
                    "unit_type": "GENE",
                    "n_accessions": len(pids),
                    "n_gene_symbols": len(set(gns)),
                    "accessions": ";".join(pids),
                    "gene_symbols": ";".join(gns),
                    "first_accession": first_acc,
                    "annotation_accessions": ";".join(pids),
                    "annotation_gene": gn,
                    "truth_species": gsp,
                })
        else:
            records["GENE"].append({
                **base,
                "unit_id": f"GENE_MISSING_{gid}",
                "unit_type": "GENE",
                "n_accessions": len(pids),
                "n_gene_symbols": 0,
                "accessions": ";".join(pids),
                "gene_symbols": "",
                "first_accession": first_acc,
                "annotation_accessions": ";".join(pids),
                "annotation_gene": "",
                "truth_species": gsp,
            })
    return records


def dedupe(records: List[dict], dataset: str, unit_type: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    df = pd.DataFrame(records)
    if df.empty:
        return df, pd.DataFrame()
    df["_pep"] = pd.to_numeric(df["peptides"], errors="coerce").fillna(0.0)
    df["_total"] = pd.to_numeric(df["total_lfq"], errors="coerce").fillna(0.0)
    df = df.sort_values(
        ["unit_id", "_pep", "_total", "source_group_id"],
        ascending=[True, False, False, True],
    )
    kept = df.drop_duplicates("unit_id", keep="first").copy()
    dup = df[df.duplicated("unit_id", keep=False)].copy()
    collision_rows = []
    if not dup.empty:
        for unit_id, g in dup.groupby("unit_id", sort=True):
            kept_group = g.iloc[0]["source_group_id"]
            for _, row in g.iloc[1:].iterrows():
                collision_rows.append({
                    "dataset": dataset,
                    "unit_type": unit_type,
                    "unit_id": unit_id,
                    "kept_group": kept_group,
                    "discarded_group": row["source_group_id"],
                    "kept_peptides": float(g.iloc[0]["_pep"]),
                    "discarded_peptides": float(row["_pep"]),
                    "kept_total_lfq": float(g.iloc[0]["_total"]),
                    "discarded_total_lfq": float(row["_total"]),
                })
    kept = kept.drop(columns=["_pep", "_total"]).reset_index(drop=True)
    return kept, pd.DataFrame(collision_rows)


def main() -> None:
    entry_go, gene_go, entry_gene = read_uniprot_go(UNIPROT_GO)

    inputs = [PXD052252, PXD003881, UNIPROT_GO, OBO, SDRF, PARAMS]
    hash_rows = []
    for p in inputs:
        if p.exists():
            hash_rows.append({
                "path": str(p),
                "bytes": p.stat().st_size,
                "sha256": sha256_file(p),
            })
    write_tsv(pd.DataFrame(hash_rows), ROOT / "results" / "INPUT_HASHES_R3.tsv")

    # PXD052252
    df52, malformed52 = read_matrix(PXD052252)
    records52 = unit_rows(df52, "PXD052252", PXD052252_SAMPLES, PXD052252_MAP, entry_gene)

    # PXD003881
    df38, malformed38 = read_matrix(PXD003881)
    samples38, mapping38 = pxd003881_samples(df38)
    map38 = {orig: new for _, new, orig in mapping38}
    records38 = unit_rows(df38, "PXD003881", samples38, map38, entry_gene)

    malformed = pd.concat([malformed52, malformed38], ignore_index=True)
    write_tsv(malformed, OUT / "MALFORMED_ROWS.tsv")

    all_collisions = []
    summary = {
        "datasets": {},
        "unit_collisions": 0,
        "missing_gene_units": 0,
        "malformed_rows_excluded": int(len(malformed)),
    }
    for dataset, records in [("PXD052252", records52), ("PXD003881", records38)]:
        summary["datasets"][dataset] = {}
        for unit_type, recs in records.items():
            kept, collisions = dedupe(recs, dataset, unit_type)
            out_path = OUT / f"{dataset}_{unit_type}.tsv"
            write_tsv(kept, out_path)
            if not collisions.empty:
                all_collisions.append(collisions)
            summary["datasets"][dataset][unit_type] = {
                "rows": int(len(kept)),
                "unique_units": int(kept["unit_id"].nunique()),
                "multi_accession_units": int((pd.to_numeric(kept["n_accessions"], errors="coerce") > 1).sum()),
                "missing_gene_units": int(kept["unit_id"].astype(str).str.startswith("GENE_MISSING_").sum()),
                "truth_species": kept["truth_species"].value_counts().to_dict(),
            }
            summary["missing_gene_units"] += int(kept["unit_id"].astype(str).str.startswith("GENE_MISSING_").sum())
        # Record the mapping used for this dataset.
        if dataset == "PXD052252":
            smap, orig_map = PXD052252_SAMPLES, PXD052252_MAP
        else:
            smap, orig_map = samples38, map38
        new_to_group = {c: g for g, cols in smap.items() for c in cols}
        lfq_map = [
            {
                "dataset": dataset,
                "group": new_to_group[new],
                "new_column": new,
                "original_column": orig,
            }
            for orig, new in orig_map.items()
        ]
        write_tsv(pd.DataFrame(lfq_map), OUT / f"{dataset}_LFQ_COLUMN_MAP.tsv")

    if all_collisions:
        collisions = pd.concat(all_collisions, ignore_index=True)
    else:
        collisions = pd.DataFrame(columns=[
            "dataset", "unit_type", "unit_id", "kept_group", "discarded_group",
            "kept_peptides", "discarded_peptides", "kept_total_lfq",
            "discarded_total_lfq",
        ])
    write_tsv(collisions, OUT / "UNIT_COLLISIONS.tsv")
    summary["unit_collisions"] = int(len(collisions))

    # Input matrix summary for the record.
    summary["input_matrices"] = {
        "PXD052252": {
            "rows_after_filter": int(len(df52)),
            "groups": int(df52["group_id"].nunique()),
            "samples": PXD052252_SAMPLES,
        },
        "PXD003881": {
            "rows_after_filter": int(len(df38)),
            "groups": int(df38["group_id"].nunique()),
            "samples": samples38,
        },
    }
    (OUT / "UNIT_SUMMARY.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
