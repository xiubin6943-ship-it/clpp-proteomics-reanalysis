#!/usr/bin/env python3
"""Fetch UniProt ordered-locus names for the 337 source DEPs.

Input:  MOESM6.xls (Additional file 6, Sun et al. 2023)
Output: data/derived/uniprot_dep_locus.tsv
"""
from __future__ import annotations

import io
import sys
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
MMC = ROOT / "data" / "public"
OUT = ROOT / "data" / "derived"
OUT.mkdir(parents=True, exist_ok=True)


def acc_of(x: str) -> str:
    p = str(x).split("|")
    return p[1] if len(p) >= 2 else str(x)


if not (MMC / "MOESM6.xls").exists():
    raise SystemExit(
        f"Missing required input: {MMC / 'MOESM6.xls'} (Additional file 6). "
        "See README.md and DATA_ACQUISITION.md."
    )
dep = pd.read_excel(MMC / "MOESM6.xls", header=0)
dep["accession"] = dep["Accession"].map(acc_of)
accessions = dep["accession"].drop_duplicates().tolist()

rows = []
CHUNK = 80
for i in range(0, len(accessions), CHUNK):
    chunk = accessions[i:i + CHUNK]
    r = requests.get(
        "https://rest.uniprot.org/uniprotkb/accessions",
        params={
            "accessions": ",".join(chunk),
            "fields": "accession,id,gene_oln,gene_names,protein_name,reviewed,organism_id",
            "format": "tsv",
        },
        timeout=120,
    )
    r.raise_for_status()
    part = pd.read_csv(io.StringIO(r.text), sep="\t", dtype=str)
    rows.append(part)
    print(f"fetched {i + len(chunk)}/{len(accessions)}", flush=True)

uni = pd.concat(rows, ignore_index=True)
uni.columns = ["uniprot_accession", "entry_name", "ordered_locus", "gene_names",
               "protein_name", "reviewed", "organism_id"]
uni = dep[["accession"]].merge(uni, left_on="accession", right_on="uniprot_accession", how="left")
uni.to_csv(OUT / "uniprot_dep_locus.tsv", sep="\t", index=False)
print("rows", len(uni), "missing", uni["uniprot_accession"].isna().sum())
print(uni["ordered_locus"].isna().sum(), "without ordered locus")
