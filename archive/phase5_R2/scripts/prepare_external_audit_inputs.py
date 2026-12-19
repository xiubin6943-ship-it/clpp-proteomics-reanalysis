#!/usr/bin/env python3
"""Prepare the tool inputs from the frozen PXD052252 analysis tables.

No enrichment statistic is computed here. This script only reshapes candidate,
background, status, and GO annotation tables.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
OUT = ROOT / "inputs" / "audit_inputs"
OUT.mkdir(parents=True, exist_ok=True)

CONTRASTS = ["primary", "secondary"]
RULES = ["first", "union"]
BACKGROUNDS = {
    "B_test": "in_B_test",
    "B_quant": "in_B_quant",
    "B_cc": "in_B_cc",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    manifest: dict[str, str] = {}
    for cid in CONTRASTS:
        bg = pd.read_csv(RES / f"EXTERNAL_BACKGROUNDS_{cid}.tsv", sep="\t")
        cand = pd.read_csv(RES / f"EXTERNAL_CANDIDATES_{cid}.tsv", sep="\t")
        cand_ids = cand.loc[cand["candidate"] == 1, ["group_id"]].copy()
        cand_ids.to_csv(OUT / f"candidates_{cid}.tsv", sep="\t", index=False)
        manifest[f"candidates_{cid}.tsv"] = sha256(OUT / f"candidates_{cid}.tsv")

        for bname, col in BACKGROUNDS.items():
            ids = bg.loc[bg[col] == 1, ["group_id"]].copy()
            ids.to_csv(OUT / f"background_{cid}_{bname}.tsv", sep="\t", index=False)
            manifest[f"background_{cid}_{bname}.tsv"] = sha256(OUT / f"background_{cid}_{bname}.tsv")

            # Status must cover every background protein, including proteins
            # without a GO annotation row.
            status = bg.loc[bg[col] == 1, ["group_id"]].merge(
                cand[["group_id", "candidate"]], on="group_id", how="left"
            )
            status["candidate"] = status["candidate"].fillna(0).astype(int)
            status.to_csv(OUT / f"status_{cid}_{bname}.tsv", sep="\t", index=False)
            manifest[f"status_{cid}_{bname}.tsv"] = sha256(OUT / f"status_{cid}_{bname}.tsv")

            for rule in RULES:
                ann = pd.read_csv(RES / f"EXTERNAL_GO_{rule}.tsv", sep="\t")
                ann = ann[ann["group_id"].isin(set(ids["group_id"]))].copy()
                ann = ann.merge(status[["group_id", "candidate"]], on="group_id", how="left")
                ann = ann[["group_id", "go_id", "go_name", "candidate"]]
                ann.to_csv(OUT / f"annotation_{cid}_{bname}_{rule}.tsv", sep="\t", index=False)
                manifest[f"annotation_{cid}_{bname}_{rule}.tsv"] = sha256(
                    OUT / f"annotation_{cid}_{bname}_{rule}.tsv"
                )

    (OUT / "AUDIT_INPUT_MANIFEST.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )
    print(json.dumps({"files": len(manifest), "outdir": str(OUT)}, indent=2))


if __name__ == "__main__":
    main()
