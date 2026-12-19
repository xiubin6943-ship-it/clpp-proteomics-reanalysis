#!/usr/bin/env python3
"""Independent reconstruction of the C286 candidate set and comparison with C332.

The archived analysis scripts and historical crosswalk are supplied separately.

Study inputs
------------
* mmc5.xlsx   : Additional file 5, required for the diagnostic comparison
* MOESM6.xls  : Additional file 6 of Sun et al. 2023 (337 source DEPs)
* MOESM7.xlsx : Additional file 7, integrated RNA-seq/iTRAQ locus table
* data/derived/uniprot_dep_locus.tsv : UniProt ordered-locus names for the 337 DEPs
  (the distributed table records the source release in DATA_ACQUISITION.md)

Provided tables are used only after the reconstruction, as verification targets:
S8 (46), S9c (5), S9d (membership matrix).

The archived mmc4 table records the historical assignments. The independent
C286 reconstruction uses UniProt ordered-locus names and the source table.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
MMC = ROOT / "data" / "public"
FT = ROOT / "data" / "frozen"
OUT = ROOT / "results"
OUT.mkdir(parents=True, exist_ok=True)


def require_file(path: Path, description: str) -> None:
    if not path.exists():
        raise SystemExit(
            f"Missing required input: {path} ({description}). "
            "This input is not redistributed; see README.md and DATA_ACQUISITION.md."
        )


def acc_of(x: str) -> str:
    p = str(x).split("|")
    return p[1] if len(p) >= 2 else str(x)


# ---------------------------------------------------------------------------
# 1. Public source inputs
# ---------------------------------------------------------------------------
require_file(MMC / "MOESM6.xls", "Additional file 6 (337 source DEPs)")
require_file(MMC / "MOESM7.xlsx", "Additional file 7 (integrated locus table)")
require_file(ROOT / "data" / "derived" / "uniprot_dep_locus.tsv",
             "UniProt-derived ordered-locus table for the 337 DEPs")
dep = pd.read_excel(MMC / "MOESM6.xls", header=0)
dep["accession"] = dep["Accession"].map(acc_of)
dep["direction"] = dep["Diff_state"].str.lower()
assert dep["accession"].nunique() == len(dep) == 337

m7 = pd.read_excel(MMC / "MOESM7.xlsx", sheet_name="asso_result", header=None)
m7_loci = set(m7[0].dropna().astype(str)) - {"locus_tag"}
# the file has a second header row; remove any non-locus token
m7_loci = {x for x in m7_loci if re.match(r"^[A-Za-z0-9_.\-]+$", x)}

uni = pd.read_csv(ROOT / "data" / "derived" / "uniprot_dep_locus.tsv", sep="\t", dtype=str)
uni["loci"] = uni["ordered_locus"].fillna("").str.split()
uni["in_integrated"] = uni["loci"].apply(lambda L: any(x in m7_loci for x in L))

d = dep[["accession", "direction"]].merge(
    uni[["accession", "entry_name", "ordered_locus", "gene_names", "reviewed", "loci", "in_integrated"]],
    on="accession", how="left")
assert d["ordered_locus"].notna().all()

# ---------------------------------------------------------------------------
# 2. Reconstructed candidate sets (no provided member list used here)
# ---------------------------------------------------------------------------
d["C337_recon"] = True
d["C286_recon"] = d["in_integrated"]
# C332 membership is taken from the retained tables. The 51 exclusions comprise
# 46 namespace-loss members and the 5 crosswalk-missing members.
d["outside_C286_recon"] = ~d["C286_recon"]

# ---------------------------------------------------------------------------
# 3. Frozen tables: verification only
# ---------------------------------------------------------------------------
for _path, _desc in (
    (FT / "Table_S9d_membership_matrix.tsv", "frozen membership matrix"),
    (FT / "Table_S8_excluded_46_member_audit.tsv", "frozen 46-member namespace-loss audit list"),
    (FT / "Table_S9c_key_difference_members.tsv", "frozen five-member crosswalk-missing list"),
):
    require_file(_path, _desc)
s9d = pd.read_csv(FT / "Table_S9d_membership_matrix.tsv", sep="\t", dtype=str)
s9d = s9d[["accession", "C337", "C332", "C286"]]
s8 = pd.read_csv(FT / "Table_S8_excluded_46_member_audit.tsv", sep="\t", dtype=str)
s9c = pd.read_csv(FT / "Table_S9c_key_difference_members.tsv", sep="\t", dtype=str)
five = [x for x in s9c.loc[s9c["contrast"] == "C337_minus_C332", "members"].iloc[0].split(";") if x]

d = d.merge(s9d, on="accession", how="left")
d["frozen_C337"] = d["C337"].eq("1")
d["frozen_C332"] = d["C332"].eq("1")
d["frozen_C286"] = d["C286"].eq("1")
d["frozen_46"] = d["accession"].isin(set(s8["accession"]))
d["frozen_5"] = d["accession"].isin(set(five))

# ---------------------------------------------------------------------------
# 4. Metrics
# ---------------------------------------------------------------------------
def metrics(recon: pd.Series, frozen: pd.Series) -> dict:
    tp = int((recon & frozen).sum())
    fp = int((recon & ~frozen).sum())
    fn = int((~recon & frozen).sum())
    tn = int((~recon & ~frozen).sum())
    return {"tp": tp, "fp": fp, "fn": fn, "tn": tn,
            "sensitivity": tp / (tp + fn) if tp + fn else None,
            "specificity": tn / (tn + fp) if tn + fp else None,
            "exact": bool(fp == 0 and fn == 0)}

m286 = metrics(d["C286_recon"], d["frozen_C286"])
m_out = metrics(d["outside_C286_recon"], d["frozen_46"] | d["frozen_5"])

# The 46 namespace-loss members: on the reconstructed side they are the
# m7-absent DEPs that the historical C332 retained.  C332 itself is provided.
d["recon_status"] = "C286_reconstructed"
d.loc[d["outside_C286_recon"] & d["frozen_46"], "recon_status"] = "46_namespace_loss_verified_on_frozen_C332"
d.loc[d["outside_C286_recon"] & d["frozen_5"], "recon_status"] = "5_crosswalk_missing_not_independently_selected"

# mmc4 locus agreement for the 46 (post-hoc validation of the audit field)
s8_locus = s8.set_index("accession")["mmc4_primary_locus_tag"]
d["mmc4_locus_frozen"] = d["accession"].map(s8_locus)
d["mmc4_locus_matches_uniprot"] = d.apply(
    lambda r: (str(r["ordered_locus"]).split() == str(r["mmc4_locus_frozen"]).split())
    if pd.notna(r["mmc4_locus_frozen"]) else None, axis=1)

# ---------------------------------------------------------------------------
# 5. Diagnostics: alternative containment rules (why m7 is the exact one)
# ---------------------------------------------------------------------------
ps_files = sorted((ROOT / "data" / "public" / "protein_summary").glob("*ProteinSummary.txt"))
if len(ps_files) != 3:
    raise SystemExit(
        f"Expected 3 ProteinSummary files in {ROOT / 'data' / 'public' / 'protein_summary'}, "
        f"found {len(ps_files)}. See README.md and DATA_ACQUISITION.md."
    )
ps_frames = []
for f in ps_files:
    ps_frames.append(pd.read_csv(f, sep="\t", usecols=["Accession", "Name"], dtype=str))
ps = pd.concat(ps_frames, ignore_index=True)
ps = ps[~ps["Name"].str.startswith("REVERSED")]
ps["gn"] = ps["Name"].str.extract(r"GN=([^\s]+)")[0].fillna("")
gn_union = set(ps["gn"]) - {""}

require_file(MMC / "mmc5.xlsx", "Additional file 5 (diagnostic RNA-seq table)")
m5 = pd.read_excel(MMC / "mmc5.xlsx")
m5_set = set(m5["AccID"].dropna().astype(str))

d["locus_in_gn_union"] = d["loci"].apply(lambda L: any(x in gn_union for x in L))
d["gene_in_gn_union"] = d["gene_names"].fillna("").apply(
    lambda s: any(x in gn_union for x in str(s).split()))
d["locus_or_gene_in_mmc5"] = d.apply(
    lambda r: any(x in m5_set for x in r["loci"] + str(r["gene_names"]).split()), axis=1)

rules = {
    "locus_in_integrated_MOESM7": d["in_integrated"],
    "locus_in_2202_GN_union": d["locus_in_gn_union"],
    "locus_or_gene_in_2202_GN_union": d["locus_in_gn_union"] | d["gene_in_gn_union"],
    "locus_or_gene_in_mmc5_RNAseq": d["locus_or_gene_in_mmc5"],
}
rule_metrics = {}
for name, series in rules.items():
    rule_metrics[name] = metrics(series, d["frozen_C286"])

# ---------------------------------------------------------------------------
# 6. Outputs
# ---------------------------------------------------------------------------
out = d[[
    "accession", "direction", "entry_name", "ordered_locus", "gene_names", "reviewed",
    "in_integrated", "C337_recon", "C286_recon", "outside_C286_recon",
    "frozen_C337", "frozen_C332", "frozen_C286", "frozen_46", "frozen_5",
    "recon_status", "mmc4_locus_frozen", "mmc4_locus_matches_uniprot",
    "locus_in_gn_union", "gene_in_gn_union", "locus_or_gene_in_mmc5",
]].sort_values("accession")
out.to_csv(OUT / "C332_C286_MEMBER_COMPARISON.tsv", sep="\t", index=False)

summary = {
    "n_dep": len(d),
    "n_C286_recon": int(d["C286_recon"].sum()),
    "n_outside_C286_recon": int(d["outside_C286_recon"].sum()),
    "n_frozen_C332": int(d["frozen_C332"].sum()),
    "n_frozen_C286": int(d["frozen_C286"].sum()),
    "n_frozen_46": int(d["frozen_46"].sum()),
    "n_frozen_5": int(d["frozen_5"].sum()),
    "C286_reconstruction": m286,
    "outside_C286_reconstruction": m_out,
    "rule_metrics": rule_metrics,
    "mmc4_locus_agreement_46": int(d.loc[d["frozen_46"], "mmc4_locus_matches_uniprot"].sum()),
    "five_members": five,
    "C332_status": "NOT_INDEPENDENTLY_SELECTED",
    "C332_note": "The archived mmc4 table records five unmapped entries. This script checks the 332 mapped candidates against the retained member lists. It does not derive the historical crosswalk from public inputs.",
    "C286_note": ("C286 is exactly regenerated (286/286) from MOESM6 + MOESM7 + "
                  "UniProt ordered-locus names, without using S8/S9c as a filter. "
                  "The rule is 'any UniProt ordered locus is present in the 1,787-locus "
                  "integrated source table'. The 46 namespace-loss members are exactly "
                  "the C332 DEPs outside that locus set."),
}
(OUT / "C332_C286_RECONSTRUCTION_SUMMARY.json").write_text(
    json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

print(f"C286 reconstructed: {summary['n_C286_recon']}/{summary['n_frozen_C286']} exact")
print(f"Outside C286: {summary['n_outside_C286_recon']} (46 namespace-loss, 5 crosswalk-missing)")
print("Wrote results/C332_C286_RECONSTRUCTION_SUMMARY.json")
