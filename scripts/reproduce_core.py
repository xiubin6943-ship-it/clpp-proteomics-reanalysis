#!/usr/bin/env python3
"""Independent member-level reconstruction of the JPR core counts.

The archived analysis and annotation scripts are supplied separately.

Study inputs
  * three ProteinPilot ProteinSummary files from PXD034842 (PRIDE)
  * MOESM6.xls (Additional file 6 of Sun et al. 2023): 337 source DEPs
  * provided member-level annotation/mapping table S7d (public copy; only
    non-KEGG columns are read and KEGG-derived member columns are not used)
  * provided member lists S8 (46) and S9c (5) for the two loss events

No final count is used as a filter.  Counts are computed from the inputs and
then compared with the provided tables in a separate verification step.
"""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parent.parent
PS = ROOT / "data" / "public" / "protein_summary"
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


Z_975 = 1.959963984540054  # standard normal 97.5% quantile (same convention as Table S1)

FILES = sorted(PS.glob("*ProteinSummary.txt"))
if len(FILES) != 3:
    raise SystemExit(
        f"Expected 3 ProteinSummary files in {PS}, found {len(FILES)}. "
        "These external inputs are not redistributed; see README.md and DATA_ACQUISITION.md."
    )


def acc_of(x: str) -> str:
    p = str(x).split("|")
    return p[1] if len(p) >= 2 else str(x)


def gn_of(x: str) -> str:
    m = re.search(r"GN=([^\s]+)", str(x))
    return m.group(1) if m else ""


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# 1. ProteinSummary parsing
# ---------------------------------------------------------------------------
frames = []
for run, f in enumerate(FILES, start=1):
    df = pd.read_csv(f, sep="\t", header=0, dtype=str,
                     usecols=["Accession", "Name", "Total", "%Cov(95)",
                              "119:118", "PVal 119:118", "121:118", "PVal 121:118"])
    df["run"] = run
    df["file"] = f.name
    df["accession"] = df["Accession"].map(acc_of)
    df["ps_gn"] = df["Name"].map(gn_of)
    frames.append(df)
ps = pd.concat(frames, ignore_index=True)

# reverse/decoy removal: ProteinPilot marks these with REVERSED in Name
n_reverse = int(ps["Name"].str.startswith("REVERSED").sum())
ps = ps[~ps["Name"].str.startswith("REVERSED")].copy()

# duplicate rows inside one run are identical; keep one per (run, accession)
ps = ps.sort_values(["run", "accession"]).drop_duplicates(["run", "accession"])

for c in ["Total", "119:118", "PVal 119:118", "121:118", "PVal 121:118"]:
    ps[c] = pd.to_numeric(ps[c], errors="coerce")

ps["valid119"] = ps["119:118"].notna() & ps["PVal 119:118"].notna()
ps["valid121"] = ps["121:118"].notna() & ps["PVal 121:118"].notna()
ps["kept"] = (ps["Total"] >= 1.5) & ps["valid119"]

per_acc = ps.groupby("accession").agg(
    n_runs=("run", "nunique"),
    n_kept=("kept", "sum"),
    n_valid119=("valid119", "sum"),
    n_valid121=("valid121", "sum"),
    ps_gn=("ps_gn", lambda s: s.dropna().iloc[0] if s.notna().any() else ""),
    mean119=("119:118", lambda s: s[ps.loc[s.index, "kept"]].mean()),
).reset_index()

per_acc["quantified"] = per_acc["n_valid119"] >= 1
per_acc["eligible"] = per_acc["n_kept"] >= 1
per_acc["strict"] = per_acc["n_kept"] >= 2
per_acc["complete_case"] = (per_acc["n_runs"] == 3) & (per_acc["n_valid119"] == 3) & (per_acc["n_valid121"] == 3)
per_acc["signed_effect"] = np.log2(per_acc["mean119"]) + 0.013287674

# provided mapping table (member-level annotation; mapping method is recorded in it).
# The public copy omits KEGG-derived member-level columns (KEGG_category,
# KEGG_annotated); only non-KEGG fields are required and selected here.
s7_path = FT / "Table_S7d_member_category_assignments.tsv"
require_file(s7_path, "frozen member-level annotation/mapping table (public copy without KEGG-derived columns)")
s7 = pd.read_csv(s7_path, sep="\t", dtype=str)
S7D_COLUMNS = ["accession", "ps_gn", "ncbi_gene_id", "ncbi_gene_symbol", "mapping_method",
               "identity_group", "keyword_category", "GO_category", "GO_annotated",
               "candidate_C337", "candidate_C332", "candidate_C286_historical",
               "candidate_C297", "eligible_2076", "in_excluded_46",
               "in_excluded_5_crosswalk"]
missing_s7d = [c for c in S7D_COLUMNS if c not in s7.columns]
if missing_s7d:
    raise SystemExit(
        f"Table S7d is missing required non-KEGG columns: {missing_s7d}. "
        "See README.md for the expected public input layout."
    )
s7 = s7[S7D_COLUMNS].drop_duplicates("accession")
per_acc = per_acc.merge(s7, on="accession", how="left", suffixes=("", "_s7"))
# use the ProteinPilot GN from the raw file; fall back to S7d only if absent
per_acc["ps_gn"] = per_acc["ps_gn"].fillna("")
per_acc.loc[per_acc["ps_gn"] == "", "ps_gn"] = per_acc["ps_gn_s7"].fillna("")

# identity group: merge GN strings that map to the same NCBI gene
# (the two known pairs BAB1_2023/cobS and BAB2_0299/mmsA are discovered,
# not typed in: any gene with >1 GN string is merged)
gn_to_gene = (per_acc[per_acc["ncbi_gene_id"].notna()]
              .groupby("ncbi_gene_id")["ps_gn"].agg(lambda s: sorted(set(s))))
group_map = {}
for gene, gns in gn_to_gene.items():
    if len(gns) > 1:
        canonical = gene
        for g in gns:
            group_map[g] = canonical
per_acc["identity_group_reconstructed"] = per_acc["ps_gn"].map(
    lambda g: group_map.get(g, g))

# ---------------------------------------------------------------------------
# 2. Source DEP list and candidate cascade
# ---------------------------------------------------------------------------
require_file(MMC / "MOESM6.xls", "Additional file 6 (337 source DEPs)")
dep = pd.read_excel(MMC / "MOESM6.xls", header=0)
dep["accession"] = dep["Accession"].map(acc_of)
dep["direction"] = dep["Diff_state"].str.lower()
assert dep["accession"].nunique() == len(dep)

dep = dep.merge(per_acc[["accession", "ps_gn", "ncbi_gene_id",
                         "identity_group_reconstructed", "eligible"]],
                on="accession", how="left", indicator=True)
assert (dep["_merge"] == "both").all(), dep.loc[dep["_merge"] != "both", "accession"].tolist()

# Tables S8 and S9c record the two classes of exclusions. The archived mmc4
# assignments are supplied separately and are not an input to this script.
s9c_path = FT / "Table_S9c_key_difference_members.tsv"
s8_path = FT / "Table_S8_excluded_46_member_audit.tsv"
require_file(s9c_path, "frozen five-member crosswalk-missing list")
require_file(s8_path, "frozen 46-member namespace-loss audit list")
s9c = pd.read_csv(s9c_path, sep="\t", dtype=str)
five = [x for x in s9c.loc[s9c["contrast"] == "C337_minus_C332", "members"].iloc[0].split(";") if x]
s8 = pd.read_csv(s8_path, sep="\t", dtype=str)
forty_six = s8["accession"].tolist()

dep["C337"] = True
dep["C332"] = ~dep["accession"].isin(five)
dep["C286"] = dep["C332"] & ~dep["accession"].isin(forty_six)
dep["loss_event"] = np.select(
    [~dep["C332"], ~dep["C286"]],
    ["crosswalk_missing_5", "namespace_join_46"],
    default="retained_C286")

# ---------------------------------------------------------------------------
# 3. A01 2x2 and BH
# ---------------------------------------------------------------------------
bg = per_acc[per_acc["eligible"]].copy()
cand = bg[bg["accession"].isin(dep.loc[dep["C337"], "accession"])].copy()
cats = ["proteostasis_quality_control", "cofactor_heme_iron_respiration",
        "envelope_transport_secretion", "information_flow",
        "central_and_secondary_metabolism", "other_annotated", "unannotated"]

rows = []
for cat in cats:
    a = int((cand["keyword_category"] == cat).sum())
    b = int(len(cand) - a)
    c = int((bg["keyword_category"] == cat).sum() - a)
    d = int(len(bg) - a - b - c)
    # Haldane-Anscombe
    a2, b2, c2, d2 = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    orv = (a2 * d2) / (b2 * c2)
    se = np.sqrt(1 / a2 + 1 / b2 + 1 / c2 + 1 / d2)
    lo, hi = np.exp(np.log(orv) - Z_975 * se), np.exp(np.log(orv) + Z_975 * se)
    p = fisher_exact([[a, b], [c, d]], alternative="two-sided").pvalue
    rows.append(dict(category=cat, a=a, b=b, c=c, d=d, OR=orv,
                     CI_lo=lo, CI_hi=hi, p=p))
a01 = pd.DataFrame(rows).sort_values("p").reset_index(drop=True)
# Benjamini-Hochberg over the seven categories
m = len(a01)
a01["rank"] = np.arange(1, m + 1)
a01["q"] = (a01["p"] * m / a01["rank"]).clip(upper=1.0)
a01["q"] = a01["q"][::-1].cummin()[::-1]

# ---------------------------------------------------------------------------
# 4. Write outputs
# ---------------------------------------------------------------------------
member = per_acc.copy()
member["C337_source_DEP"] = member["accession"].isin(dep.loc[dep.C337, "accession"]).astype(int)
member["C332_crosswalk"] = member["accession"].isin(dep.loc[dep.C332, "accession"]).astype(int)
member["C286_contained"] = member["accession"].isin(dep.loc[dep.C286, "accession"]).astype(int)
member["loss_event"] = np.select(
    [member["C337_source_DEP"].eq(1) & member["C332_crosswalk"].eq(0),
     member["C332_crosswalk"].eq(1) & member["C286_contained"].eq(0)],
    ["crosswalk_missing_5", "namespace_join_46"], default="")
member.to_csv(OUT / "member_reconciliation.tsv", sep="\t", index=False)

counts = pd.DataFrame([
    ("identified_accessions", len(per_acc)),
    ("unique_GN_strings", per_acc["ps_gn"].replace("", np.nan).nunique()),
    ("identity_groups_reconstructed", per_acc["identity_group_reconstructed"].nunique()),
    ("mapped_accessions", per_acc["ncbi_gene_id"].notna().sum()),
    ("unique_mapped_genes", per_acc["ncbi_gene_id"].nunique()),
    ("unmapped_accessions", per_acc["ncbi_gene_id"].isna().sum()),
    ("quantified", int(per_acc["quantified"].sum())),
    ("eligible", int(per_acc["eligible"].sum())),
    ("strict", int(per_acc["strict"].sum())),
    ("complete_case", int(per_acc["complete_case"].sum())),
    ("excluded_from_eligible", int((~per_acc["eligible"]).sum())),
    ("C337", len(dep)),
    ("C337_up", int((dep.direction == "up").sum())),
    ("C337_down", int((dep.direction == "down").sum())),
    ("C332", int(dep["C332"].sum())),
    ("C286", int(dep["C286"].sum())),
    ("crosswalk_missing_5", int((~dep["C332"]).sum())),
    ("namespace_join_46", int((dep["C332"] & ~dep["C286"]).sum())),
], columns=["quantity", "value"])
counts.to_csv(OUT / "core_counts.tsv", sep="\t", index=False)
a01.to_csv(OUT / "a01_recomputed.tsv", sep="\t", index=False)
dep.to_csv(OUT / "candidate_reconciliation.tsv", sep="\t", index=False)

prov = {
    "protein_summary_files": [{"name": f.name, "bytes": f.stat().st_size, "sha256": sha256(f)} for f in FILES],
    "source_dep_file": {"name": "MOESM6.xls", "bytes": (MMC / "MOESM6.xls").stat().st_size,
                        "sha256": sha256(MMC / "MOESM6.xls"),
                        "source": "Sun et al. 2023, Additional file 6"},
    "frozen_mapping_table": {"name": "Table_S7d_member_category_assignments.tsv",
                             "sha256": sha256(FT / "Table_S7d_member_category_assignments.tsv")},
    "frozen_46_list": {"name": "Table_S8_excluded_46_member_audit.tsv",
                       "sha256": sha256(FT / "Table_S8_excluded_46_member_audit.tsv")},
    "frozen_5_list": {"name": "Table_S9c_key_difference_members.tsv",
                      "sha256": sha256(FT / "Table_S9c_key_difference_members.tsv")},
    "reverse_rows_removed": n_reverse,
    "duplicate_rows_collapsed_within_run": "one row per (run, accession)",
}
(OUT / "provenance.json").write_text(json.dumps(prov, indent=2), encoding="utf-8")

print(counts.to_string(index=False))
print("\nA01 recomputed:")
print(a01[["category", "a", "b", "c", "d", "OR", "CI_lo", "CI_hi", "p", "q"]].to_string(index=False))
