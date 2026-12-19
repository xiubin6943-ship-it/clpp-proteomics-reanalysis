#!/usr/bin/env python3
"""Rebuild the seven-category enrichment under repaired identity/backgrounds."""
from __future__ import annotations

import math

import numpy as np
import pandas as pd

from phase2_common import (
    CAT_DISPLAY, CAT_LABELS, RESULTS, bh_fdr, classify_product, fisher_row,
    load_feature_table, load_published, map_gn, recover_annotation, write_tsv,
)


def numeric_master():
    m = pd.read_csv(RESULTS / "PROTEIN_IDENTITY_MASTER.tsv", sep="\t", dtype=str)
    for c in m.columns:
        if c.startswith(("present_r", "kept_r", "candidate_", "in_2202", "n_", "any_", "complete_", "eligible_", "strict_", "quantified_")):
            m[c] = pd.to_numeric(m[c], errors="coerce").fillna(0).astype(int)
    for c in m.columns:
        if c.startswith(("published_", "reconstructed_", "fc_residual", "transcript_")) or c.endswith(("_r1", "_r2", "_r3")):
            m[c] = pd.to_numeric(m[c], errors="coerce")
    m["ncbi_gene_id"] = m["ncbi_gene_id"].fillna("")
    m["ncbi_gene_symbol"] = m["ncbi_gene_symbol"].fillna("")
    m["ncbi_product"] = m["ncbi_product"].fillna("")
    m["gn_raw"] = m["gn_raw"].fillna("")
    return m


def main():
    m = numeric_master()
    pub = load_published()
    ft = load_feature_table()
    pub_by_acc = pub.set_index("acc")

    # --- candidate sets ---
    C337 = set(m.loc[m["candidate_published_C337"] == 1, "accession"])
    C332 = set(m.loc[m["candidate_C332"] == 1, "accession"])
    C286 = set(m.loc[m["candidate_C286_historical"] == 1, "accession"])
    C297_genes = set(m.loc[m["candidate_C297"] == 1, "ncbi_gene_id"]) - {""}
    C286_genes = set(m.loc[m["candidate_C286_historical"] == 1, "ncbi_gene_id"]) - {""}
    C337_groups = set(m.loc[m["candidate_published_C337"] == 1, "identity_group"])
    C337_gn = set(m.loc[m["candidate_published_C337"] == 1, "gn_raw"]) - {""}

    def locus_join_id(acc):
        pr = pub_by_acc.loc[acc]
        locus = pr["primary_locus_tag"] if pd.notna(pr["primary_locus_tag"]) else ""
        sym = pr["gene_symbol"] if pd.notna(pr["gene_symbol"]) else ""
        return locus if locus else sym

    C286_gn = set()
    C332_locus_gn = set()
    C337_locus_gn = set()
    for acc in C337:
        C337_locus_gn.add(locus_join_id(acc))
    for acc in C332:
        C332_locus_gn.add(locus_join_id(acc))
    for acc in C286:
        C286_gn.add(locus_join_id(acc))

    # --- recovery category for candidates ---
    rec_cat = {}
    rec_method = {}
    for acc in C337:
        pr = pub_by_acc.loc[acc]
        mm = m.set_index("accession").loc[acc]
        _cur, _gid, _prod, cat, method = recover_annotation(
            pr["primary_locus_tag"] if pd.notna(pr["primary_locus_tag"]) else "",
            pr["gene_symbol"] if pd.notna(pr["gene_symbol"]) else "",
            mm["gn_raw"], ft,
        )
        rec_cat[acc] = cat
        rec_method[acc] = method

    # --- accession units ---
    acc = m.copy()
    acc["unit_id"] = acc["accession"]
    acc["display_id"] = np.where(
        acc["ncbi_gene_symbol"] != "", acc["ncbi_gene_symbol"],
        np.where(acc["gn_raw"] != "", acc["gn_raw"], acc["accession"]),
    )
    acc["category"] = acc["category"].fillna("unannotated")
    acc["category_A08"] = [
        rec_cat.get(a, c) if cand == 1 else c
        for a, c, cand in zip(acc["accession"], acc["category"], acc["candidate_published_C337"])
    ]
    acc["n_candidate_in_group"] = acc.groupby("identity_group")["candidate_published_C337"].transform("sum")

    # --- gene units ---
    gsrc = m[m["ncbi_gene_id"] != ""].copy()
    gene = gsrc.groupby("ncbi_gene_id", as_index=False).agg(
        gene_symbol=("ncbi_gene_symbol", "first"),
        product=("ncbi_product", "first"),
        category=("category", "first"),
        n_accessions=("accession", "size"),
        n_eligible=("eligible_2076", "sum"),
        n_strict=("strict_1989", "sum"),
        n_complete=("complete_case_119", "sum"),
        n_any=("quantified_2172", "sum"),
        n_candidate_C337=("candidate_published_C337", "sum"),
        n_candidate_C286=("candidate_C286_historical", "sum"),
    )
    gene["unit_id"] = gene["ncbi_gene_id"]
    gene["display_id"] = np.where(gene["gene_symbol"] != "", gene["gene_symbol"], gene["unit_id"])
    gene["candidate_C297"] = gene["unit_id"].isin(C297_genes).astype(int)
    gene["candidate_C286gene"] = gene["unit_id"].isin(C286_genes).astype(int)
    gene["category"] = gene["category"].fillna("unannotated")

    # --- identity-group units ---
    grp = m.groupby("identity_group", as_index=False).agg(
        n_accessions=("accession", "size"),
        n_eligible=("eligible_2076", "sum"),
        n_strict=("strict_1989", "sum"),
        n_complete=("complete_case_119", "sum"),
        n_any=("quantified_2172", "sum"),
        n_candidate_C337=("candidate_published_C337", "sum"),
        n_candidate_C286=("candidate_C286_historical", "sum"),
    )
    # product/category from the mapped gene when the group is a gene
    grp_gene = gsrc.groupby("identity_group", as_index=False).agg(
        gene_symbol=("ncbi_gene_symbol", "first"),
        product=("ncbi_product", "first"),
        category=("category", "first"),
    )
    grp = grp.merge(grp_gene, on="identity_group", how="left")
    grp["unit_id"] = grp["identity_group"]
    grp["display_id"] = np.where(
        grp["gene_symbol"].fillna("") != "", grp["gene_symbol"],
        grp["identity_group"].str.replace(r"^(GN:|ACC:)", "", regex=True),
    )
    grp["category"] = grp["category"].fillna("unannotated")
    grp["candidate_C337group"] = grp["unit_id"].isin(C337_groups).astype(int)

    # --- historical GN units ---
    gn_list = sorted(set(m["gn_raw"]) - {""})
    hist_rows = []
    for gn in gn_list:
        gene_cur, method, conf = map_gn(gn, ft)
        prod = ft["cur2prod"].get(gene_cur, "") if gene_cur else ""
        sub = m[m["gn_raw"] == gn]
        hist_rows.append({
            "unit_id": gn,
            "display_id": gn,
            "gene_symbol": ft["cur2sym"].get(gene_cur, "") if gene_cur else "",
            "product": prod,
            "category": classify_product(prod),
            "mapping_method": method,
            "n_accessions": len(sub),
            "n_eligible": int(sub["eligible_2076"].sum()),
            "n_complete": int(sub["complete_case_119"].sum()),
        })
    hist = pd.DataFrame(hist_rows)
    hist["candidate_C337gn"] = hist["unit_id"].isin(C337_gn).astype(int)
    hist["candidate_C286gn"] = hist["unit_id"].isin(C286_gn).astype(int)

    # --- background definitions ---
    backgrounds = {}
    backgrounds["BG_identified_2207"] = (acc, "accession", acc["accession"], "all 2,207 identified accessions")
    backgrounds["BG_any_2172"] = (acc[acc["quantified_2172"] == 1], "accession", None, ">=1 valid 119 ratio and >=1 PVal")
    backgrounds["BG_eligible_2076"] = (acc[acc["eligible_2076"] == 1], "accession", None, "PVal and >=1 run Total>=1.5")
    backgrounds["BG_strict_1989"] = (acc[acc["strict_1989"] == 1], "accession", None, "PVal and >=2 runs Total>=1.5")
    backgrounds["BG_complete_2007"] = (acc[acc["complete_case_119"] == 1], "accession", None, "valid 119/121 in all 3 runs")
    backgrounds["BG_gene_1917"] = (gene, "gene", None, "all uniquely mapped NCBI genes")
    backgrounds["BG_gene_eligible"] = (gene[gene["n_eligible"] >= 1], "gene", None, "genes with >=1 eligible accession")
    backgrounds["BG_gene_strict"] = (gene[gene["n_strict"] >= 1], "gene", None, "genes with >=1 strict accession")
    backgrounds["BG_gene_complete"] = (gene[gene["n_complete"] >= 1], "gene", None, "genes with >=1 complete-case accession")
    backgrounds["BG_group_2200"] = (grp, "group", None, "all identity groups")
    backgrounds["BG_group_eligible"] = (grp[grp["n_eligible"] >= 1], "group", None, "identity groups with >=1 eligible accession")
    backgrounds["BG_hist_2202"] = (hist, "gn", None, "published 2,202 unique GN strings")
    backgrounds["BG_hist_eligible"] = (hist[hist["n_eligible"] >= 1], "gn", None, "GN units with >=1 eligible accession")

    # --- background count table ---
    bg_rows = []
    for bid, (df, level, ids, definition) in backgrounds.items():
        if ids is None:
            ids = set(df["unit_id"])
        else:
            ids = set(ids)
        row = {
            "background_id": bid, "unit_type": level, "definition": definition,
            "n_units": len(df), "n_unique_ids": len(ids),
        }
        if level == "accession":
            row["C337_units"] = len(C337 & ids)
            row["C332_units"] = len(C332 & ids)
            row["C286_units"] = len(C286 & ids)
            row["missing_C337"] = len(C337 - ids)
            row["missing_C332"] = len(C332 - ids)
            row["missing_C286"] = len(C286 - ids)
        elif level == "gene":
            row["C337_units"] = len(C297_genes & ids)
            row["C332_units"] = "NA"
            row["C286_units"] = len(C286_genes & ids)
            row["missing_C337"] = len(C297_genes - ids)
            row["missing_C332"] = "NA"
            row["missing_C286"] = len(C286_genes - ids)
        elif level == "group":
            row["C337_units"] = len(C337_groups & ids)
            row["C332_units"] = "NA"
            row["C286_units"] = "NA"
            row["missing_C337"] = len(C337_groups - ids)
            row["missing_C332"] = "NA"
            row["missing_C286"] = "NA"
        else:
            row["C337_units"] = len(C337_gn & ids)
            row["C332_units"] = len(C332_locus_gn & ids)
            row["C286_units"] = len(C286_gn & ids)
            row["missing_C337"] = len(C337_gn - ids)
            row["missing_C332"] = len(C332_locus_gn - ids)
            row["missing_C286"] = len(C286_gn - ids)
        bg_rows.append(row)
    bg_counts = pd.DataFrame(bg_rows)
    write_tsv(bg_counts, RESULTS / "BACKGROUND_DEFINITION_COUNTS.tsv")

    # --- analysis specifications ---
    # (analysis_id, background_id, unit_type, candidate_id, candidate_ids, category_col)
    specs = [
        ("A01_primary_eligible_C337", "BG_eligible_2076", "accession", "C337", C337, "category"),
        ("A02_complete_C337", "BG_complete_2007", "accession", "C337", C337, "category"),
        ("A03_strict_C337", "BG_strict_1989", "accession", "C337", C337, "category"),
        ("A04_identified_C337", "BG_identified_2207", "accession", "C337", C337, "category"),
        ("A05_any_C337", "BG_any_2172", "accession", "C337", C337, "category"),
        ("A06_eligible_C332", "BG_eligible_2076", "accession", "C332", C332, "category"),
        ("A07_eligible_C286", "BG_eligible_2076", "accession", "C286_hist", C286, "category"),
        ("A08_eligible_C337_annotation_recovery", "BG_eligible_2076", "accession", "C337", C337, "category_A08"),
        ("A09_gene_eligible_C297", "BG_gene_eligible", "gene", "C297", C297_genes, "category"),
        ("A10_gene_complete_C297", "BG_gene_complete", "gene", "C297", C297_genes, "category"),
        ("A11_gene_all_C297", "BG_gene_1917", "gene", "C297", C297_genes, "category"),
        ("A12_gene_eligible_C286genes", "BG_gene_eligible", "gene", "C286_genes", C286_genes, "category"),
        ("A13_group_eligible_C337", "BG_group_eligible", "group", "C337_groups", C337_groups, "category"),
        ("A14_group_all_C337", "BG_group_2200", "group", "C337_groups", C337_groups, "category"),
        ("A15_hist_2202_C286", "BG_hist_2202", "gn", "C286_GN", C286_gn, "category"),
        ("A16_hist_2202_C337_PSGN", "BG_hist_2202", "gn", "C337_PSGN", C337_gn, "category"),
        ("A17_hist_2202_C332_locus_join", "BG_hist_2202", "gn", "C332_locus", C332_locus_gn, "category"),
        ("A18_hist_2202_C337_locus_join", "BG_hist_2202", "gn", "C337_locus", C337_locus_gn, "category"),
        ("A19_hist_eligible_C337_PSGN", "BG_hist_eligible", "gn", "C337_PSGN", C337_gn, "category"),
    ]

    grid_rows = []
    enr_rows = []
    member_rows = []
    for aid, bid, level, cid, cids, catcol in specs:
        bg_df, _lvl, _ids, _def = backgrounds[bid]
        unit_ids = set(bg_df["unit_id"])
        cids = set(cids)
        missing = cids - unit_ids
        containment = "PASS" if not missing else "FAIL"
        used = cids & unit_ids
        row = {
            "analysis_id": aid,
            "background_id": bid,
            "unit_type": level,
            "candidate_id": cid,
            "bg_n": len(bg_df),
            "candidate_n": len(used),
            "candidate_definition_n": len(cids),
            "missing_from_background_n": len(missing),
            "containment_status": containment,
            "category_column": catcol,
            "family_id": aid,
            "m": 7,
        }
        for cat in CAT_DISPLAY:
            row[f"bg_{cat}_n"] = int((bg_df[catcol] == cat).sum())
            row[f"cand_{cat}_n"] = int((bg_df.loc[bg_df["unit_id"].isin(used), catcol] == cat).sum())
        if containment == "FAIL":
            row["status"] = "FAIL_CONTAINMENT"
            row["cells_sum_status"] = "NOT_RUN"
            grid_rows.append(row)
            continue

        # statistics
        pvals = []
        cat_cache = []
        for cat in CAT_DISPLAY:
            a = int((bg_df.loc[bg_df["unit_id"].isin(used), catcol] == cat).sum())
            b = len(used) - a
            c = int((bg_df[catcol] == cat).sum()) - a
            d = len(bg_df) - len(used) - c
            catsum_ok = (a + b == len(used) and a + b + c + d == len(bg_df) and c >= 0 and d >= 0)
            empty = (a + c) == 0
            if empty:
                st = {"or_haldane": np.nan, "ci_lo": np.nan, "ci_hi": np.nan,
                      "or_fisher_mle": np.nan, "p_two_sided": 1.0}
            else:
                st = fisher_row(a, b, c, d)
            pvals.append(st["p_two_sided"])
            cat_cache.append((cat, a, b, c, d, st, catsum_ok, empty))
        qvals = bh_fdr(pvals)
        all_ok = all(x[6] for x in cat_cache)
        n_empty = sum(1 for x in cat_cache if x[7])
        row["cells_sum_status"] = "PASS" if all_ok else "FAIL"
        row["empty_category_n"] = n_empty
        row["n_testable_categories"] = 7 - n_empty
        row["status"] = "PASS" if all_ok else "FAIL_CELLS"
        for (cat, a, b, c, d, st, ok, empty), q in zip(cat_cache, qvals):
            enr_rows.append({
                "analysis_id": aid,
                "background_id": bid,
                "unit_type": level,
                "candidate_id": cid,
                "category": cat,
                "category_label": CAT_LABELS[cat],
                "bg_n": len(bg_df),
                "cand_n": len(used),
                "cell_a_candidate_in_category": a,
                "cell_b_candidate_outside": b,
                "cell_c_background_non_candidate_in_category": c,
                "cell_d_background_non_candidate_outside": d,
                "OR_haldane": st["or_haldane"],
                "ci_lo": st["ci_lo"],
                "ci_hi": st["ci_hi"],
                "OR_fisher_mle": st["or_fisher_mle"],
                "p_two_sided": st["p_two_sided"],
                "q_BH7": q,
                "family_id": aid,
                "m": 7,
                "direction": ("not_testable" if empty else
                              ("enriched" if st["or_haldane"] > 1 else
                               ("depleted" if st["or_haldane"] < 1 else "null"))),
                "interpretability": "NOT_INTERPRETABLE_EMPTY_CATEGORY" if empty else "OK",
                "cells_sum_status": "PASS" if ok else "FAIL",
                "status": "NOT_INTERPRETABLE" if empty else ("PASS" if ok else "FAIL"),
            })
        grid_rows.append(row)

        # full membership list for this analysis
        used_mask = bg_df["unit_id"].isin(used)
        for _, r in bg_df.iterrows():
            member_rows.append({
                "analysis_id": aid,
                "unit_id": r["unit_id"],
                "unit_type": level,
                "display_id": r.get("display_id", r["unit_id"]),
                "category": r[catcol],
                "is_candidate": 1 if r["unit_id"] in used else 0,
            })

    grid = pd.DataFrame(grid_rows)
    enr = pd.DataFrame(enr_rows)
    members = pd.DataFrame(member_rows)
    grid["expected_failure"] = grid["analysis_id"].map(
        lambda a: "YES_INTENTIONAL_CONTAINMENT_DEMONSTRATION" if a in {
            "A17_hist_2202_C332_locus_join", "A18_hist_2202_C337_locus_join"} else "NO"
    )
    write_tsv(grid, RESULTS / "BACKGROUND_CANDIDATE_GRID.tsv")
    write_tsv(enr, RESULTS / "ENRICHMENT_REBUILT.tsv")
    write_tsv(members, RESULTS / "ENRICHMENT_MEMBERS.tsv")

    # --- verification summary ---
    checks = []
    for _, r in grid.iterrows():
        intentional = r["expected_failure"] != "NO"
        checks.append({
            "analysis_id": r["analysis_id"],
            "check": "containment",
            "observed": r["missing_from_background_n"],
            "expected": 0,
            "status": ("EXPECTED_FAIL_CONTAINMENT" if intentional else
                       ("PASS" if r["containment_status"] == "PASS" else "FAIL")),
        })
        if intentional:
            checks.append({
                "analysis_id": r["analysis_id"],
                "check": "cells_sum",
                "observed": "SKIPPED",
                "expected": "PASS",
                "status": "SKIPPED_AFTER_EXPECTED_CONTAINMENT_FAIL",
            })
        else:
            checks.append({
                "analysis_id": r["analysis_id"],
                "check": "cells_sum",
                "observed": r["cells_sum_status"],
                "expected": "PASS",
                "status": "PASS" if r["cells_sum_status"] == "PASS" else "FAIL",
            })
        if intentional:
            checks.append({
                "analysis_id": r["analysis_id"],
                "check": "seven_categories",
                "observed": "SKIPPED",
                "expected": 7,
                "status": "SKIPPED_AFTER_EXPECTED_CONTAINMENT_FAIL",
            })
        else:
            sub = enr[enr["analysis_id"] == r["analysis_id"]]
            checks.append({
                "analysis_id": r["analysis_id"],
                "check": "seven_categories",
                "observed": len(sub),
                "expected": 7,
                "status": "PASS" if len(sub) == 7 else "FAIL",
            })
    checks_df = pd.DataFrame(checks)
    write_tsv(checks_df, RESULTS / "ENRICHMENT_VERIFICATION.tsv")

    print("backgrounds:")
    print(bg_counts.to_string(index=False))
    print("\nanalyses:")
    print(grid[["analysis_id", "bg_n", "candidate_n", "missing_from_background_n", "containment_status", "status"]].to_string(index=False))
    print("\nprimary result:")
    print(enr[enr["analysis_id"] == "A01_primary_eligible_C337"][
        ["category", "cell_a_candidate_in_category", "cell_b_candidate_outside",
         "cell_c_background_non_candidate_in_category", "cell_d_background_non_candidate_outside",
         "OR_haldane", "ci_lo", "ci_hi", "p_two_sided", "q_BH7"]
    ].to_string(index=False))
    unexpected = checks_df[~checks_df["status"].isin({
        "PASS", "EXPECTED_FAIL_CONTAINMENT", "SKIPPED_AFTER_EXPECTED_CONTAINMENT_FAIL"})]
    print("\nunexpected FAIL checks:", len(unexpected))
    if len(unexpected):
        print(unexpected.to_string(index=False))


if __name__ == "__main__":
    main()
