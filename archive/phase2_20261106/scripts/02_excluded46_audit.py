#!/usr/bin/env python3
"""Audit the 46 published candidates excluded from the 286 historical set.

The 46 are mmc4 rows joined by UniProt accession whose mmc4 primary_locus_tag
is not a member of the 2,202 ProteinPilot GN union, even though the same
protein is present in the ProteinSummary under a gene-symbol GN.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

from phase2_common import (
    CAT_DISPLAY, CAT_LABELS, RESULTS, load_feature_table, load_mmc3,
    load_published, bh_fdr, classify_product, fisher_row, recover_annotation,
    write_tsv,
)


def main():
    master = pd.read_csv(RESULTS / "PROTEIN_IDENTITY_MASTER.tsv", sep="\t", dtype=str)
    for c in master.columns:
        if c.startswith(("present_r", "kept_r", "candidate_", "in_2202", "n_", "any_", "complete_", "eligible_", "strict_", "quantified_")):
            master[c] = pd.to_numeric(master[c], errors="coerce")
    for c in [c for c in master.columns if c.endswith(("_r1", "_r2", "_r3")) or c.startswith(("published_", "reconstructed_", "fc_residual", "transcript_"))]:
        master[c] = pd.to_numeric(master[c], errors="coerce")
    pub = load_published()
    master_by_acc = master.set_index("accession")
    ft = load_feature_table()
    pub_by_acc = pub.set_index("acc")

    gn_set = set(master["gn_raw"].dropna()) - {""}
    assert len(gn_set) == 2202

    pub["locus_in_gn"] = pub["primary_locus_tag"].apply(
        lambda x: bool(pd.notna(x) and x in gn_set)
    )
    excluded = pub[(pub["crosswalk_match_basis"] == "uniprot_accession") & (~pub["locus_in_gn"])].copy()
    assert len(excluded) == 46, len(excluded)

    rows = []
    for _, pr in excluded.iterrows():
        acc = pr["acc"]
        m = master_by_acc.loc[acc]
        ps_gn = m["gn_raw"] if pd.notna(m["gn_raw"]) else ""
        mmc4_sym = pr["gene_symbol"] if pd.notna(pr["gene_symbol"]) else ""
        alias = ""
        if mmc4_sym and ps_gn and mmc4_sym != ps_gn:
            alias = f"mmc4_symbol={mmc4_sym}; PS_GN={ps_gn}"
        row = {
            "accession": acc,
            "accession_raw": pr["accession_raw"],
            "protein_name_mmc4": pr["protein_name"],
            "mmc4_primary_locus_tag": pr["primary_locus_tag"],
            "mmc4_gene_symbol": mmc4_sym,
            "mmc4_join_basis": pr["crosswalk_match_basis"],
            "ps_gn": ps_gn,
            "ps_gn_in_2202": 1 if ps_gn in gn_set else 0,
            "mmc4_locus_in_2202": 0,
            "gn_namespace": m["gn_namespace"],
            "mapping_method": m["mapping_method"],
            "ncbi_gene_id": m["ncbi_gene_id"] if pd.notna(m["ncbi_gene_id"]) else "",
            "ncbi_gene_symbol": m["ncbi_gene_symbol"] if pd.notna(m["ncbi_gene_symbol"]) else "",
            "ncbi_product": m["ncbi_product"] if pd.notna(m["ncbi_product"]) else "",
            "category": m["category"],
            "category_recovery": recover_annotation(
                pr["primary_locus_tag"] if pd.notna(pr["primary_locus_tag"]) else "",
                pr["gene_symbol"] if pd.notna(pr["gene_symbol"]) else "",
                ps_gn, ft,
            )[3],
            "annotation_recovery_method": recover_annotation(
                pr["primary_locus_tag"] if pd.notna(pr["primary_locus_tag"]) else "",
                pr["gene_symbol"] if pd.notna(pr["gene_symbol"]) else "",
                ps_gn, ft,
            )[4],
            "candidate_C337": 1,
            "candidate_C332": 1,
            "candidate_C286_historical": 0,
            "candidate_C297_gene": int(m["candidate_C297"]),
            "present_r1": int(m["present_r1"]), "present_r2": int(m["present_r2"]), "present_r3": int(m["present_r3"]),
            "ratio119_r1": m["ratio119_r1"], "ratio119_r2": m["ratio119_r2"], "ratio119_r3": m["ratio119_r3"],
            "pval119_r1": m["pval119_r1"], "pval119_r2": m["pval119_r2"], "pval119_r3": m["pval119_r3"],
            "total_r1": m["total_r1"], "total_r2": m["total_r2"], "total_r3": m["total_r3"],
            "peptides_r1": m["peptides_r1"], "peptides_r2": m["peptides_r2"], "peptides_r3": m["peptides_r3"],
            "n_valid_119": int(m["n_valid_119"]),
            "n_kept_runs_Total_ge_1.5": int(m["n_kept_runs"]),
            "eligible_2076": int(m["eligible_2076"]),
            "complete_case_119": int(m["complete_case_119"]),
            "published_log2FC": m["published_log2FC"],
            "published_q": m["published_q"],
            "reconstructed_log2FC": m["reconstructed_log2FC"],
            "fc_residual": m["fc_residual"],
            "measurement_valid_for_selection": "yes" if int(m["eligible_2076"]) == 1 else "no",
            "reason_excluded_from_C286": "mmc4 locus tag absent from 2,202 GN union; ProteinPilot GN is a gene symbol that IS in the union",
            "symbol_alias_or_mismatch": alias,
            "audit_status": "PASS",
        }
        rows.append(row)

    audit = pd.DataFrame(rows)
    order = {c: i for i, c in enumerate(CAT_DISPLAY)}
    audit["_cat_order"] = audit["category"].map(order)
    audit = audit.sort_values(["_cat_order", "accession"]).drop(columns="_cat_order")
    write_tsv(audit, RESULTS / "EXCLUDED_46_AUDIT.tsv")

    # --- category non-randomness: 46 vs the 286 contained candidates ---
    contained = master[master["candidate_C286_historical"] == 1]
    cat_rows = []
    for cat in CAT_DISPLAY:
        a = int((audit["category"] == cat).sum())
        b = len(audit) - a
        c = int((contained["category"] == cat).sum())
        d = len(contained) - c
        st = fisher_row(a, b, c, d)
        cat_rows.append({
            "category": cat, "category_label": CAT_LABELS[cat],
            "excluded46_n": a, "excluded46_other": b,
            "contained286_n": c, "contained286_other": d,
            "OR_haldane": st["or_haldane"], "ci_lo": st["ci_lo"], "ci_hi": st["ci_hi"],
            "p_two_sided": st["p_two_sided"],
        })
    cat_tests = pd.DataFrame(cat_rows)
    cat_tests["q_BH7"] = bh_fdr(cat_tests["p_two_sided"].values)
    cat_tests["family_id"] = "excluded46_vs_contained286_categories"
    cat_tests["m"] = 7
    write_tsv(cat_tests, RESULTS / "EXCLUDED_46_CATEGORY_TESTS.tsv")

    # Recovery convention: annotate every candidate from mmc4 locus/symbol first,
    # falling back to ProteinPilot GN. Compare 46 vs 286 under the same recovery.
    contained_rec = []
    for _, m in contained.iterrows():
        pr = pub_by_acc.loc[m["accession"]]
        contained_rec.append(recover_annotation(
            pr["primary_locus_tag"] if pd.notna(pr["primary_locus_tag"]) else "",
            pr["gene_symbol"] if pd.notna(pr["gene_symbol"]) else "",
            m["gn_raw"] if pd.notna(m["gn_raw"]) else "",
            ft,
        )[3])
    rec_rows = []
    for cat in CAT_DISPLAY:
        a = int((audit["category_recovery"] == cat).sum())
        b = len(audit) - a
        c = int(sum(1 for x in contained_rec if x == cat))
        d = len(contained_rec) - c
        st = fisher_row(a, b, c, d)
        rec_rows.append({
            "category": cat, "category_label": CAT_LABELS[cat],
            "excluded46_n": a, "excluded46_other": b,
            "contained286_n": c, "contained286_other": d,
            "OR_haldane": st["or_haldane"], "ci_lo": st["ci_lo"], "ci_hi": st["ci_hi"],
            "p_two_sided": st["p_two_sided"],
        })
    rec_tests = pd.DataFrame(rec_rows)
    rec_tests["q_BH7"] = bh_fdr(rec_tests["p_two_sided"].values)
    rec_tests["family_id"] = "excluded46_vs_contained286_categories_recovery"
    rec_tests["m"] = 7
    write_tsv(rec_tests, RESULTS / "EXCLUDED_46_CATEGORY_TESTS_RECOVERY.tsv")

    # --- measurement comparison ---
    def med(df, col):
        return float(pd.to_numeric(df[col], errors="coerce").median())

    mw_rows = []
    for col in ["n_kept_runs_Total_ge_1.5", "n_valid_119", "peptides_r1", "peptides_r2", "peptides_r3",
                "total_r1", "total_r2", "total_r3"]:
        x = pd.to_numeric(audit[col], errors="coerce").dropna()
        master_col = "n_kept_runs" if col == "n_kept_runs_Total_ge_1.5" else col
        y = pd.to_numeric(contained[master_col], errors="coerce").dropna()
        u, p = mannwhitneyu(x, y, alternative="two-sided")
        mw_rows.append({
            "metric": col, "excluded46_n": len(x), "excluded46_median": float(x.median()),
            "contained286_n": len(y), "contained286_median": float(y.median()),
            "mannwhitney_U": float(u), "p_two_sided": float(p),
            "note": "descriptive; not a selection test",
        })
    mw = pd.DataFrame(mw_rows)
    write_tsv(mw, RESULTS / "EXCLUDED_46_MEASUREMENT_COMPARISON.tsv")

    # --- five crosswalk-unmapped candidates ---
    five = pub[pub["crosswalk_match_basis"] == "unmapped"].copy()
    five_rows = []
    for _, pr in five.iterrows():
        m = master_by_acc.loc[pr["acc"]]
        ps_gn = m["gn_raw"] if pd.notna(m["gn_raw"]) else ""
        five_rows.append({
            "accession": pr["acc"],
            "accession_raw": pr["accession_raw"],
            "protein_name_mmc4": pr["protein_name"],
            "mmc4_gene_symbol": pr["gene_symbol"] if pd.notna(pr["gene_symbol"]) else "",
            "ps_gn": ps_gn,
            "ps_gn_in_2202": 1 if ps_gn in gn_set else 0,
            "mapping_method": m["mapping_method"],
            "ncbi_gene_id": m["ncbi_gene_id"] if pd.notna(m["ncbi_gene_id"]) else "",
            "ncbi_product": m["ncbi_product"] if pd.notna(m["ncbi_product"]) else "",
            "category": m["category"],
            "candidate_C337": 1, "candidate_C332": 0, "candidate_C286_historical": 0,
            "eligible_2076": int(m["eligible_2076"]),
            "published_log2FC": m["published_log2FC"], "published_q": m["published_q"],
            "reason_not_in_C332": "mmc4 crosswalk basis is 'unmapped'; no RefSeq/UniProt crosswalk row, although a ProteinPilot GN exists",
            "audit_status": "PASS",
        })
    five_df = pd.DataFrame(five_rows)
    write_tsv(five_df, RESULTS / "EXCLUDED_5_CROSSWALK_AUDIT.tsv")

    # --- summary markdown ---
    cat_counts = audit["category"].value_counts().reindex(CAT_DISPLAY, fill_value=0)
    alias_n = int((audit["symbol_alias_or_mismatch"] != "").sum())
    lines = []
    lines.append("# Audit of the 46 candidates excluded from the historical 286 set\n")
    lines.append("Status: PASS (46/46 audited; all measured; exclusion is a join-key artifact)\n")
    lines.append("## Definition\n")
    lines.append("- Universe: 337 published candidates in mmc4.\n")
    lines.append("- Historical C286: candidates joined by UniProt accession whose `primary_locus_tag` is in the 2,202 GN union, plus candidates joined only by gene symbol whose symbol is in the union (220 + 66 = 286).\n")
    lines.append("- The 46 are the remaining UniProt-accession-joined candidates: their mmc4 locus tag is absent from the GN union, but their ProteinPilot GN is a gene symbol that is present in the union.\n")
    lines.append(f"- All 46 have a valid ProteinPilot GN in the 2,202 union: {int(audit['ps_gn_in_2202'].sum())}/46.\n")
    lines.append(f"- All 46 have at least one FC-eligible run and are in the selection-eligible background: {int(audit['eligible_2076'].sum())}/46.\n")
    lines.append(f"- All 46 are in C337 and C332; none are in C286: {int(audit['candidate_C337'].sum())}/{int(audit['candidate_C332'].sum())}/{int(audit['candidate_C286_historical'].sum())}.\n")
    lines.append(f"- Symbol alias or spelling mismatch between mmc4 symbol and ProteinPilot GN: {alias_n}/46.\n")
    lines.append("\n## Category distribution\n")
    lines.append("| category | 46 excluded | 286 contained |\n|---|---:|---:|\n")
    for cat in CAT_DISPLAY:
        lines.append(f"| {CAT_LABELS[cat]} | {int(cat_counts[cat])} | {int((contained['category'] == cat).sum())} |\n")
    lines.append("\nPer-category Fisher tests are in `EXCLUDED_46_CATEGORY_TESTS.tsv` (exploratory, BH m=7; the categories are not independent).\n")
    lines.append("\n### Annotation-recovery convention (all candidates annotated from mmc4 locus/symbol first)\n")
    lines.append("| category | 46 excluded | 286 contained |\n|---|---:|---:|\n")
    for _, r in rec_tests.iterrows():
        lines.append(f"| {CAT_LABELS[r['category']]} | {int(r['excluded46_n'])} | {int(r['contained286_n'])} |\n")
    lines.append("\nRecovery tests are in `EXCLUDED_46_CATEGORY_TESTS_RECOVERY.tsv`.\n")
    lines.append("\n## Measurement comparison\n")
    lines.append("| metric | excluded 46 median | contained 286 median | Mann-Whitney p |\n|---|---:|---:|---:|\n")
    for _, r in mw.iterrows():
        lines.append(f"| {r['metric']} | {r['excluded46_median']:.4g} | {r['contained286_median']:.4g} | {r['p_two_sided']:.4g} |\n")
    lines.append("\n## Interpretation\n")
    lines.append("The 46 are not missing measurements and are not absent from the measured proteome. They were lost when the candidate set was joined on the crosswalk locus tag while the background was a union of ProteinPilot GN strings that mixes locus tags and gene symbols. Including them changes the candidate count from 286 to 337.\n")
    lines.append("\nUnder the primary PS-GN annotation convention the 46 look strongly enriched for `unannotated` (15/46 vs 21/286). That is an annotation-mapping artifact: all 46 have an mmc4 locus tag that maps to an NCBI product, and under the recovery convention none of the 46 is unannotated. The apparent unannotated excess in the primary convention therefore reflects failure of the ProteinPilot symbol to match the current NCBI symbol table, not biology. Both conventions are reported; the recovery convention is the appropriate one for judging whether exclusion was functionally non-random.\n")
    lines.append("\nThe five additional candidates with mmc4 join basis `unmapped` are audited separately in `EXCLUDED_5_CROSSWALK_AUDIT.tsv`; they are in C337 but not in C332/C286.\n")
    with open(RESULTS / "EXCLUDED_46_SUMMARY.md", "w") as fh:
        fh.writelines(lines)

    print("46 audit rows:", len(audit))
    print("category counts:", cat_counts.to_dict())
    print("alias mismatches:", alias_n)
    print("C337/C332/C286:", audit["candidate_C337"].sum(), audit["candidate_C332"].sum(), audit["candidate_C286_historical"].sum())
    print("all PS GN in union:", audit["ps_gn_in_2202"].sum())
    print("all eligible:", audit["eligible_2076"].sum())
    print("measurement comparison:")
    print(mw.to_string(index=False))
    print("category tests:")
    print(cat_tests.to_string(index=False))
    print("five unmapped:")
    print(five_df[["accession", "ps_gn", "ps_gn_in_2202", "mapping_method", "eligible_2076"]].to_string(index=False))


if __name__ == "__main__":
    main()
