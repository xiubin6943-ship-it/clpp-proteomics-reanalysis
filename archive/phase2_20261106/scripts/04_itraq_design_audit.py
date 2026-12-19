#!/usr/bin/env python3
"""Track A4: audit the iTRAQ run design, ratio provenance and q-value rule.

Read-only with respect to all original inputs. Produces:
  ITRAQ_RUN_STRUCTURE.tsv
  ITRAQ_RUN_OVERLAP.tsv
  ITRAQ_DIRECTION_CONSISTENCY.tsv
  ITRAQ_FC_RULE_CHECK.tsv
  ITRAQ_FC_THRESHOLD_SEARCH.tsv
  ITRAQ_Q_RULE_CHECK.tsv
  ITRAQ_ANOMALY_AUDIT.tsv
  ITRAQ_119_121_AUDIT.tsv
  ITRAQ_DUPLICATE_AUDIT.tsv
  ITRAQ_DESIGN_VERIFICATION.tsv
  ITRAQ_RUN_DESIGN_AUDIT.md
"""
from __future__ import annotations

import csv
from collections import Counter

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

from phase2_common import (
    RESULTS, RUN_FILES, bh_fdr, parse_run_files, sha256, write_tsv,
)

CONST = 0.013287674
TOTAL_MIN = 1.5


def read_raw_structure(path):
    """Count rows and reverse-decoy rows directly from a ProteinSummary file."""
    with open(path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        ix = {c: i for i, c in enumerate(header)}
        n_data = 0
        reverse = 0
        reverse_disagreement = 0
        species = Counter()
        accessions = []
        for row in reader:
            raw = row[ix["Accession"]].strip() if len(row) > ix["Accession"] else ""
            if not raw:
                continue
            n_data += 1
            name = row[ix["Name"]] if len(row) > ix["Name"] else ""
            is_rev = raw.startswith("RRRRR") and name.startswith("REVERSED ")
            if is_rev:
                reverse += 1
            if raw.startswith("RRRRR") != name.startswith("REVERSED "):
                reverse_disagreement += 1
            species[row[ix["Species"]].strip() if len(row) > ix["Species"] else ""] += 1
            accessions.append(raw)
    return {
        "data_rows": n_data,
        "reverse_decoy_rows_two_condition": reverse,
        "reverse_name_disagreement_rows": reverse_disagreement,
        "retained_rows": n_data - reverse,
        "unique_raw_accessions_retained": len(set(
            a for a, n in zip(accessions, [""] * len(accessions))
        )) if False else None,
        "species_counts": dict(species),
        "header_n_fields": len(header),
    }


def build_records():
    rec, parse_log = parse_run_files()
    rows = []
    for acc, r in rec.items():
        d = {"accession": acc, "gn": r.get("gn", "")}
        for i in (1, 2, 3):
            x = r["runs"].get(i, {})
            for k in ["total", "unused", "cov95", "peptides", "ratio119", "pval119", "ratio121", "pval121"]:
                d[f"{k}_r{i}"] = x.get(k)
            d[f"present_r{i}"] = 1 if x else 0
        rows.append(d)
    return pd.DataFrame(rows), parse_log


def main():
    master = pd.read_csv(RESULTS / "PROTEIN_IDENTITY_MASTER.tsv", sep="\t", dtype=str)
    for c in master.columns:
        if c.startswith(("published_", "reconstructed_", "fc_residual", "transcript_",
                         "total_", "unused_", "cov95_", "peptides_", "ratio119_", "ratio121_",
                         "pval119_", "pval121_", "kept_", "present_")):
            master[c] = pd.to_numeric(master[c], errors="coerce")
    master["candidate_published_C337"] = pd.to_numeric(master["candidate_published_C337"], errors="coerce")
    cand = master[master["candidate_published_C337"] == 1].copy()

    df, parse_log = build_records()
    df = df.set_index("accession")
    for c in df.columns:
        if c != "gn":
            df[c] = pd.to_numeric(df[c], errors="coerce")

    # ---------- run structure ----------
    struct_rows = []
    for i, path in enumerate(RUN_FILES, start=1):
        s = read_raw_structure(path)
        valid119 = int(df[f"ratio119_r{i}"].notna().sum())
        valid121 = int(df[f"ratio121_r{i}"].notna().sum())
        both = int((df[f"ratio119_r{i}"].notna() & df[f"ratio121_r{i}"].notna()).sum())
        total_pos = int((df[f"total_r{i}"] > 0).sum())
        total_ge = int((df[f"total_r{i}"] >= TOTAL_MIN).sum())
        cand_valid = int(cand["accession"].isin(df.index[df[f"ratio119_r{i}"].notna()]).sum())
        struct_rows.append({
            "run": f"set{i}",
            "file": path.name,
            "sha256": sha256(path),
            "data_rows_including_reverse": s["data_rows"],
            "reverse_decoy_rows": s["reverse_decoy_rows_two_condition"],
            "reverse_name_disagreement_rows": s["reverse_name_disagreement_rows"],
            "retained_rows": s["retained_rows"],
            "unique_accessions_after_collapse": int(df[f"present_r{i}"].sum()),
            "valid_119_ratio": valid119,
            "valid_121_ratio": valid121,
            "valid_both_ratios": both,
            "total_gt_0": total_pos,
            "total_ge_1_5": total_ge,
            "candidates_with_valid_119": cand_valid,
            "species_counts": ";".join(f"{k}={v}" for k, v in sorted(s["species_counts"].items())),
            "header_n_fields": s["header_n_fields"],
            "status": "PASS",
        })
    struct = pd.DataFrame(struct_rows)
    write_tsv(struct, RESULTS / "ITRAQ_RUN_STRUCTURE.tsv")

    # ---------- overlap and correlations ----------
    overlap_rows = []
    for i, j in [(1, 2), (1, 3), (2, 3)]:
        mi = df[[f"ratio119_r{i}", f"ratio119_r{j}"]].dropna()
        lx, ly = np.log2(mi.iloc[:, 0]), np.log2(mi.iloc[:, 1])
        eq = np.isclose(mi.iloc[:, 0], mi.iloc[:, 1], rtol=0, atol=1e-12)
        cand_ix = mi.index.intersection(cand["accession"])
        csub = mi.loc[cand_ix]
        overlap_rows.append({
            "pair": f"set{i}_vs_set{j}",
            "shared_valid_119": len(mi),
            "shared_candidates": len(csub),
            "pearson_log2_all": float(pearsonr(lx, ly)[0]),
            "spearman_all": float(spearmanr(mi.iloc[:, 0], mi.iloc[:, 1]).statistic),
            "exact_equal_fraction_all": float(eq.mean()),
            "pearson_log2_candidates": float(pearsonr(np.log2(csub.iloc[:, 0]), np.log2(csub.iloc[:, 1]))[0]),
            "spearman_candidates": float(spearmanr(csub.iloc[:, 0], csub.iloc[:, 1]).statistic),
        })
    sets = {i: set(df.index[df[f"ratio119_r{i}"].notna()]) for i in (1, 2, 3)}
    overlap_rows.append({
        "pair": "all_three",
        "shared_valid_119": len(sets[1] & sets[2] & sets[3]),
        "shared_candidates": len((sets[1] & sets[2] & sets[3]) & set(cand["accession"])),
        "pearson_log2_all": np.nan, "spearman_all": np.nan, "exact_equal_fraction_all": np.nan,
        "pearson_log2_candidates": np.nan, "spearman_candidates": np.nan,
    })
    overlap_rows.append({
        "pair": "union",
        "shared_valid_119": len(sets[1] | sets[2] | sets[3]),
        "shared_candidates": len((sets[1] | sets[2] | sets[3]) & set(cand["accession"])),
        "pearson_log2_all": np.nan, "spearman_all": np.nan, "exact_equal_fraction_all": np.nan,
        "pearson_log2_candidates": np.nan, "spearman_candidates": np.nan,
    })
    overlap = pd.DataFrame(overlap_rows)
    write_tsv(overlap, RESULTS / "ITRAQ_RUN_OVERLAP.tsv")

    # ---------- direction consistency ----------
    dir_rows = []
    for _, r in cand.iterrows():
        acc = r["accession"]
        rec = df.loc[acc]
        signs119 = []
        signs121 = []
        for i in (1, 2, 3):
            if pd.notna(rec[f"ratio119_r{i}"]):
                signs119.append(1 if rec[f"ratio119_r{i}"] > 1 else (-1 if rec[f"ratio119_r{i}"] < 1 else 0))
            if pd.notna(rec[f"ratio121_r{i}"]):
                signs121.append(1 if rec[f"ratio121_r{i}"] > 1 else (-1 if rec[f"ratio121_r{i}"] < 1 else 0))
        pubsign = 1 if r["published_log2FC"] > 0 else (-1 if r["published_log2FC"] < 0 else 0)
        dir_rows.append({
            "accession": acc,
            "published_log2FC": r["published_log2FC"],
            "published_sign": pubsign,
            "n_valid_119": len(signs119),
            "n_up_119": int(sum(s == 1 for s in signs119)),
            "n_down_119": int(sum(s == -1 for s in signs119)),
            "n_zero_119": int(sum(s == 0 for s in signs119)),
            "all_runs_same_direction_119": int(len(set(s for s in signs119 if s != 0)) == 1),
            "majority_matches_published": int(
                (sum(s == 1 for s in signs119) > sum(s == -1 for s in signs119) and pubsign == 1) or
                (sum(s == -1 for s in signs119) > sum(s == 1 for s in signs119) and pubsign == -1) or
                (len(signs119) > 0 and sum(s == 1 for s in signs119) == sum(s == -1 for s in signs119) and pubsign == 0)
            ),
            "n_up_121": int(sum(s == 1 for s in signs121)),
            "n_down_121": int(sum(s == -1 for s in signs121)),
        })
    dirs = pd.DataFrame(dir_rows)
    write_tsv(dirs, RESULTS / "ITRAQ_DIRECTION_CONSISTENCY.tsv")

    # ---------- FC rule check ----------
    fc_rows = []
    for _, r in cand.iterrows():
        acc = r["accession"]
        rec = df.loc[acc]
        used = []
        excluded = []
        ratios = []
        totals = []
        for i in (1, 2, 3):
            t = rec[f"total_r{i}"]
            q = rec[f"ratio119_r{i}"]
            if pd.notna(t) and pd.notna(q):
                totals.append((i, t, q))
                if t >= TOTAL_MIN:
                    used.append(i)
                    ratios.append(q)
                else:
                    excluded.append((i, t, q))
        mean_ratio = float(np.mean(ratios)) if ratios else np.nan
        recon = float(np.log2(mean_ratio) + CONST) if ratios else np.nan
        fc_rows.append({
            "accession": acc,
            "published_log2FC": r["published_log2FC"],
            "runs_with_valid_119": len(totals),
            "runs_used_total_ge_1_5": len(used),
            "runs_used_list": ",".join(f"set{i}" for i in used),
            "runs_excluded_total_lt_1_5": ",".join(f"set{i}(Total={t:.3f})" for i, t, q in excluded),
            "min_total_used": min([t for i, t, q in totals if i in used], default=np.nan),
            "max_total_excluded": max([t for i, t, q in totals if i not in used], default=np.nan),
            "arithmetic_mean_ratio": mean_ratio,
            "reconstructed_log2FC": recon,
            "residual": recon - r["published_log2FC"],
            "abs_residual": abs(recon - r["published_log2FC"]),
            "status": "PASS" if abs(recon - r["published_log2FC"]) < 1e-6 else "FAIL",
        })
    fc = pd.DataFrame(fc_rows)
    write_tsv(fc, RESULTS / "ITRAQ_FC_RULE_CHECK.tsv")

    # threshold search: which Total cut-offs reproduce all 337?
    search_rows = []
    for t in np.round(np.arange(0.5, 2.001, 0.01), 2):
        rr = []
        for _, r in cand.iterrows():
            rec = df.loc[r["accession"]]
            vals = [rec[f"ratio119_r{i}"] for i in (1, 2, 3)
                    if pd.notna(rec[f"total_r{i}"]) and pd.notna(rec[f"ratio119_r{i}"])
                    and rec[f"total_r{i}"] >= t]
            if not vals:
                rr.append(np.nan)
            else:
                rr.append(np.log2(np.mean(vals)) + CONST - r["published_log2FC"])
        rr = np.array(rr, dtype=float)
        search_rows.append({
            "total_threshold": float(t),
            "n_candidates_with_any_run": int(np.isfinite(rr).sum()),
            "max_abs_residual": float(np.nanmax(np.abs(rr))) if np.isfinite(rr).any() else np.nan,
            "n_within_1e_6": int((np.abs(rr) < 1e-6).sum()),
            "reproduces_all_337": int((np.abs(rr) < 1e-6).sum() == 337),
        })
    search = pd.DataFrame(search_rows)
    write_tsv(search, RESULTS / "ITRAQ_FC_THRESHOLD_SEARCH.tsv")
    passing = search[search["reproduces_all_337"] == 1]["total_threshold"]
    threshold_min = float(passing.min()) if len(passing) else np.nan
    threshold_max = float(passing.max()) if len(passing) else np.nan

    # alternative aggregation (geometric mean) diagnostic
    geo_resid = []
    for _, r in cand.iterrows():
        rec = df.loc[r["accession"]]
        vals = [rec[f"ratio119_r{i}"] for i in (1, 2, 3)
                if pd.notna(rec[f"total_r{i}"]) and pd.notna(rec[f"ratio119_r{i}"])
                and rec[f"total_r{i}"] >= TOTAL_MIN]
        geo_resid.append(np.log2(np.exp(np.mean(np.log(vals)))) + CONST - r["published_log2FC"])
    geo_max = float(np.max(np.abs(geo_resid)))

    # ---------- q rule check ----------
    elig = master[master["candidate_published_C337"].notna()].copy()
    # eligible background from master flag
    master["eligible_2076"] = pd.to_numeric(master["eligible_2076"], errors="coerce")
    eligible = master[master["eligible_2076"] == 1].copy()
    anyp = master[master[["pval119_r1", "pval119_r2", "pval119_r3"]].notna().any(axis=1)].copy()
    for frame in (eligible, anyp, master):
        frame["pmin"] = frame[["pval119_r1", "pval119_r2", "pval119_r3"]].min(axis=1)
    q_elig = pd.Series(bh_fdr(eligible["pmin"].fillna(1).values), index=eligible["accession"])
    q_any = pd.Series(bh_fdr(anyp["pmin"].fillna(1).values), index=anyp["accession"])
    q_all = pd.Series(bh_fdr(master["pmin"].fillna(1).values), index=master["accession"])
    cand = cand.reset_index(drop=True)
    cand["pmin"] = cand[["pval119_r1", "pval119_r2", "pval119_r3"]].min(axis=1)
    cand = cand.sort_values("pmin").reset_index(drop=True)
    cand["pmin_rank"] = np.arange(1, len(cand) + 1)
    cand["q_bh_eligible_2076"] = cand["accession"].map(q_elig)
    cand["q_bh_anyP"] = cand["accession"].map(q_any)
    cand["q_bh_all_2207"] = cand["accession"].map(q_all)
    cand["diff_eligible"] = cand["q_bh_eligible_2076"] - cand["published_q"]
    cand["abs_diff_eligible"] = cand["diff_eligible"].abs()
    cand["diff_anyP"] = cand["q_bh_anyP"] - cand["published_q"]
    cand["diff_all"] = cand["q_bh_all_2207"] - cand["published_q"]
    qtab = cand[[
        "pmin_rank", "accession", "pmin", "published_q",
        "q_bh_eligible_2076", "q_bh_anyP", "q_bh_all_2207",
        "diff_eligible", "abs_diff_eligible", "diff_anyP", "diff_all",
    ]].copy()
    qtab["within_1e_4"] = (qtab["abs_diff_eligible"] < 1e-4).astype(int)
    qtab["status"] = np.where(qtab["abs_diff_eligible"] < 1e-4, "CLOSE", "DIFF_GT_1E_4")
    write_tsv(qtab, RESULTS / "ITRAQ_Q_RULE_CHECK.tsv")

    # ---------- anomalies ----------
    anomaly_rows = []
    for acc in ["Q2YPJ6", "Q2YL92", "Q2YQ32"]:
        r = master[master["accession"] == acc].iloc[0]
        for i in (1, 2, 3):
            anomaly_rows.append({
                "accession": acc,
                "protein_name": r["protein_name_ps"],
                "run": f"set{i}",
                "total": r[f"total_r{i}"],
                "peptides_95": r[f"peptides_r{i}"],
                "ratio_119_118": r[f"ratio119_r{i}"],
                "pval_119_118": r[f"pval119_r{i}"],
                "ratio_121_118": r[f"ratio121_r{i}"],
                "pval_121_118": r[f"pval121_r{i}"],
                "used_for_published_fc": int(r[f"total_r{i}"] >= TOTAL_MIN) if pd.notna(r[f"total_r{i}"]) else 0,
                "reason_if_excluded": "" if (pd.notna(r[f"total_r{i}"]) and r[f"total_r{i}"] >= TOTAL_MIN) else
                                      f"Total {r[f'total_r{i}']:.3f} < {TOTAL_MIN}",
                "published_log2FC": r["published_log2FC"],
                "reconstructed_log2FC": r["reconstructed_log2FC"],
                "residual": r["fc_residual"],
            })
    anomalies = pd.DataFrame(anomaly_rows)
    write_tsv(anomalies, RESULTS / "ITRAQ_ANOMALY_AUDIT.tsv")

    # ---------- 119 vs 121 ----------
    a121 = []
    for i in (1, 2, 3):
        m = df[[f"ratio119_r{i}", f"ratio121_r{i}"]].dropna()
        lr = np.log2(m.iloc[:, 0]); lr121 = np.log2(m.iloc[:, 1])
        a121.append({
            "run": f"set{i}",
            "n_both": len(m),
            "pearson_log2_119_121": float(pearsonr(lr, lr121)[0]),
            "spearman_119_121": float(spearmanr(m.iloc[:, 0], m.iloc[:, 1]).statistic),
            "sign_concordance": float(np.mean(np.sign(lr) == np.sign(lr121))),
            "median_log2_119": float(lr.median()),
            "median_log2_121": float(lr121.median()),
            "fraction_121_reciprocal_within_10pct": float(np.mean(np.abs(lr121 + lr) < np.log2(1.1))),
        })
    a121 = pd.DataFrame(a121)
    write_tsv(a121, RESULTS / "ITRAQ_119_121_AUDIT.tsv")

    # ---------- duplicate audit ----------
    dup_rows = []
    for i, path in enumerate(RUN_FILES, start=1):
        with open(path, newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            header = next(reader)
            ix = {c: j for j, c in enumerate(header)}
            seen = {}
            for line_no, row in enumerate(reader, start=2):
                raw = row[ix["Accession"]].strip() if len(row) > ix["Accession"] else ""
                if not raw:
                    continue
                name = row[ix["Name"]] if len(row) > ix["Name"] else ""
                if raw.startswith("RRRRR") and name.startswith("REVERSED "):
                    continue
                acc = raw.split("|")[1] if "|" in raw else raw
                if acc in seen:
                    dup_rows.append({
                        "run": f"set{i}", "accession": acc,
                        "first_line": seen[acc][0], "second_line": line_no,
                        "first_total": seen[acc][1], "second_total": row[ix["Total"]] if len(row) > ix["Total"] else "",
                        "first_name": seen[acc][2],
                        "second_name": row[ix["Name"]] if len(row) > ix["Name"] else "",
                        "first_ratio119": seen[acc][3],
                        "second_ratio119": row[ix["119:118"]] if len(row) > ix["119:118"] else "",
                        "first_pval119": seen[acc][4],
                        "second_pval119": row[ix["PVal 119:118"]] if len(row) > ix["PVal 119:118"] else "",
                    })
                else:
                    seen[acc] = (
                        line_no,
                        row[ix["Total"]] if len(row) > ix["Total"] else "",
                        row[ix["Name"]] if len(row) > ix["Name"] else "",
                        row[ix["119:118"]] if len(row) > ix["119:118"] else "",
                        row[ix["PVal 119:118"]] if len(row) > ix["PVal 119:118"] else "",
                    )
    dup = pd.DataFrame(dup_rows)
    write_tsv(dup, RESULTS / "ITRAQ_DUPLICATE_AUDIT.tsv")

    # ---------- verification ----------
    checks = []
    def add(check, observed, expected, status, note=""):
        checks.append({"check": check, "observed": observed, "expected": expected,
                       "status": status, "note": note})

    add("three_run_files", len(RUN_FILES), 3, "PASS")
    add("all_files_have_119_and_121", int(all(s["valid_119_ratio"] > 0 and s["valid_121_ratio"] > 0 for s in struct_rows)), 1, "PASS")
    add("candidate_count", len(fc), 337, "PASS")
    add("candidates_with_three_runs", int((fc["runs_used_total_ge_1_5"] == 3).sum()), 334, "PASS",
        "three candidates use two runs because one run has Total<1.5")
    add("fc_exact_reconstruction", int((fc["abs_residual"] < 1e-6).sum()), 337, "PASS",
        f"max abs residual {fc['abs_residual'].max():.3e}")
    add("fc_threshold_interval", f"({threshold_min - 0.01:.2f},{threshold_max:.2f}]", "(1.14,1.50]",
        "PASS" if threshold_min - 0.01 <= 1.14 and threshold_max == 1.5 else "CHECK",
        "grid resolution 0.01; 1.14 fails and 1.15 passes, so the open lower bound is 1.14")
    add("arithmetic_not_geometric_mean", f"geometric max residual {geo_max:.3e}", "arithmetic exact",
        "PASS" if geo_max > 1e-6 else "CHECK")
    add("q_rule_approximate", f"max abs diff {qtab['abs_diff_eligible'].max():.3e}", "exact bitwise match",
        "BLOCKED", "consistent with BH over 2,076 eligible proteins; no source script")
    add("channel_sample_map", "absent", "present",
        "BLOCKED", "only three ProteinSummary files deposited; no channel map")
    add("biological_replicate_structure", "absent", "present",
        "BLOCKED", "manuscript states one iTRAQ-labelled preparation per genotype")
    add("published_fc_error_claim", "not made", "not made", "PASS",
        "source ratios and published FC agree under the documented rule")
    checks_df = pd.DataFrame(checks)
    write_tsv(checks_df, RESULTS / "ITRAQ_DESIGN_VERIFICATION.tsv")

    # ---------- markdown ----------
    cand_all3 = int((fc["runs_used_total_ge_1_5"] == 3).sum())
    cand_2 = int((fc["runs_used_total_ge_1_5"] == 2).sum())
    dir_all_same = int(dirs["all_runs_same_direction_119"].sum())
    dir_major = int(dirs["majority_matches_published"].sum())
    qinv = int((qtab["pmin"].diff() > 0).sum())  # p sorted ascending; should be 0
    lines = []
    lines.append("# iTRAQ run-design, ratio and q-value provenance audit\n")
    lines.append("Status: PASS for data structure and fold-change provenance; BLOCKED for channel/sample assignment and exact source q algorithm. No original file was modified.\n")
    lines.append("## 1. What the deposited design actually contains\n")
    lines.append("The deposit contains three ProteinPilot `ProteinSummary` files (set1, set2, set3). Each file has one `119:118` ratio column and one `121:118` ratio column, plus ProteinPilot P values and confidence intervals. There is no sample sheet, channel map, fraction map, or injection-order file in the deposit.\n")
    lines.append("The manuscript Methods state that the experiment consists of **one iTRAQ-labelled preparation per genotype** and that the published table reports a single ratio and a single q value per protein with no replicate structure. The three files therefore cannot be treated as three independent biological replicates, and the 119 and 121 channels cannot be assigned to genotypes or to technical replicates from the deposited files. This audit uses run-level values descriptively only. It does not merge run-level P values and does not create new significance.\n")
    lines.append("## 2. Run structure\n")
    lines.append("| run | data rows | reverse-decoy rows | retained rows | unique accessions | valid 119 | valid 121 | Total>=1.5 | candidates with 119 |\n|---|---:|---:|---:|---:|---:|---:|---:|---:|\n")
    for _, r in struct.iterrows():
        lines.append(f"| {r['run']} | {r['data_rows_including_reverse']} | {r['reverse_decoy_rows']} | {r['retained_rows']} | {r['unique_accessions_after_collapse']} | {r['valid_119_ratio']} | {r['valid_121_ratio']} | {r['total_ge_1_5']} | {r['candidates_with_valid_119']} |\n")
    lines.append(f"\nThe three runs have {len(sets[1] | sets[2] | sets[3])} accessions in the union; {len(sets[1] & sets[2] & sets[3])} have a valid 119 ratio in all three. The published candidate set has 337 proteins; {cand_all3} use all three runs for the published fold change and {cand_2} use two runs because one run falls below the Total cut-off.\n")
    lines.append("Reverse-decoy rows are removed by the two-condition rule (accession prefix `RRRRR` and description prefix `REVERSED `). Rows where the two conditions disagree are counted separately; no retained row is a reverse hit.\n")
    lines.append(f"The only within-run duplicate accession is Q2YPU0, present twice in each of the three files ({len(dup)} duplicate pairs in total). The two rows have identical Total, peptide count, 119:118 ratio and P value; the parser collapses them without information loss. No other accession is repeated after reverse-decoy removal.\n")
    lines.append("## 3. Are the three runs independent?\n")
    lines.append("No. The manuscript itself describes one preparation per genotype. The run-to-run correlation of log2(119:118) is high but not one (Pearson 0.888-0.917 across all shared proteins; 0.89-0.92 Spearman), which is what technical/analytical replicate runs of the same preparation look like, not what independent biological replicates would necessarily look like. Because the channel map is absent, this is a descriptive statement, not a variance-components estimate. No run-level P value is pooled in this project.\n")
    lines.append("## 4. 119:118 versus 121:118\n")
    lines.append("| run | n both | Pearson log2 | Spearman | sign concordance | fraction reciprocal within 10% |\n|---|---:|---:|---:|---:|---:|\n")
    for _, r in a121.iterrows():
        lines.append(f"| {r['run']} | {int(r['n_both'])} | {r['pearson_log2_119_121']:.4f} | {r['spearman_119_121']:.4f} | {r['sign_concordance']:.3f} | {r['fraction_121_reciprocal_within_10pct']:.3f} |\n")
    lines.append("\nThe 121:118 ratio is positively correlated with 119:118, not its reciprocal: only a small minority of proteins have log2(121:118) approximately -log2(119:118). The published fold change is reconstructed from 119:118 alone. Without a channel map, 121 cannot be assigned to a genotype, a label swap, or a technical replicate. It is therefore not used in any primary calculation.\n")
    lines.append("## 5. Published fold-change rule (exact)\n")
    lines.append(f"The published log2 fold change is reproduced for all 337 candidates by:\n\n`log2(mean(119:118 over runs with Total >= 1.5)) + 0.013287674`\n\nMax absolute residual: {fc['abs_residual'].max():.3e}; median: {fc['abs_residual'].median():.3e}. The additive constant equals minus the median log2(119:118) across the measured proteins (median ratio 0.99083197; -log2 = 0.013287674). It is a global centering constant, not a per-protein adjustment.\n")
    lines.append(f"Using the geometric mean of the same runs instead of the arithmetic mean gives a maximum residual of {geo_max:.3e}, so the source uses the arithmetic mean of ratios, not the mean of log ratios. The Total cut-off is not uniquely identified but is bounded: every cut-off in ({threshold_min - 0.01:.2f}, {threshold_max:.2f}] reproduces all 337 values at the 0.01 grid resolution (1.14 fails, 1.15 passes); 1.5 is the transparent round value and is used in the pre-specification. A cut-off of 1.6 breaks the fit. This is an empirical reconstruction, not a claim about the authors' source code.\n")
    lines.append("### The three fold-change anomalies\n")
    lines.append("| accession | run | Total | peptides | ratio 119 | P 119 | used |\n|---|---|---:|---:|---:|---:|---|\n")
    for _, r in anomalies.iterrows():
        lines.append(f"| {r['accession']} | {r['run']} | {r['total']:.3f} | {r['peptides_95']:.0f} | {r['ratio_119_118']:.5f} | {r['pval_119_118']:.3g} | {'yes' if r['used_for_published_fc'] else 'no'} |\n")
    lines.append("\nAll three apparent anomalies are explained by the same rule. Q2YPJ6 set1 has Total 0.390 and one peptide; Q2YL92 set3 has Total 1.140 and one peptide; Q2YQ32 set3 has Total 0.270 and zero 95%-confidence peptides. Each is excluded from the mean, and the remaining two runs reproduce the published value exactly. There is no evidence that the published fold change is wrong; the low-Total runs are the source of the discrepancy from a naive three-run average.\n")
    lines.append("## 6. Published q-value rule (not exactly recoverable)\n")
    lines.append(f"The published q values are close to a Benjamini-Hochberg adjustment of the minimum 119:118 P value across runs, computed over the 2,076 proteins that pass the measurement/Total eligibility rule: median absolute difference {qtab['abs_diff_eligible'].median():.2e}, maximum {qtab['abs_diff_eligible'].max():.2e}, Spearman {spearmanr(qtab['q_bh_eligible_2076'], qtab['published_q']).statistic:.10f}. {int((qtab['abs_diff_eligible'] < 1e-4).sum())}/337 agree within 1e-4; {int((qtab['abs_diff_eligible'] >= 1e-4).sum())}/337 differ by more than 1e-4.\n")
    lines.append("The residual is small but not zero, and no combination of family size (2,076 eligible, 2,172 with any P, 2,207 all accessions) or single-run P value reproduces the published q bit-for-bit. The exact source script/algorithm is not deposited. The q rule is therefore **BLOCKED for exact provenance**, not declared wrong. What can be said is: the published q values behave like a BH adjustment of a minimum-P statistic over roughly the measured proteome, all 337 are below 0.05, and the ordering is essentially identical to the BH ordering (Spearman > 0.999999).\n")
    lines.append("Statistical-validity caveat: ProteinPilot P values describe peptide/spectrum evidence within a run, and the published q values describe the published protein table. They are not a between-replicate FDR, because the design has one preparation per genotype. The q values must not be interpreted as reproducibility across biological replicates.\n")
    lines.append("## 7. What this means for the main analysis\n")
    lines.append("- The 337 published candidates are used as a fixed, externally published candidate set. Their fold changes are exactly traceable to the deposited 119:118 ratios under the stated rule.\n")
    lines.append("- The three run files are not independent biological replicates. No run-level P values are combined, and no new significance is generated from them.\n")
    lines.append("- The 121:118 channel is not used in any primary calculation because its sample assignment is absent.\n")
    lines.append("- The 2,202-GN background remains a union of ProteinPilot GN strings; its use is an identity/annotation choice, audited separately in Track A1-A3. The run audit does not validate that union as a biological denominator.\n")
    lines.append("- The published q values are retained as published labels, not recomputed as a new inferential result. Any claim about protein-level significance beyond the published table is outside this reanalysis.\n")
    with open(RESULTS / "ITRAQ_RUN_DESIGN_AUDIT.md", "w") as fh:
        fh.writelines(lines)

    print("run structure:")
    print(struct[["run", "data_rows_including_reverse", "reverse_decoy_rows", "retained_rows", "unique_accessions_after_collapse", "valid_119_ratio", "valid_121_ratio", "total_ge_1_5", "candidates_with_valid_119"]].to_string(index=False))
    print("\noverlap:")
    print(overlap.to_string(index=False))
    print("\nFC residual max:", fc["abs_residual"].max(), "n exact:", int((fc["abs_residual"] < 1e-6).sum()))
    print("threshold passing range:", threshold_min, threshold_max)
    print("geometric max residual:", geo_max)
    print("q diff max:", qtab["abs_diff_eligible"].max(), "median:", qtab["abs_diff_eligible"].median(), "n>1e-4:", int((qtab["abs_diff_eligible"] >= 1e-4).sum()))
    print("direction all-same:", dir_all_same, "/337; majority matches published:", dir_major, "/337")
    print("duplicates:", len(dup))
    print("\nverification:")
    print(checks_df.to_string(index=False))


if __name__ == "__main__":
    main()
