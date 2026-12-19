#!/usr/bin/env python3
"""C3: continuous protein-transcript effect-size integration.

Frozen inputs are the Track A protein table and the published mmc3 transcript
table. Primary analysis set is the fixed gene-level candidate set C297 (297
uniquely mapped genes represented by the 337 published protein accessions);
296 have a unique mmc3 transcript record. One candidate (mnmA) has no mmc3
row and is reported as uncomparable. Background sensitivity uses the fixed
BG_gene_eligible gene set (1,801 uniquely mapped genes with a selection-
eligible accession), of which 1,534 have a unique mmc3 record.

The analysis uses continuous log2 fold changes. It does not select genes by
significance. Bootstrap resampling is gene-level and is used only as cross-gene
uncertainty, never as added biological replicates. No causal interpretation is
attached to a protein-transcript association.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

from phase2_common import RESULTS, write_tsv

P2 = RESULTS.parent
SEED = 20261106
RNG = np.random.default_rng(SEED)
N_BOOT = 10000


def read_mmc3():
    return pd.read_csv(
        "./audit_work/sheets/mmc3_transcriptome__Additional_file.tsv",
        sep="\t",
    )


def map_transcript(gene_id, symbol, mmc3):
    """Map a gene to one mmc3 row; return (n_hits, basis, row)."""
    hits = mmc3[mmc3["gene_id"].eq(gene_id)]
    basis = "gene_id"
    if len(hits) == 0:
        hits = mmc3[mmc3["primary_locus_tag"].eq(gene_id)]
        basis = "primary_locus_tag"
    if len(hits) == 0 and pd.notna(symbol):
        hits = mmc3[mmc3["gene_symbol"].eq(symbol)]
        basis = "gene_symbol"
    if len(hits) == 1:
        return 1, basis, hits.iloc[0]
    return len(hits), "ambiguous" if len(hits) > 1 else "not_found", None


def total_mean(row):
    vals = []
    for r in (1, 2, 3):
        if int(row.get(f"kept_r{r}", 0)) == 1:
            v = row.get(f"total_r{r}", np.nan)
            if pd.notna(v):
                vals.append(float(v))
    return float(np.mean(vals)) if vals else np.nan


def peptide_mean(row):
    vals = []
    for r in (1, 2, 3):
        if int(row.get(f"kept_r{r}", 0)) == 1:
            v = row.get(f"peptides_r{r}", np.nan)
            if pd.notna(v):
                vals.append(float(v))
    return float(np.mean(vals)) if vals else np.nan


def wilson_ci(k, n, z=1.959963984540054):
    if n == 0:
        return np.nan, np.nan
    p = k / n
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, centre - half), min(1.0, centre + half)


def corr_stats(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x = x[ok]
    y = y[ok]
    n = len(x)
    if n < 3:
        return {"n": n, "pearson_r": np.nan, "pearson_p": np.nan,
                "spearman_rho": np.nan, "spearman_p": np.nan,
                "sign_concordance": np.nan, "n_same_sign": 0,
                "sign_ci_lo": np.nan, "sign_ci_hi": np.nan}
    pr = pearsonr(x, y)
    sr = spearmanr(x, y)
    s = np.sign(x) == np.sign(y)
    k = int(s.sum())
    lo, hi = wilson_ci(k, n)
    return {
        "n": n, "pearson_r": float(pr.statistic), "pearson_p": float(pr.pvalue),
        "spearman_rho": float(sr.statistic), "spearman_p": float(sr.pvalue),
        "sign_concordance": float(k / n), "n_same_sign": k,
        "sign_ci_lo": float(lo), "sign_ci_hi": float(hi),
    }


def bootstrap_corr(x, y, n_boot=N_BOOT):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x = x[ok]
    y = y[ok]
    n = len(x)
    if n < 3:
        return {"n_boot": 0, "pearson_ci_lo": np.nan, "pearson_ci_hi": np.nan,
                "spearman_ci_lo": np.nan, "spearman_ci_hi": np.nan}
    prs = []
    sps = []
    for _ in range(n_boot):
        idx = RNG.integers(0, n, n)
        # Skip degenerate resamples with no variation.
        if np.ptp(x[idx]) == 0 or np.ptp(y[idx]) == 0:
            continue
        prs.append(pearsonr(x[idx], y[idx]).statistic)
        sps.append(spearmanr(x[idx], y[idx]).statistic)
    return {
        "n_boot": len(prs),
        "pearson_ci_lo": float(np.percentile(prs, 2.5)) if prs else np.nan,
        "pearson_ci_hi": float(np.percentile(prs, 97.5)) if prs else np.nan,
        "spearman_ci_lo": float(np.percentile(sps, 2.5)) if sps else np.nan,
        "spearman_ci_hi": float(np.percentile(sps, 97.5)) if sps else np.nan,
    }


def main():
    m = pd.read_csv(RESULTS / "PROTEIN_IDENTITY_MASTER.tsv", sep="\t")
    mmc3 = read_mmc3()

    # The fixed gene-level candidate set and the fixed eligible background.
    cand = m[m["candidate_C297"] == 1].copy()
    assert len(cand) == 297 and cand["ncbi_gene_id"].nunique() == 297
    bg = (m[(m["eligible_2076"] == 1) & m["ncbi_gene_id"].notna()]
          .sort_values(["ncbi_gene_id", "n_kept_runs", "accession"],
                       ascending=[True, False, True])
          .drop_duplicates("ncbi_gene_id")
          .copy())
    assert len(bg) == 1801

    # Audit and map transcript rows.
    rows = []
    for label, df in [("candidate_C297", cand), ("background_eligible", bg)]:
        for _, r in df.iterrows():
            n_hits, basis, hit = map_transcript(
                r["ncbi_gene_id"], r["ncbi_gene_symbol"], mmc3)
            rows.append({
                "set": label,
                "ncbi_gene_id": r["ncbi_gene_id"],
                "ncbi_gene_symbol": r["ncbi_gene_symbol"],
                "accession": r["accession"],
                "gn_raw": r["gn_raw"],
                "mapping_basis": basis,
                "n_mmc3_hits": n_hits,
                "mmc3_gene_id": hit["gene_id"] if hit is not None else np.nan,
                "mmc3_gene_symbol": hit["gene_symbol"] if hit is not None else np.nan,
                "transcript_log2FC": hit["transcript_log2FC"] if hit is not None else np.nan,
                "transcript_padj": hit["transcript_padj"] if hit is not None else np.nan,
                "transcript_regulation": hit["transcript_regulation"] if hit is not None else np.nan,
                "mmc3_integration_class": hit["integration_class"] if hit is not None else np.nan,
                "protein_log2FC": r["published_log2FC"] if label == "candidate_C297" else r["reconstructed_log2FC"],
                "protein_q": r["published_q"] if label == "candidate_C297" else np.nan,
                "protein_n_kept_runs": r["n_kept_runs"],
                "protein_abundance_mean_kept": total_mean(r),
                "protein_peptide_mean_kept": peptide_mean(r),
                "protein_category": r["category"],
                "candidate_C337": int(r["candidate_published_C337"]),
                "candidate_C297": int(r["candidate_C297"]),
            })
    d = pd.DataFrame(rows)
    d["protein_abundance_log2"] = np.log2(d["protein_abundance_mean_kept"])
    d["protein_peptide_log2"] = np.log2(d["protein_peptide_mean_kept"])
    write_tsv(d, RESULTS / "C3_ANALYSIS_DATASET.tsv")

    # Mapping audit.
    audit = (d.groupby(["set", "mapping_basis", "n_mmc3_hits"])
             .size().reset_index(name="n"))
    write_tsv(audit, RESULTS / "C3_TRANSCRIPT_MAPPING_AUDIT.tsv")

    # Primary candidate set and background sensitivity sets. The background
    # contains all eligible genes; the noncandidate subset removes the
    # candidate-selection range restriction.
    cand_d = d[(d["set"] == "candidate_C297") & d["transcript_log2FC"].notna()].copy()
    bg_d = d[(d["set"] == "background_eligible") & d["transcript_log2FC"].notna()].copy()
    noncand_d = bg_d[bg_d["candidate_C297"] == 0].copy()

    sets = [
        ("candidate_C297", cand_d),
        ("background_eligible", bg_d),
        ("background_noncandidate", noncand_d),
    ]

    cor_rows = []
    for label, df in sets:
        st = corr_stats(df["protein_log2FC"], df["transcript_log2FC"])
        bs = bootstrap_corr(df["protein_log2FC"], df["transcript_log2FC"])
        cor_rows.append({"analysis_set": label, **st, **bs,
                         "n_boot_target": N_BOOT, "seed": SEED,
                         "unit": "unique NCBI gene; protein log2FC vs transcript log2FC"})
    cor = pd.DataFrame(cor_rows)
    write_tsv(cor, RESULTS / "C3_CORRELATION.tsv")

    # Stratified analyses. Tertile breaks are defined within each analysis set;
    # no threshold is chosen on the basis of the correlation result.
    strat_rows = []
    for label, df in sets:
        q = df["protein_abundance_log2"].quantile([1/3, 2/3]).values
        df = df.copy()
        df["abundance_tertile"] = pd.cut(
            df["protein_abundance_log2"],
            bins=[-np.inf, q[0], q[1], np.inf],
            labels=["low", "mid", "high"], include_lowest=True)
        df["completeness"] = np.where(df["protein_n_kept_runs"] == 3,
                                      "3_runs", "lt_3_runs")
        qp = df["protein_peptide_log2"].quantile([1/3, 2/3]).values
        df["peptide_tertile"] = pd.cut(
            df["protein_peptide_log2"],
            bins=[-np.inf, qp[0], qp[1], np.inf],
            labels=["low", "mid", "high"], include_lowest=True)
        for stype, col in [("protein_abundance_tertile", "abundance_tertile"),
                           ("protein_peptide_tertile", "peptide_tertile"),
                           ("measurement_completeness", "completeness")]:
            for val, sub in df.groupby(col, observed=True):
                st = corr_stats(sub["protein_log2FC"], sub["transcript_log2FC"])
                strat_rows.append({
                    "analysis_set": label, "stratum_type": stype,
                    "stratum": str(val), **st,
                })
    strat = pd.DataFrame(strat_rows)
    write_tsv(strat, RESULTS / "C3_STRATA.tsv")

    # Category-specific descriptive correlations (candidate set only).
    cat_rows = []
    for cat, sub in cand_d.groupby("protein_category"):
        st = corr_stats(sub["protein_log2FC"], sub["transcript_log2FC"])
        cat_rows.append({"analysis_set": "candidate_C297",
                         "protein_category": cat, **st})
    cat = pd.DataFrame(cat_rows)
    write_tsv(cat, RESULTS / "C3_CATEGORY_CORRELATION.tsv")

    # Explicit uncomparable records and all mmc3 candidate rows without a
    # transcript value (there should be one: mnmA).
    unc = d[(d["set"] == "candidate_C297") & (d["n_mmc3_hits"] != 1)].copy()
    write_tsv(unc, RESULTS / "C3_UNCOMPARABLE.tsv")

    with open(RESULTS / "C3_SESSION_INFO.txt", "w") as fh:
        fh.write("C3 continuous effect-size integration\n")
        fh.write(f"Date: {pd.Timestamp.now():%Y-%m-%d %H:%M:%S}\n")
        fh.write(f"Seed: {SEED}; gene-level bootstrap B={N_BOOT}; cross-gene uncertainty only\n")
        fh.write("Primary set: fixed C297 gene-level candidates; 296 with unique mmc3 transcript record\n")
        fh.write("Background sensitivity: fixed BG_gene_eligible 1,801 genes; 1,534 with unique mmc3 record\n")
        fh.write("Protein effect: published_log2FC for C297; reconstructed_log2FC for background\n")
        fh.write("Transcript effect: mmc3 transcript_log2FC, dp minus A2308\n")
        fh.write("Mapping: mmc3 gene_id, then primary_locus_tag, then unique gene_symbol\n")
        fh.write("No significance-based gene selection. No threshold tuning. No causal interpretation.\n")
        fh.write(f"Python: {__import__('sys').version.split()[0]}; pandas {pd.__version__}; numpy {np.__version__}\n")
        fh.write("Inputs: results/PROTEIN_IDENTITY_MASTER.tsv; "
                 "audit_work/sheets/mmc3_transcriptome__Additional_file.tsv\n")

    print("C3 complete")
    print(cor.to_string(index=False))
    print("\nMapping audit:")
    print(audit.to_string(index=False))
    print("\nStrata:")
    print(strat.to_string(index=False))
    print("\nCategories:")
    print(cat.to_string(index=False))
    print("\nUncomparable:")
    print(unc.to_string(index=False))


if __name__ == "__main__":
    main()
