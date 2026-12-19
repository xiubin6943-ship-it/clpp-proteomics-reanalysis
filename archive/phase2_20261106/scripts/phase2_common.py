#!/usr/bin/env python3
"""Shared parsing, identity mapping and statistics for JAR Phase 2.

All paths under phase2_20261106. Original project files are opened read-only.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import math
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

PHASE2 = Path(__file__).resolve().parents[1]
PROJECT = PHASE2.parent
INPUTS = PHASE2 / "inputs"
RESULTS = PHASE2 / "results"
LOGS = PHASE2 / "logs"
SHEETS = PROJECT / "audit_work" / "sheets"

RUN_FILES = [
    PROJECT / "raw_audit/PXD034842/20200915-PG1-20060012_3iTRAQ_set1_ProteinSummary.txt",
    PROJECT / "raw_audit/PXD034842/20200916-PG1-20060012_3iTRAQ_set2_ProteinSummary.txt",
    PROJECT / "raw_audit/PXD034842/20200918-PG1-20060012_3iTRAQ_set3_ProteinSummary.txt",
]
FEATURE_TABLE = INPUTS / "annotation/GCF_000054005.1_ASM5400v1_feature_table.txt.gz"
GFF = INPUTS / "annotation/GCF_000054005.1_ASM5400v1_genomic.gff.gz"
MMC3 = SHEETS / "mmc3_transcriptome__Additional_file.tsv"
MMC4 = SHEETS / "mmc4_proteomics__Additional_file.tsv"
MMC5 = SHEETS / "mmc5_candidates__Additional_file.tsv"

ACC_RE = re.compile(r"^[a-z]{2}\|([^|]+)\|")
LOCUS_RE = re.compile(r"^BAB[12]_\d+$")
GN_RE = re.compile(r"GN=(\S+)")

# Fixed classifier from mmc2 Table S2, in priority order.
CATEGORIES = [
    ("proteostasis_quality_control", "Proteostasis and protein quality control", [
        "chaperone", "heat shock", "protease", "peptidase", "clp", "clpx", "clpp",
        "atp-dependent", "hslu", "hslv", "lon protease", "ftsh", "proteasome",
        "foldase", "disulfide", "groel", "groes", "dnak", "dnaj", "grpe",
        "molecular chaperone",
    ]),
    ("cofactor_heme_iron_respiration", "Cofactor, heme, iron and respiration", [
        "heme", "haem", "cytochrome", "ferredoxin", "iron", "ferritin", "ferric",
        "siderophore", "bacterioferritin", "nitrate reductase",
        "nitrite reductase", "cbb3", "oxidase", "nitrogenase", "molybdopterin",
        "cobalamin", "porphyrin", "coproporphyrinogen",
    ]),
    ("envelope_transport_secretion", "Envelope, transport and secretion", [
        "transport", "permease", "porin", "efflux", "abc transporter",
        "transporter", "outer membrane", "inner membrane", "membrane protein",
        "secretion", "secretin", "lipoprotein", "virb", "type iv", "ompa",
        "omp25", "bep",
    ]),
    ("information_flow", "Information flow", [
        "polymerase", "ribosomal", "trna", "rrna", "transcription", "translation",
        "sigma factor", "repressor", "elongation factor", "initiation factor",
        "methyltransferase", "restriction", "crispr", "replication", "recombinase",
        "helicase", "topoisomerase", "integrase",
    ]),
    ("central_and_secondary_metabolism", "Central and secondary metabolism", [
        "synthase", "synthetase", "dehydrogenase", "reductase", "kinase",
        "isomerase", "lyase", "lyases", "hydrolase", "transferase",
        "oxidoreductase", "decarboxylase", "aminotransferase", "mutase",
        "phosphatase", "aldolase",
    ]),
    ("other_annotated", "Other annotated", []),
    ("unannotated", "Unannotated", []),
]
CAT_KEYS = [c[0] for c in CATEGORIES]
CAT_LABELS = {c[0]: c[1] for c in CATEGORIES}
# Display order used in the published tables and in output.
CAT_DISPLAY = [
    "cofactor_heme_iron_respiration",
    "central_and_secondary_metabolism",
    "envelope_transport_secretion",
    "proteostasis_quality_control",
    "information_flow",
    "other_annotated",
    "unannotated",
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def classify_product(product: str) -> str:
    """Fixed first-match-wins classifier from Table S2."""
    if product is None or str(product).strip() == "" or str(product).lower() == "nan":
        return "unannotated"
    p = str(product).lower()
    for key, _label, keywords in CATEGORIES:
        if key in ("other_annotated", "unannotated"):
            continue
        for kw in keywords:
            if kw in p:
                return key
    return "other_annotated"


def bh_fdr(pvals):
    """Benjamini-Hochberg, returning q in the input order."""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    q = np.full(n, np.nan)
    ok = ~np.isnan(p)
    idx = np.where(ok)[0]
    if len(idx) == 0:
        return q
    order = idx[np.argsort(p[idx], kind="mergesort")]
    m = len(order)
    prev = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        val = p[i] * m / rank
        prev = min(prev, val)
        q[i] = min(prev, 1.0)
    return q


def fisher_row(a, b, c, d):
    """Two-sided Fisher, Haldane-Anscombe OR/CI, and Fisher MLE."""
    table = [[int(a), int(b)], [int(c), int(d)]]
    _odds, p = fisher_exact(table, alternative="two-sided")
    a2, b2, c2, d2 = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    or_h = (a2 * d2) / (b2 * c2)
    se = math.sqrt(1.0 / a2 + 1.0 / b2 + 1.0 / c2 + 1.0 / d2)
    lo = math.exp(math.log(or_h) - 1.959963984540054 * se)
    hi = math.exp(math.log(or_h) + 1.959963984540054 * se)
    if b * c == 0:
        or_mle = float("inf") if a * d > 0 else 0.0
    else:
        or_mle = (a * d) / (b * c)
    return {
        "or_haldane": or_h,
        "ci_lo": lo,
        "ci_hi": hi,
        "or_fisher_mle": or_mle,
        "p_two_sided": p,
    }


def load_feature_table():
    """Return mappings built from the NCBI feature table.

    Keys are current NCBI locus tags (BAB_RS...). gene_id is the legacy
    BAB1_/BAB2_ tag when one exists, because the study and GSE126915 use the
    legacy namespace.
    """
    gene_rows = []
    cds_rows = []
    with gzip.open(FEATURE_TABLE, "rt") as fh:
        for line in fh:
            if line.startswith("# feature"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 20:
                continue
            if parts[0] == "gene":
                gene_rows.append(parts)
            elif parts[0] == "CDS":
                cds_rows.append(parts)

    old2cur = {}
    cur2old = {}
    cur2sym = {}
    sym2cur = defaultdict(set)
    cur2prod = {}
    prod_lists = defaultdict(list)

    for r in gene_rows:
        cur, sym, attrs = r[16], r[14], r[19]
        for old in re.findall(r"old_locus_tag=([^;]+)", attrs):
            old2cur[old] = cur
            if LOCUS_RE.match(old) and cur not in cur2old:
                cur2old[cur] = old
        if sym:
            cur2sym[cur] = sym
            sym2cur[sym].add(cur)
    for r in cds_rows:
        cur, sym, prod = r[16], r[14], r[13]
        if prod:
            prod_lists[cur].append(prod)
        if sym:
            cur2sym.setdefault(cur, sym)
            sym2cur[sym].add(cur)
    for cur, prods in prod_lists.items():
        uniq = []
        for x in prods:
            if x not in uniq:
                uniq.append(x)
        cur2prod[cur] = uniq[0]
    for cur in set(list(cur2sym) + list(cur2prod)):
        cur2prod.setdefault(cur, "")

    def gene_id(cur):
        return cur2old.get(cur, cur) if cur else ""

    return {
        "old2cur": old2cur,
        "cur2old": cur2old,
        "cur2sym": cur2sym,
        "sym2cur": sym2cur,
        "cur2prod": cur2prod,
        "gene_id": gene_id,
    }


def map_gn(gn: str, ft) -> tuple:
    """Map a ProteinPilot GN string to (current locus, method, confidence)."""
    gn = (gn or "").strip()
    if not gn:
        return None, "no_gn", "none"
    if gn in ft["old2cur"]:
        return ft["old2cur"][gn], "locus_old", "high"
    if gn in ft["cur2sym"]:
        return gn, "locus_current", "high"
    if gn in ft["sym2cur"]:
        hits = ft["sym2cur"][gn]
        if len(hits) == 1:
            return next(iter(hits)), "symbol_unique", "medium"
        return None, "symbol_ambiguous", "low"
    return None, "symbol_not_found", "none"


def recover_annotation(locus: str, symbol: str, ps_gn: str, ft) -> tuple:
    """Best available annotation for a published candidate.

    Precedence: mmc4 locus tag -> mmc4 gene symbol (unique) -> ProteinPilot GN.
    Returns (current_locus, gene_id, product, category, method).
    """
    cur = None
    method = "none"
    locus = locus or ""
    symbol = symbol or ""
    ps_gn = ps_gn or ""
    if locus and locus in ft["old2cur"]:
        cur, method = ft["old2cur"][locus], "mmc4_locus_old"
    elif locus and locus in ft["cur2sym"]:
        cur, method = locus, "mmc4_locus_current"
    elif symbol and symbol in ft["sym2cur"] and len(ft["sym2cur"][symbol]) == 1:
        cur, method = next(iter(ft["sym2cur"][symbol])), "mmc4_symbol_unique"
    elif ps_gn:
        cur, _m, _c = map_gn(ps_gn, ft)
        method = "ps_gn" if cur else "none"
    if not cur:
        return "", "", "", "unannotated", method
    return cur, ft["gene_id"](cur), ft["cur2prod"].get(cur, ""), classify_product(ft["cur2prod"].get(cur, "")), method


def parse_run_files():
    """Parse the three ProteinSummary files.

    Returns dict accession -> record with runs {1:...,2:...,3:...}, GN and name.
    Within-run duplicates are collapsed by higher Total; the only observed
    duplicate (Q2YPU0) is identical.
    """
    rec = {}
    parse_log = []
    for run_idx, path in enumerate(RUN_FILES, start=1):
        with open(path, newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            header = next(reader)
            ix = {c: i for i, c in enumerate(header)}
            required = [
                "Accession", "Name", "Total", "Unused", "%Cov(95)",
                "Peptides(95%)", "119:118", "PVal 119:118",
                "121:118", "PVal 121:118",
            ]
            missing = [c for c in required if c not in ix]
            if missing:
                raise RuntimeError(f"{path}: missing columns {missing}")
            seen = {}
            for line_no, row in enumerate(reader, start=2):
                raw = row[ix["Accession"]].strip() if len(row) > ix["Accession"] else ""
                if not raw:
                    continue
                m = ACC_RE.match(raw)
                acc = m.group(1) if m else raw
                if acc.startswith("RRRRR"):
                    continue
                if m is None:
                    parse_log.append(f"set{run_idx}\tline{line_no}\tunparsed_accession\t{raw}")
                name = row[ix["Name"]] if len(row) > ix["Name"] else ""
                gm = GN_RE.search(name)
                gn = gm.group(1) if gm else ""

                def fl(col):
                    try:
                        v = row[ix[col]].strip()
                        return float(v) if v not in ("", "NaN", "nan") else None
                    except (ValueError, IndexError):
                        return None

                item = {
                    "run": run_idx,
                    "line": line_no,
                    "raw_accession": raw,
                    "name": name,
                    "gn": gn,
                    "total": fl("Total"),
                    "unused": fl("Unused"),
                    "cov95": fl("%Cov(95)"),
                    "peptides": fl("Peptides(95%)"),
                    "ratio119": fl("119:118"),
                    "pval119": fl("PVal 119:118"),
                    "ratio121": fl("121:118"),
                    "pval121": fl("PVal 121:118"),
                }
                if acc in seen:
                    old = seen[acc]
                    parse_log.append(
                        f"set{run_idx}\taccession{acc}\tduplicate_rows\t"
                        f"line{old['line']}:Total={old['total']};line{item['line']}:Total={item['total']}"
                    )
                    if (item["total"] or -1) > (old["total"] or -1):
                        seen[acc] = item
                else:
                    seen[acc] = item
            for acc, item in seen.items():
                r = rec.setdefault(acc, {"runs": {}, "gns": {}, "name": "", "raw_accession": item["raw_accession"]})
                r["runs"][run_idx] = item
                r["gns"][run_idx] = item["gn"]
                if not r["name"]:
                    r["name"] = item["name"]
    # choose GN by majority, then first non-empty
    for acc, r in rec.items():
        vals = [g for g in r["gns"].values() if g]
        if vals:
            counts = defaultdict(int)
            for g in vals:
                counts[g] += 1
            r["gn"] = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
        else:
            r["gn"] = ""
    return rec, parse_log


def load_published():
    pub = pd.read_csv(MMC4, sep="\t", dtype=str)
    pub["acc"] = pub["accession_raw"].str.extract(r"^[a-z]{2}\|([^|]+)\|")[0]
    if pub["acc"].isna().any():
        raise RuntimeError("mmc4: some accessions did not parse")
    if pub["acc"].duplicated().any():
        raise RuntimeError("mmc4: duplicated accessions")
    for col in ["log2FC", "q_value"]:
        pub[col] = pd.to_numeric(pub[col], errors="coerce")
    return pub


def load_mmc3():
    return pd.read_csv(MMC3, sep="\t")


def build_master():
    ft = load_feature_table()
    rec, parse_log = parse_run_files()
    pub = load_published()
    pub_by_acc = {r["acc"]: r for _, r in pub.iterrows()}
    gn_set = set()
    for r in rec.values():
        if r["gn"]:
            gn_set.add(r["gn"])
    if len(gn_set) != 2202:
        # The published union is defined as 2,202 unique non-empty GN strings.
        raise RuntimeError(f"expected 2,202 GN strings, got {len(gn_set)}")

    rows = []
    for acc in sorted(rec):
        r = rec[acc]
        gn = r["gn"]
        gene_cur, method, confidence = map_gn(gn, ft)
        gene_id = ft["gene_id"](gene_cur) if gene_cur else ""
        sym = ft["cur2sym"].get(gene_cur, "") if gene_cur else ""
        prod = ft["cur2prod"].get(gene_cur, "") if gene_cur else ""
        if gene_cur:
            identity_group = f"gene:{gene_id}"
        elif gn:
            identity_group = f"GN:{gn}"
        else:
            identity_group = f"ACC:{acc}"

        pr = pub_by_acc.get(acc)
        candidate_published = 1 if pr is not None else 0
        candidate_332 = 1 if pr is not None and pr["crosswalk_match_basis"] != "unmapped" else 0
        candidate_286 = 0
        in_2202_locus = 0
        in_2202_symbol = 0
        if pr is not None:
            locus = pr["primary_locus_tag"] if pd.notna(pr["primary_locus_tag"]) else ""
            psym = pr["gene_symbol"] if pd.notna(pr["gene_symbol"]) else ""
            in_2202_locus = 1 if locus and locus in gn_set else 0
            in_2202_symbol = 1 if psym and psym in gn_set else 0
            basis = pr["crosswalk_match_basis"]
            if basis == "uniprot_accession" and in_2202_locus:
                candidate_286 = 1
            elif basis == "gene_symbol" and in_2202_symbol:
                candidate_286 = 1

        out = {
            "accession": acc,
            "raw_accession": r["raw_accession"],
            "protein_name_ps": r["name"],
            "gn_raw": gn,
            "gn_namespace": "locus_tag" if LOCUS_RE.match(gn) else ("gene_symbol" if gn else "empty"),
            "ncbi_locus_tag_current": gene_cur or "",
            "ncbi_gene_id": gene_id,
            "ncbi_gene_symbol": sym,
            "ncbi_product": prod,
            "mapping_method": method,
            "mapping_confidence": confidence,
            "identity_group": identity_group,
            "candidate_published_C337": candidate_published,
            "candidate_C332": candidate_332,
            "candidate_C286_historical": candidate_286,
            "in_2202_by_locus": in_2202_locus,
            "in_2202_by_symbol": in_2202_symbol,
            "published_log2FC": pr["log2FC"] if pr is not None else np.nan,
            "published_q": pr["q_value"] if pr is not None else np.nan,
            "published_regulation": pr["regulation"] if pr is not None else "",
        }
        for run in (1, 2, 3):
            x = r["runs"].get(run, {})
            out[f"present_r{run}"] = 1 if x else 0
            out[f"gn_r{run}"] = r["gns"].get(run, "")
            for key in ["total", "unused", "cov95", "peptides", "ratio119", "pval119", "ratio121", "pval121"]:
                out[f"{key}_r{run}"] = x.get(key, np.nan)
            out[f"kept_r{run}"] = 1 if (
                x.get("total") is not None and x.get("total") >= 1.5
                and x.get("ratio119") is not None and x.get("ratio119") > 0
            ) else 0

        present = sum(out[f"present_r{k}"] for k in (1, 2, 3))
        valid119 = sum(1 for k in (1, 2, 3) if out[f"ratio119_r{k}"] is not None and out[f"ratio119_r{k}"] > 0 and not pd.isna(out[f"ratio119_r{k}"]))
        valid121 = sum(1 for k in (1, 2, 3) if out[f"ratio121_r{k}"] is not None and out[f"ratio121_r{k}"] > 0 and not pd.isna(out[f"ratio121_r{k}"]))
        p_any = any(not pd.isna(out[f"pval119_r{k}"]) for k in (1, 2, 3))
        kept = sum(out[f"kept_r{k}"] for k in (1, 2, 3))
        out["n_runs_present"] = present
        out["n_valid_119"] = valid119
        out["n_valid_121"] = valid121
        out["any_pval_119"] = 1 if p_any else 0
        out["n_kept_runs"] = kept
        out["complete_case_119"] = 1 if present == 3 and valid119 == 3 else 0
        out["complete_case_121"] = 1 if present == 3 and valid121 == 3 else 0
        out["eligible_2076"] = 1 if (p_any and kept >= 1) else 0
        out["strict_1989"] = 1 if (p_any and kept >= 2) else 0
        out["quantified_2172"] = 1 if (valid119 >= 1 and p_any) else 0

        if kept >= 1:
            ratios = [out[f"ratio119_r{k}"] for k in (1, 2, 3) if out[f"kept_r{k}"] == 1]
            recon = math.log2(sum(ratios) / len(ratios)) + 0.013287674
        else:
            recon = np.nan
        out["reconstructed_log2FC"] = recon
        out["fc_residual"] = out["published_log2FC"] - recon if not pd.isna(recon) else np.nan
        out["category"] = classify_product(prod)
        rows.append(out)

    master = pd.DataFrame(rows)
    # candidate C297 gene membership: genes represented by any of the 337
    c297_genes = set(master.loc[master["candidate_published_C337"] == 1, "ncbi_gene_id"]) - {""}
    master["candidate_C297"] = master["ncbi_gene_id"].isin(c297_genes).astype(int)
    # group sizes
    sizes = master.groupby("identity_group")["accession"].transform("size")
    master["identity_group_size"] = sizes
    # transcript record flag from mmc3 protein-linked rows (332 expected)
    mmc3 = load_mmc3()
    tx_genes = set(mmc3.loc[mmc3["protein_log2FC"].notna(), "gene_id"]) if "protein_log2FC" in mmc3 else set()
    # link candidate to mmc3 via mmc4 locus/symbol; fallback to PS GN/gene_id
    tx_join = []
    for _, row in master.iterrows():
        if row["candidate_published_C337"] != 1:
            tx_join.append(0)
            continue
        pr = pub_by_acc.get(row["accession"])
        hit = False
        if pr is not None:
            for val in [pr["primary_locus_tag"], pr["gene_symbol"]]:
                if pd.notna(val) and val in tx_genes:
                    hit = True
        if not hit and row["ncbi_gene_id"] in tx_genes:
            hit = True
        tx_join.append(1 if hit else 0)
    master["candidate_has_mmc3_record"] = tx_join
    # transcript values
    tx_by_gene = mmc3.set_index("gene_id")
    master["transcript_log2FC"] = master["ncbi_gene_id"].map(tx_by_gene["transcript_log2FC"])
    master["transcript_padj"] = master["ncbi_gene_id"].map(tx_by_gene["transcript_padj"])
    return master, parse_log, gn_set, pub


def write_tsv(df: pd.DataFrame, path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, na_rep="NA")
    return path
