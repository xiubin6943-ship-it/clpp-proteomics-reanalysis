#!/usr/bin/env python3
"""GO member-level version sensitivity for the JPR manuscript.

This is a later version-comparison script prepared for the public code
package; it is not the original phase2 annotation/classification script.
Only non-KEGG fields of the S7d table are read.

Inputs
------
* OBO file(s) (go-basic, OBO 1.2)
* NCBI GAF for GCF_000054005.1 (brucella.gaf.gz)
* NCBI feature table (product_accession -> old locus tag)
* Provided S7d member table (verification target; not used to assign categories)

Outputs
-------
* GO_VERSION_SENSITIVITY.tsv : per-category, per-version 2x2 / OR / Fisher P / BH q
* GO_VERSION_MEMBERS.tsv      : per-gene category under each OBO
* GO_VERSION_SENSITIVITY_SUMMARY.json
"""
from __future__ import annotations

import gzip
import json
import re
import sys
from collections import defaultdict, deque
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parent.parent
FT = ROOT / "data" / "frozen"
OUT = ROOT / "results"
OUT.mkdir(parents=True, exist_ok=True)


def require_file(path: Path, description: str) -> None:
    if not path.exists():
        raise SystemExit(
            f"Missing required input: {path} ({description}). "
            "This input is not redistributed; see README.md and DATA_ACQUISITION.md."
        )

CATEGORY_ROOTS = {
    "proteostasis_quality_control": [
        "GO:0006457", "GO:0030163", "GO:0006508"],
    "cofactor_heme_iron_respiration": [
        "GO:0006778", "GO:0006783", "GO:0006826", "GO:0006119",
        "GO:0045333", "GO:0015986", "GO:0009060"],
    "envelope_transport_secretion": [
        "GO:0006810", "GO:0009306", "GO:0015031", "GO:0055085"],
    "information_flow": [
        "GO:0006412", "GO:0006351", "GO:0006355", "GO:0006260",
        "GO:0006281", "GO:0006413", "GO:0006414", "GO:0006415"],
    "central_and_secondary_metabolism": [
        "GO:0006096", "GO:0006099", "GO:0005975", "GO:0006520",
        "GO:0006631", "GO:0009117", "GO:0006629", "GO:0019748"],
}
PRIORITY = ["proteostasis_quality_control",
            "cofactor_heme_iron_respiration",
            "envelope_transport_secretion",
            "information_flow",
            "central_and_secondary_metabolism"]
CATS = PRIORITY + ["other_annotated", "unannotated"]
Z_975 = 1.959963984540054  # standard normal 97.5% quantile (same convention as Table S3b)


def parse_obo(path: Path) -> dict:
    """Return id -> {'namespace':..., 'is_a':[...], 'obsolete':bool}."""
    terms = {}
    cur = None
    inp = gzip.open(path, "rt", errors="replace") if str(path).endswith(".gz") else open(path, "rt", errors="replace")
    with inp:
        for line in inp:
            line = line.rstrip("\n")
            if line == "[Term]":
                cur = {"namespace": "", "is_a": [], "obsolete": False}
            elif line.startswith("[") and line != "[Term]":
                cur = None
            elif cur is not None:
                if line.startswith("id: "):
                    cur["id"] = line[4:].strip()
                elif line.startswith("namespace: "):
                    cur["namespace"] = line[11:].strip()
                elif line.startswith("is_a: "):
                    m = re.match(r"is_a:\s*(GO:\d+)", line)
                    if m:
                        cur["is_a"].append(m.group(1))
                elif line.startswith("is_obsolete: true"):
                    cur["obsolete"] = True
                elif line == "":
                    if "id" in cur:
                        terms[cur["id"]] = cur
                    cur = None
        if cur is not None and "id" in cur:
            terms[cur["id"]] = cur
    return terms


def descendants(terms: dict, roots: list[str]) -> set:
    children = defaultdict(list)
    for tid, t in terms.items():
        if t["obsolete"]:
            continue
        for p in t["is_a"]:
            children[p].append(tid)
    seen = set()
    q = deque(roots)
    while q:
        x = q.popleft()
        if x in seen:
            continue
        seen.add(x)
        q.extend(children.get(x, []))
    return seen


def build_gaf_gene_terms(gaf: Path, feature: Path) -> dict[str, set]:
    hdr = None
    gene_old = {}
    prod_old = {}
    with gzip.open(feature, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                hdr = [x.strip() for x in line.lstrip("#").rstrip("\n").split("\t")]
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < len(hdr):
                continue
            d = dict(zip(hdr, p))
            if d.get("feature") == "gene":
                m = re.search(r"old_locus_tag=([^,;]+)", d.get("attributes", ""))
                if m:
                    gene_old[d.get("locus_tag")] = m.group(1)
            elif d.get("product_accession"):
                prod_old[d["product_accession"]] = gene_old.get(d.get("locus_tag")) or d.get("locus_tag")

    gene_terms = defaultdict(set)
    with gzip.open(gaf, "rt") as fh:
        for line in fh:
            if line.startswith("!"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[8] != "P":
                continue
            old = prod_old.get(p[1])
            if old:
                gene_terms[old].add(p[4])
    return dict(gene_terms)


def assign(gene_terms: dict[str, set], closure: dict[str, set]) -> dict[str, str]:
    out = {}
    for gene, terms in gene_terms.items():
        cat = None
        for c in PRIORITY:
            if terms & closure[c]:
                cat = c
                break
        out[gene] = cat or "other_annotated"
    return out


def two_by_two(df: pd.DataFrame, cat: str) -> dict:
    a = int(((df["candidate"] == 1) & (df["category"] == cat)).sum())
    b = int(((df["candidate"] == 1) & (df["category"] != cat)).sum())
    c = int(((df["candidate"] == 0) & (df["category"] == cat)).sum())
    d = int(((df["candidate"] == 0) & (df["category"] != cat)).sum())
    a2, b2, c2, d2 = a + .5, b + .5, c + .5, d + .5
    orv = (a2 * d2) / (b2 * c2)
    se = np.sqrt(1 / a2 + 1 / b2 + 1 / c2 + 1 / d2)
    p = fisher_exact([[a, b], [c, d]], alternative="two-sided").pvalue
    return {"a": a, "b": b, "c": c, "d": d, "OR": orv,
            "CI_lo": float(np.exp(np.log(orv) - Z_975 * se)),
            "CI_hi": float(np.exp(np.log(orv) + Z_975 * se)), "p": p}


def bh(df: pd.DataFrame) -> pd.DataFrame:
    df = df.sort_values("p").reset_index(drop=True)
    m = len(df)
    df["rank"] = np.arange(1, m + 1)
    df["q"] = (df["p"] * m / df["rank"]).clip(upper=1.0)
    df["q"] = df["q"][::-1].cummin()[::-1]
    return df


def main() -> None:
    obo_paths = [Path(x) for x in sys.argv[1:]]
    if not obo_paths:
        obo_paths = [ROOT / "data" / "public" / "go" / "go-basic_princeton_2026-07-26.obo"]
    for obo in obo_paths:
        require_file(obo, "GO OBO ontology file (external input)")

    feature = ROOT / "data" / "public" / "annotation" / "GCF_000054005.1_ASM5400v1_feature_table.txt.gz"
    gaf = ROOT / "data" / "public" / "annotation" / "brucella.gaf.gz"
    require_file(gaf, "NCBI GO annotation GAF")
    require_file(feature, "NCBI feature table")

    gene_terms = build_gaf_gene_terms(gaf, feature)

    s7_path = FT / "Table_S7d_member_category_assignments.tsv"
    require_file(s7_path, "frozen member-level annotation/mapping table (public copy without KEGG-derived columns)")
    s7 = pd.read_csv(s7_path, sep="\t", dtype=str)
    required_s7d = ["eligible_2076", "ncbi_gene_id", "candidate_C337", "GO_category"]
    missing_s7d = [c for c in required_s7d if c not in s7.columns]
    if missing_s7d:
        raise SystemExit(
            f"Table S7d is missing required non-KEGG columns: {missing_s7d}. "
            "See README.md for the expected public input layout."
        )
    elig = s7[s7["eligible_2076"] == "1"].dropna(subset=["ncbi_gene_id"]).drop_duplicates("ncbi_gene_id")
    universe = elig[["ncbi_gene_id", "candidate_C337", "GO_category"]].copy()
    universe["candidate"] = (universe["candidate_C337"] == "1").astype(int)
    universe = universe.rename(columns={"ncbi_gene_id": "gene", "GO_category": "frozen_category"})

    rows = []
    member_rows = universe[["gene", "candidate", "frozen_category"]].copy()
    for obo in obo_paths:
        terms = parse_obo(obo)
        closure = {c: descendants(terms, roots) for c, roots in CATEGORY_ROOTS.items()}
        assigned = assign(gene_terms, closure)
        member_rows[obo.stem] = member_rows["gene"].map(assigned).fillna("unannotated")

        tmp = universe.copy()
        tmp["category"] = tmp["gene"].map(assigned).fillna("unannotated")
        for cat in CATS:
            r = two_by_two(tmp, cat)
            r.update({"obo": obo.name, "category": cat,
                      "n_category_genes": int((tmp["category"] == cat).sum()),
                      "n_category_candidates": int(((tmp["category"] == cat) & (tmp["candidate"] == 1)).sum())})
            rows.append(r)

        # concordance with the frozen GO assignment
        both = tmp.dropna(subset=["frozen_category"])
        rows.append({"obo": obo.name, "category": "__concordance__",
                     "n_category_genes": int((both["category"] == both["frozen_category"]).sum()),
                     "n_category_candidates": len(both)})

    res = pd.DataFrame(rows)
    # BH within each OBO across the seven GO categories
    out = []
    for obo, g in res[res["category"] != "__concordance__"].groupby("obo"):
        g = bh(g)
        out.append(g)
    res_bh = pd.concat(out, ignore_index=True)

    res_bh.to_csv(OUT / "GO_VERSION_SENSITIVITY.tsv", sep="\t", index=False)
    member_rows.to_csv(OUT / "GO_VERSION_MEMBERS.tsv", sep="\t", index=False)

    summary = {}
    for obo in obo_paths:
        g = res_bh[res_bh["obo"] == obo.name]
        info = g[g["category"] == "information_flow"]
        conc = res[(res["obo"] == obo.name) & (res["category"] == "__concordance__")]
        summary[obo.name] = {
            "data_version": next((line.strip().split(":", 1)[1].strip()
                                  for line in open(obo, errors="replace")
                                  if line.startswith("data-version:")), None),
            "sha256": __import__("hashlib").sha256(open(obo, "rb").read()).hexdigest(),
            "information_flow": info.iloc[0].to_dict() if len(info) else None,
            "frozen_concordance": conc.iloc[0].to_dict() if len(conc) else None,
        }
    (OUT / "GO_VERSION_SENSITIVITY_SUMMARY.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    print("GO comparison completed:")
    for obo, result in summary.items():
        info = result["information_flow"]
        print(f"  {obo}: Information flow OR {info['OR']:.4f}, P {info['p']:.4g}, q {info['q']:.4g}")
    print("Wrote results/GO_VERSION_SENSITIVITY_SUMMARY.json")


if __name__ == "__main__":
    main()
