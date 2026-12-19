#!/usr/bin/env python3
"""C2: fixed-set annotation comparison (keyword vs GO vs KEGG).

Unit: uniquely mapped NCBI gene. Fixed candidate set C297 (297 genes represented
by the 337 published protein accessions) and fixed background BG_gene_eligible
(1,801 genes with at least one selection-eligible accession). The 40 candidate
accessions without a unique gene mapping are reported as uncomparable, not
silently dropped.

The keyword classifier is the Track A/Table S2 classifier. GO is derived from
the NCBI GAF (biological-process annotations only), with an explicit
ancestor-based category map. KEGG is derived from the public KEGG bmf pathway
links, with an explicit pathway-name map. All rules are written to
C2_CATEGORY_RULES.tsv. This is an annotation-consistency analysis, not a claim
that GO/KEGG define the same biological categories as the keyword classifier.
"""
from __future__ import annotations

import gzip
import re
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, spearmanr

from phase2_common import RESULTS, bh_fdr, fisher_row, write_tsv

P2 = RESULTS.parent
ANN = P2 / "inputs" / "annotation"
CATS = [
    "proteostasis_quality_control",
    "cofactor_heme_iron_respiration",
    "envelope_transport_secretion",
    "information_flow",
    "central_and_secondary_metabolism",
    "other_annotated",
    "unannotated",
]
CAT_LABELS = {
    "proteostasis_quality_control": "Proteostasis and protein quality control",
    "cofactor_heme_iron_respiration": "Cofactor, heme, iron and respiration",
    "envelope_transport_secretion": "Envelope, transport and secretion",
    "information_flow": "Information flow",
    "central_and_secondary_metabolism": "Central and secondary metabolism",
    "other_annotated": "Other annotated",
    "unannotated": "Unannotated",
}

# GO biological-process roots used to assign a gene to a broad category.
# A gene is in a category if any of its GO terms is the root or a descendant
# (is_a closure) of one of these roots. Priority follows the Track A classifier.
GO_ROOTS = {
    "proteostasis_quality_control": [
        "GO:0006457",  # protein folding
        "GO:0030163",  # protein catabolic process
        "GO:0006508",  # proteolysis
    ],
    "cofactor_heme_iron_respiration": [
        "GO:0006778",  # porphyrin-containing compound metabolic process
        "GO:0006783",  # heme biosynthetic process
        "GO:0006826",  # iron ion transport
        "GO:0006119",  # oxidative phosphorylation
        "GO:0045333",  # cellular respiration
        "GO:0015986",  # proton motive force-driven ATP synthesis
        "GO:0009060",  # aerobic respiration
    ],
    "envelope_transport_secretion": [
        "GO:0006810",  # transport
        "GO:0009306",  # protein secretion
        "GO:0015031",  # protein transport
        "GO:0055085",  # transmembrane transport
    ],
    "information_flow": [
        "GO:0006412",  # translation
        "GO:0006351",  # DNA-templated transcription
        "GO:0006355",  # regulation of DNA-templated transcription
        "GO:0006260",  # DNA replication
        "GO:0006281",  # DNA repair
        "GO:0006413",  # translational initiation
        "GO:0006414",  # translational elongation
        "GO:0006415",  # translational termination
    ],
    "central_and_secondary_metabolism": [
        "GO:0006096",  # glycolytic process
        "GO:0006099",  # tricarboxylic acid cycle
        "GO:0005975",  # carbohydrate metabolic process
        "GO:0006520",  # amino acid metabolic process
        "GO:0006631",  # fatty acid metabolic process
        "GO:0009117",  # nucleotide metabolic process
        "GO:0006629",  # lipid metabolic process
        "GO:0019748",  # secondary metabolic process
    ],
}

# KEGG bmf pathway-name rules. Global overview maps bmf01100/bmf01120 are kept
# as "other_annotated" so that a single all-purpose map does not turn almost
# every pathway protein into "metabolism".
KEGG_RULES = {
    "proteostasis_quality_control": re.compile(
        r"proteasome|protein processing|chaperone", re.I
    ),
    "cofactor_heme_iron_respiration": re.compile(
        r"porphyrin|oxidative phosphorylation|biosynthesis of cofactors|"
        r"ubiquinone|biotin metabolism|folate|pantothenate|riboflavin|"
        r"thiamine|vitamin b6|nicotinate|cobalamin|lipoic acid|one carbon",
        re.I,
    ),
    "envelope_transport_secretion": re.compile(
        r"abc transporters|bacterial secretion system|protein export|"
        r"phosphotransferase system",
        re.I,
    ),
    "information_flow": re.compile(
        r"dna replication|homologous recombination|mismatch repair|"
        r"nucleotide excision repair|base excision repair|rna polymerase|"
        r"ribosome|rna degradation|aminoacyl-trna|two-component system|"
        r"bacterial chemotaxis",
        re.I,
    ),
    "central_and_secondary_metabolism": re.compile(
        r"metabolism|biosynthesis|degradation|carbon fixation|citrate cycle|"
        r"glycolysis|pentose phosphate|nitrogen cycle|sulfur cycle|"
        r"methane metabolism|peroxisome|terpenoid backbone",
        re.I,
    ),
}


def parse_obo(path):
    """Return term names, parents and namespace for GO biological process."""
    names = {}
    parents = defaultdict(set)
    namespaces = {}
    in_term = False
    cur = None
    with gzip.open(path, "rt", errors="ignore") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line == "[Term]":
                in_term = True
                cur = None
            elif line.startswith("[") and line != "[Term]":
                in_term = False
            elif in_term and line.startswith("id: "):
                cur = line[4:]
            elif in_term and cur and line.startswith("name: "):
                names[cur] = line[6:]
            elif in_term and cur and line.startswith("namespace: "):
                namespaces[cur] = line[11:]
            elif in_term and cur and line.startswith("is_a: "):
                parents[cur].add(line[6:].split()[0])
    return names, parents, namespaces


def ancestor_set(term, parents, memo):
    if term in memo:
        return memo[term]
    out = set()
    stack = list(parents.get(term, []))
    while stack:
        p = stack.pop()
        if p in out:
            continue
        out.add(p)
        stack.extend(parents.get(p, []))
    memo[term] = out
    return out


def cat_from_terms(go_terms, parents, memo):
    if not go_terms:
        return "unannotated"
    all_terms = set(go_terms)
    for t in go_terms:
        all_terms.update(ancestor_set(t, parents, memo))
    for cat in CATS[:-2]:  # proteostasis through metabolism, fixed priority
        if any(root in all_terms for root in GO_ROOTS[cat]):
            return cat
    return "other_annotated"


def make_go_mapping():
    ft = pd.read_csv(ANN / "GCF_000054005.1_ASM5400v1_feature_table.txt.gz",
                     sep="\t", dtype=str)
    ft.columns = [c.lstrip("# ").strip() for c in ft.columns]
    genes = ft[ft["feature"] == "gene"].copy()
    genes["old_locus_tag"] = genes["attributes"].str.extract(r"old_locus_tag=([^;]+)")
    cur2old = genes.dropna(subset=["old_locus_tag"]).set_index("locus_tag")["old_locus_tag"].to_dict()
    cds = ft[ft["feature"] == "CDS"].copy()
    cds["old_locus_tag"] = cds["locus_tag"].map(cur2old)
    wp2old = (cds.dropna(subset=["product_accession", "old_locus_tag"])
              .drop_duplicates("product_accession")
              .set_index("product_accession")["old_locus_tag"].to_dict())

    gaf = pd.read_csv(ANN / "GCF_000054005.1_ASM5400v1_gene_ontology.gaf.gz",
                      sep="\t", comment="!", header=None, dtype=str)
    gaf = gaf[gaf[8] == "P"].copy()
    gaf = gaf[~gaf[3].str.contains("NOT", na=False)]
    gaf["old_locus_tag"] = gaf[1].map(wp2old)
    n_gaf_rows = len(gaf)
    n_gaf_mapped = int(gaf["old_locus_tag"].notna().sum())
    gaf = gaf.dropna(subset=["old_locus_tag"])

    names, parents, namespaces = parse_obo(ANN / "go-basic.obo.gz")
    memo = {}
    gene_terms = defaultdict(set)
    for old, go in zip(gaf["old_locus_tag"], gaf[4]):
        gene_terms[old].add(go)
    go_cat = {g: cat_from_terms(ts, parents, memo) for g, ts in gene_terms.items()}
    go_term_rows = []
    for old, ts in gene_terms.items():
        for go in sorted(ts):
            go_term_rows.append({
                "old_locus_tag": old, "go_id": go,
                "go_name": names.get(go, ""),
                "go_namespace": namespaces.get(go, ""),
                "go_category": go_cat[old],
            })
    go_terms = pd.DataFrame(go_term_rows).sort_values(["old_locus_tag", "go_id"])
    return go_cat, go_terms, n_gaf_rows, n_gaf_mapped, len(wp2old)


def make_kegg_mapping():
    links = pd.read_csv(ANN / "kegg_bmf_pathway_links.tsv", sep="\t", header=None,
                        names=["gene", "path"])
    links["old_locus_tag"] = links["gene"].str.replace("^bmf:", "", regex=True)
    links["path_id"] = links["path"].str.replace("^path:", "", regex=True)
    pn = pd.read_csv(ANN / "kegg_bmf_pathways.tsv", sep="\t", header=None,
                     names=["path_id", "path_name"])
    pn["path_name"] = pn["path_name"].str.replace(
        r" - Brucella abortus 2308$", "", regex=True)
    pname = dict(zip(pn["path_id"], pn["path_name"]))
    links["path_name"] = links["path_id"].map(pname)

    def kegg_cat(row):
        if row["path_id"] in ("bmf01100", "bmf01120"):
            return "other_annotated"
        for cat in CATS[:-2]:
            if cat in KEGG_RULES and KEGG_RULES[cat].search(row["path_name"]):
                return cat
        return "other_annotated"

    links["kegg_category"] = links.apply(kegg_cat, axis=1)
    priority = {c: i for i, c in enumerate(CATS)}
    def gene_cat(vals):
        vals = set(vals)
        for c in CATS[:-2]:
            if c in vals:
                return c
        return "other_annotated" if vals else "unannotated"

    kegg_cat = (links.groupby("old_locus_tag")["kegg_category"]
                .agg(gene_cat).to_dict())
    kegg_paths = links[["old_locus_tag", "path_id", "path_name", "kegg_category"]].drop_duplicates()
    return kegg_cat, kegg_paths, len(links), links["old_locus_tag"].nunique()


def enrich_one(values, candidate, source):
    n_bg = len(values)
    n_cand = int(candidate.sum())
    rows = []
    for cat in CATS:
        in_cat = values == cat
        a = int((candidate & in_cat).sum())
        b = n_cand - a
        c = int(((~candidate) & in_cat).sum())
        d = n_bg - n_cand - c
        if a + c == 0:
            stat = {"or_haldane": np.nan, "ci_lo": np.nan, "ci_hi": np.nan,
                    "p_two_sided": 1.0, "or_fisher_mle": np.nan}
            status = "NOT_INTERPRETABLE_EMPTY_CATEGORY"
            direction = "not_testable"
        else:
            stat = fisher_row(a, b, c, d)
            status = "PASS"
            direction = "enriched" if a * d > b * c else "depleted"
        rows.append({
            "source": source, "category": cat, "category_label": CAT_LABELS[cat],
            "n_background": n_bg, "n_candidates": n_cand,
            "cell_a_candidate_in_category": a,
            "cell_b_candidate_outside": b,
            "cell_c_background_noncandidate_in_category": c,
            "cell_d_background_noncandidate_outside": d,
            "OR_haldane": stat["or_haldane"], "ci_lo": stat["ci_lo"],
            "ci_hi": stat["ci_hi"], "OR_fisher_mle": stat["or_fisher_mle"],
            "p_two_sided": stat["p_two_sided"], "direction": direction,
            "status": status,
        })
    out = pd.DataFrame(rows)
    out["q_BH7"] = bh_fdr(out["p_two_sided"].values)
    out["family_id"] = f"C2_{source}_gene_C297_BG1801"
    out["m"] = 7
    out["cells_sum_status"] = np.where(
        out[["cell_a_candidate_in_category", "cell_b_candidate_outside",
             "cell_c_background_noncandidate_in_category",
             "cell_d_background_noncandidate_outside"]].sum(axis=1) == n_bg,
        "PASS", "FAIL")
    out.loc[out["status"] == "NOT_INTERPRETABLE_EMPTY_CATEGORY", "cells_sum_status"] = "NOT_RUN_EMPTY"
    return out


def cohen_kappa(a, b, labels):
    a = np.asarray(a); b = np.asarray(b)
    n = len(a)
    po = np.mean(a == b)
    pe = sum((np.mean(a == lab) * np.mean(b == lab)) for lab in labels)
    return (po - pe) / (1 - pe) if pe < 1 else np.nan


def jaccard(a, b):
    a = set(a); b = set(b)
    return len(a & b) / len(a | b) if (a | b) else np.nan


def main():
    m = pd.read_csv(RESULTS / "PROTEIN_IDENTITY_MASTER.tsv", sep="\t")
    # Gene-level fixed background: at least one eligible accession.
    gg = (m[m["eligible_2076"] == 1]
          .groupby("ncbi_gene_id", as_index=False)
          .agg(
              n_accessions=("accession", "size"),
              candidate=("candidate_published_C337", "max"),
              keyword_category=("category", "first"),
              ncbi_symbol=("ncbi_gene_symbol", "first"),
              ncbi_product=("ncbi_product", "first"),
              old_locus_tag=("ncbi_gene_id", "first"),
          ))
    assert len(gg) == 1801
    assert int(gg["candidate"].sum()) == 297
    assert gg["keyword_category"].nunique() == 6  # no keyword-level unannotated at gene level

    go_cat, go_terms, n_gaf_rows, n_gaf_mapped, n_wp = make_go_mapping()
    kegg_cat, kegg_paths, n_kegg_links, n_kegg_genes = make_kegg_mapping()

    gg["GO_category"] = gg["old_locus_tag"].map(go_cat).fillna("unannotated")
    gg["KEGG_category"] = gg["old_locus_tag"].map(kegg_cat).fillna("unannotated")
    for src in ["keyword", "GO", "KEGG"]:
        gg[f"{src}_annotated"] = (gg[f"{src}_category"] != "unannotated").astype(int)

    # Candidate accessions that cannot be represented at gene level.
    cand = m[m["candidate_published_C337"] == 1]
    cand_unmapped = cand[cand["ncbi_gene_id"].isna()]
    assert len(cand_unmapped) == 40
    # Gene-level candidate set must contain all uniquely mapped candidates.
    mapped_cand = cand[cand["ncbi_gene_id"].notna()]
    assert mapped_cand["ncbi_gene_id"].nunique() == 297

    # Category rules table.
    rule_rows = []
    for cat in CATS:
        rule_rows.append({
            "source": "keyword", "category": cat,
            "rule_type": "fixed priority keyword classifier",
            "rule": "Table S2 classifier; see TRACK_A_PRESPEC.md section 6",
        })
        rule_rows.append({
            "source": "GO", "category": cat,
            "rule_type": "ancestor closure of GO biological-process roots",
            "rule": "; ".join(GO_ROOTS.get(cat, [])) if cat in GO_ROOTS else "no root; other/unannotated by default",
        })
        rule_rows.append({
            "source": "KEGG", "category": cat,
            "rule_type": "pathway-name regex, priority order",
            "rule": KEGG_RULES[cat].pattern if cat in KEGG_RULES else "no rule; other/unannotated by default",
        })
    rules = pd.DataFrame(rule_rows)
    write_tsv(rules, RESULTS / "C2_CATEGORY_RULES.tsv")

    # Annotation matrix.
    matrix_cols = [
        "ncbi_gene_id", "old_locus_tag", "ncbi_symbol", "ncbi_product",
        "n_accessions", "candidate", "keyword_category", "GO_category",
        "KEGG_category", "keyword_annotated", "GO_annotated", "KEGG_annotated",
    ]
    write_tsv(gg[matrix_cols].sort_values("ncbi_gene_id"),
              RESULTS / "C2_GENE_ANNOTATION_MATRIX.tsv")
    write_tsv(go_terms, RESULTS / "C2_GO_GENE_TERMS.tsv")
    write_tsv(kegg_paths.sort_values(["old_locus_tag", "path_id"]),
              RESULTS / "C2_KEGG_GENE_PATHWAYS.tsv")

    # Coverage.
    cov_rows = []
    for src in ["keyword", "GO", "KEGG"]:
        an = gg[f"{src}_annotated"] == 1
        ca = gg["candidate"] == 1
        cov_rows.append({
            "source": src,
            "n_background_genes": len(gg),
            "n_candidate_genes": int(ca.sum()),
            "n_background_annotated": int(an.sum()),
            "n_candidate_annotated": int((an & ca).sum()),
            "background_coverage_pct": 100 * an.mean(),
            "candidate_coverage_pct": 100 * (an & ca).sum() / ca.sum(),
            "n_background_unannotated": int((~an).sum()),
            "n_candidate_unannotated": int(((~an) & ca).sum()),
            "n_categories_with_nonzero_background": int(
                (gg[f"{src}_category"].value_counts().reindex(CATS, fill_value=0) > 0).sum()),
        })
    cov = pd.DataFrame(cov_rows)
    write_tsv(cov, RESULTS / "C2_COVERAGE.tsv")

    # Enrichment by source.
    enr = []
    for src in ["keyword", "GO", "KEGG"]:
        enr.append(enrich_one(gg[f"{src}_category"], gg["candidate"].astype(bool), src))
    enr = pd.concat(enr, ignore_index=True)
    write_tsv(enr, RESULTS / "C2_ENRICHMENT_COMPARISON.tsv")

    # Pairwise agreement.
    agr_rows = []
    for a_src, b_src in [("keyword", "GO"), ("keyword", "KEGG"), ("GO", "KEGG")]:
        a = gg[f"{a_src}_category"].values
        b = gg[f"{b_src}_category"].values
        ca = gg["candidate"].values == 1
        for scope, mask in [("all_genes", np.ones(len(gg), bool)),
                            ("annotated_in_both", (a != "unannotated") & (b != "unannotated")),
                            ("candidate_genes", ca)]:
            if mask.sum() == 0:
                continue
            agr_rows.append({
                "source_a": a_src, "source_b": b_src, "scope": scope,
                "n": int(mask.sum()),
                "exact_agreement": float(np.mean(a[mask] == b[mask])),
                "cohen_kappa": cohen_kappa(a[mask], b[mask], CATS),
            })
        for cat in CATS:
            agr_rows.append({
                "source_a": a_src, "source_b": b_src, "scope": f"jaccard_{cat}",
                "n": len(gg),
                "exact_agreement": jaccard(np.where(a == cat)[0], np.where(b == cat)[0]),
                "cohen_kappa": np.nan,
            })
    agr = pd.DataFrame(agr_rows)
    write_tsv(agr, RESULTS / "C2_AGREEMENT.tsv")

    # Direction/effect-size concordance across sources for the six testable
    # categories (unannotated is not a biological category and is excluded here).
    or_rows = []
    for cat in CATS[:-1]:
        vals = {}
        for src in ["keyword", "GO", "KEGG"]:
            r = enr[(enr["source"] == src) & (enr["category"] == cat)].iloc[0]
            vals[src] = r["OR_haldane"]
        or_rows.append({"category": cat, **{f"OR_{k}": v for k, v in vals.items()},
                        "logOR_keyword_GO": np.log(vals["keyword"]) - np.log(vals["GO"]) if all(np.isfinite(list(vals.values()))) else np.nan,
                        "logOR_keyword_KEGG": np.log(vals["keyword"]) - np.log(vals["KEGG"]) if all(np.isfinite(list(vals.values()))) else np.nan})
    orcmp = pd.DataFrame(or_rows)
    write_tsv(orcmp, RESULTS / "C2_OR_CONCORDANCE.tsv")

    # Uncomparable / mapping-failure audit.
    unc_rows = []
    unc_rows.append({
        "source": "keyword", "unit": "candidate_accession",
        "reason": "no unique NCBI gene mapping; absent from gene-level C297",
        "n": len(cand_unmapped),
        "members": ";".join(cand_unmapped["accession"].astype(str).tolist()),
    })
    for src in ["GO", "KEGG"]:
        ca = gg["candidate"] == 1
        miss = gg[ca & (gg[f"{src}_category"] == "unannotated")]
        unc_rows.append({
            "source": src, "unit": "candidate_gene",
            "reason": f"no {src} annotation; classified unannotated for {src}",
            "n": len(miss),
            "members": ";".join(miss["ncbi_gene_id"].astype(str).tolist()),
        })
        bgmiss = gg[(~ca) & (gg[f"{src}_category"] == "unannotated")]
        unc_rows.append({
            "source": src, "unit": "background_gene",
            "reason": f"no {src} annotation; classified unannotated for {src}",
            "n": len(bgmiss),
            "members": "",
        })
    unc_rows.append({
        "source": "GO", "unit": "GAF_protein",
        "reason": "GAF protein accession could not be mapped to an old locus tag",
        "n": n_gaf_rows - n_gaf_mapped,
        "members": "",
    })
    unc = pd.DataFrame(unc_rows)
    write_tsv(unc, RESULTS / "C2_UNCOMPARABLE.tsv")

    # Session/provenance record.
    with open(RESULTS / "C2_SESSION_INFO.txt", "w") as fh:
        fh.write("C2 annotation comparison\n")
        fh.write(f"Date: {pd.Timestamp.now():%Y-%m-%d %H:%M:%S}\n")
        fh.write(f"Python: {__import__('sys').version.split()[0]}; pandas {pd.__version__}; numpy {np.__version__}\n")
        fh.write("Unit: uniquely mapped NCBI gene\n")
        fh.write(f"Background: BG_gene_eligible n={len(gg)}; candidates C297 n={int(gg['candidate'].sum())}\n")
        fh.write(f"Keyword classes: {gg['keyword_category'].nunique()} (no gene-level unannotated)\n")
        fh.write(f"GO: GAF P rows={n_gaf_rows}; mapped rows={n_gaf_mapped}; WP accessions={n_wp}; genes with >=1 P term={len(go_cat)}\n")
        fh.write(f"KEGG: links={n_kegg_links}; genes with >=1 pathway={n_kegg_genes}\n")
        fh.write("GO ontology: inputs/annotation/go-basic.obo.gz (public GO basic; retrieval 2026-11-06)\n")
        fh.write("KEGG: inputs/annotation/kegg_bmf_pathway_links.tsv and kegg_bmf_pathways.tsv (KEGG REST bmf, retrieval 2026-11-06)\n")
        fh.write("No candidate, background, category priority or threshold was changed.\n")

    print("C2 complete")
    print(cov.to_string(index=False))
    print("\nEnrichment:")
    print(enr[["source", "category", "cell_a_candidate_in_category",
               "cell_c_background_noncandidate_in_category", "OR_haldane",
               "ci_lo", "ci_hi", "p_two_sided", "q_BH7", "status"]].to_string(index=False))
    print("\nAgreement:")
    print(agr.to_string(index=False))
    print("\nUncomparable:")
    print(unc[["source", "unit", "reason", "n"]].to_string(index=False))


if __name__ == "__main__":
    main()
