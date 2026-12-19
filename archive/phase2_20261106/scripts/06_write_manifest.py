#!/usr/bin/env python3
"""Write the Phase 2 input/version manifest and pre-spec hash file.

All hashes are computed from the files on disk at run time. Original project
files are only read; this script writes only inside phase2_20261106/.
"""
from __future__ import annotations

import hashlib
import os
import platform
import subprocess
from pathlib import Path

ROOT = Path(".")
P2 = ROOT / "phase2_20261106"
RESULTS = P2 / "results"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rel(path: Path) -> str:
    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)


def main() -> None:
    rows = []

    def add(input_id: str, path: Path, role: str, version_status: str, notes: str = "") -> None:
        path = Path(path)
        rows.append({
            "input_id": input_id,
            "path": rel(path),
            "sha256": sha256(path),
            "size_bytes": path.stat().st_size,
            "role": role,
            "version_status": version_status,
            "notes": notes,
        })

    # Formal manuscript and supplements (read-only).
    add("JAR_Revised.docx", ROOT / "JAR_Revised.docx",
        "formal manuscript, only accessible version",
        "PRESENT; VERSION COMPARISON BLOCKED",
        "docProps modified 2026-10-29T09:08:59Z; 62 pages, 17,956 words; "
        "JAR_Revised(2).docx is absent. Formal manuscript remains read-only.")
    add("mmc1_revised.docx", ROOT / "mmc1_revised.docx",
        "supplement 1", "PRESENT", "read-only")
    add("mmc2_revised.xlsx", ROOT / "mmc2_revised.xlsx",
        "supplement 2, including Table S11 model comparison", "PRESENT", "read-only")
    add("mmc3_transcriptome.xlsx", ROOT / "mmc3_transcriptome.xlsx",
        "supplement 3, published transcriptome table", "PRESENT", "read-only")
    add("mmc4_proteomics.xlsx", ROOT / "mmc4_proteomics.xlsx",
        "supplement 4, published 337 protein candidates", "PRESENT", "read-only")
    add("mmc5_candidates.xlsx", ROOT / "mmc5_candidates.xlsx",
        "supplement 5, candidate definitions", "PRESENT", "read-only")
    add("audit_report_phase1.md", ROOT / "audit_report_phase1.md",
        "Phase 1 audit report", "PRESENT", "read-only")

    # Raw proteomics.
    add("PXD034842_set1_ProteinSummary.txt",
        ROOT / "raw_audit/PXD034842/20200915-PG1-20060012_3iTRAQ_set1_ProteinSummary.txt",
        "iTRAQ run 1 ProteinSummary", "PRESENT", "read-only; no channel/sample map")
    add("PXD034842_set2_ProteinSummary.txt",
        ROOT / "raw_audit/PXD034842/20200916-PG1-20060012_3iTRAQ_set2_ProteinSummary.txt",
        "iTRAQ run 2 ProteinSummary", "PRESENT", "read-only; no channel/sample map")
    add("PXD034842_set3_ProteinSummary.txt",
        ROOT / "raw_audit/PXD034842/20200918-PG1-20060012_3iTRAQ_set3_ProteinSummary.txt",
        "iTRAQ run 3 ProteinSummary", "PRESENT", "read-only; no channel/sample map")
    add("source_paper.xml", ROOT / "raw_audit/source_paper.xml",
        "deposited source-paper XML", "PRESENT", "read-only")

    # Derived extraction sheets used as inputs.
    add("mmc2_Table_S11.tsv", ROOT / "audit_work/sheets/mmc2_revised__Table_S11.tsv",
        "published RNA model-comparison fingerprints", "PRESENT",
        "derived from mmc2_revised.xlsx")
    add("mmc3_Additional_file.tsv",
        ROOT / "audit_work/sheets/mmc3_transcriptome__Additional_file.tsv",
        "published transcriptome table, extracted", "PRESENT",
        "derived from mmc3_transcriptome.xlsx; 3,374 rows")
    add("mmc4_Additional_file.tsv",
        ROOT / "audit_work/sheets/mmc4_proteomics__Additional_file.tsv",
        "published proteomics candidate table, extracted", "PRESENT",
        "derived from mmc4_proteomics.xlsx")
    add("mmc5_Additional_file.tsv",
        ROOT / "audit_work/sheets/mmc5_candidates__Additional_file.tsv",
        "candidate definition table, extracted", "PRESENT",
        "derived from mmc5_candidates.xlsx")

    # RNA-seq and annotation.
    add("GSE126915_all.counts.txt.gz", ROOT / "GSE126915_all.counts.txt.gz",
        "GSE126915 raw count matrix, 3,399 genes x 6 samples", "PRESENT",
        "A2308_1..3 and dp-1..3")
    add("GCF_feature_table", P2 / "inputs/annotation/GCF_000054005.1_ASM5400v1_feature_table.txt.gz",
        "NCBI B. abortus 2308 feature table", "PRESENT", "read-only copy in Phase 2 inputs")
    add("GCF_gff", P2 / "inputs/annotation/GCF_000054005.1_ASM5400v1_genomic.gff.gz",
        "NCBI B. abortus 2308 GFF", "PRESENT", "read-only copy in Phase 2 inputs")
    add("GCF_gaf", P2 / "inputs/annotation/GCF_000054005.1_ASM5400v1_gene_ontology.gaf.gz",
        "NCBI B. abortus 2308 GO GAF", "PRESENT", "read-only copy in Phase 2 inputs")
    add("GCF_protein_faa", P2 / "inputs/annotation/GCF_000054005.1_ASM5400v1_protein.faa.gz",
        "NCBI B. abortus 2308 protein FASTA", "PRESENT", "read-only copy in Phase 2 inputs")
    add("GSE126915_phase2_copy", P2 / "inputs/rnaseq/GSE126915_all.counts.txt.gz",
        "Phase 2 copy of RNA count matrix", "PRESENT", "same hash as project-root copy")
    add("GO_basic_obo", P2 / "inputs/annotation/go-basic.obo.gz",
        "GO basic ontology used for C2 ancestor closure", "PRESENT",
        "public GO basic release 2026-07-26; retrieval 2026-11-06")
    add("KEGG_bmf_pathway_links", P2 / "inputs/annotation/kegg_bmf_pathway_links.tsv",
        "KEGG bmf gene-pathway links", "PRESENT",
        "KEGG REST link/pathway/bmf; retrieval 2026-11-06")
    add("KEGG_bmf_pathways", P2 / "inputs/annotation/kegg_bmf_pathways.tsv",
        "KEGG bmf pathway names", "PRESENT",
        "KEGG REST list/pathway/bmf; retrieval 2026-11-06")
    add("KEGG_bmf_genes", P2 / "inputs/annotation/kegg_bmf_genes.tsv",
        "KEGG bmf gene list", "PRESENT",
        "KEGG REST list/bmf; retrieval 2026-11-06")

    # Pre-specifications and scripts.
    for f in ["TRACK_A_PRESPEC.md", "TRACK_B_PRESPEC.md",
              "TRACK_A_PRESPEC_ADDENDUM_20261106.md",
              "TRACK_B_PRERESULT_ADDENDUM_20261106.md"]:
        add(f, P2 / f, "frozen pre-specification/addendum", "FROZEN",
            "hashed in PRESPEC_SHA256.txt")
    for f in sorted((P2 / "scripts").glob("*")):
        if f.is_file() and f.suffix in {".py", ".R"}:
            add(f.name, f, "analysis script", "PRESENT",
                "complete script used for Phase 2 outputs")

    # Software/platform records.
    py_version = subprocess.run(
        ["python3", "-c",
         "import sys, pandas, numpy, scipy; print(sys.version.split()[0]); "
         "print(pandas.__version__); print(numpy.__version__); print(scipy.__version__)"],
        capture_output=True, text=True, check=True,
    ).stdout.strip().splitlines()
    r_info = subprocess.run(
        ["./phase2_20261106/.renv/bin/Rscript", "-e",
         "cat(R.version.string, '\\n'); "
         "for (p in c('edgeR','DESeq2','limma','SummarizedExperiment','Matrix')) "
         "cat(p, as.character(packageVersion(p)), '\\n')"],
        capture_output=True, text=True, check=True,
    ).stdout.strip().splitlines()
    software_notes = [
        f"Python {py_version[0]}; pandas {py_version[1]}; numpy {py_version[2]}; scipy {py_version[3]}",
        *r_info,
        f"Platform: {platform.platform()}",
        "Random seed for Track B: 20261106",
    ]
    for i, note in enumerate(software_notes, 1):
        rows.append({
            "input_id": f"SOFTWARE_{i:02d}",
            "path": "",
            "sha256": "",
            "size_bytes": "",
            "role": "software/version record",
            "version_status": "RECORDED",
            "notes": note,
        })

    header = ["input_id", "path", "sha256", "size_bytes", "role", "version_status", "notes"]
    with open(RESULTS / "INPUT_VERSION_MANIFEST.tsv", "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in header) + "\n")

    # Pre-spec hashes.
    spec_files = [
        "TRACK_A_PRESPEC.md", "TRACK_B_PRESPEC.md",
        "TRACK_A_PRESPEC_ADDENDUM_20261106.md",
        "TRACK_B_PRERESULT_ADDENDUM_20261106.md",
    ]
    with open(P2 / "PRESPEC_SHA256.txt", "w") as fh:
        for f in spec_files:
            fh.write(f"{sha256(P2 / f)}  {f}\n")

    print(f"wrote {RESULTS / 'INPUT_VERSION_MANIFEST.tsv'} ({len(rows)} rows)")
    print(f"wrote {P2 / 'PRESPEC_SHA256.txt'}")


if __name__ == "__main__":
    main()
