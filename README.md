# Protein identity, annotation, and candidate selection shape functional enrichment in a *Brucella abortus* ΔclpP proteomics reanalysis

This repository accompanies a reanalysis of [PXD034842](https://www.ebi.ac.uk/pride/archive/projects/PXD034842) and [GSE126915](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126915) by [Sun et al.](https://doi.org/10.1186/s13567-023-01200-x). The separate comparison of analysis settings uses [PXD052252](https://www.ebi.ac.uk/pride/archive/projects/PXD052252) from [Olivieri et al.](https://doi.org/10.1128/spectrum.00556-24).

## Scope of this release

The repository includes the available original scripts, later checks and source tables for the figures. The original workflow can be reconstructed only in part. In particular, the program that created the mmc4 crosswalk has not been identified. A prototype used in the PXD052252 comparison is excluded pending redistribution permission. The [archive notes](archive/README.md) identify these dependencies and distinguish the original programs from later checks.

## Reading the results

| Material | Location |
| --- | --- |
| Original analysis scripts and selected historical outputs | [archive](archive/README.md) |
| Study tables and analysis definitions | [data/frozen](data/frozen) |
| Reconstruction and independent checks | [scripts](scripts) and [results](results) |
| Figure source files, plotting programs and finished figures | [figures](figures) |
| Input sources, access conditions and checksums | [DATA_ACQUISITION.md](DATA_ACQUISITION.md) and [INPUT_MANIFEST.tsv](INPUT_MANIFEST.tsv) |

## Script provenance and reproduction scope

The archived mmc4 table records 266 matches by accession, 66 by gene symbol and five unmapped entries. The separate reconstruction of the 286-member set uses Additional files 6 and 7 from Sun et al. and UniProt ordered-locus names. The estimates for the constant-shift sensitivity analysis in Table S4c are supplied as retained results.

The analysis grid records two intentional containment failures, A17 and A18. Both were excluded. The [pairwise overlap table](archive/phase3_20261106/results/SPECIFICATION_PAIRWISE_OVERLAP.tsv) describes the 17 retained settings and contains 136 distinct off-diagonal pairs.

## Using the scripts

The reconstruction and plotting environment is documented in [SOFTWARE_VERSIONS.tsv](SOFTWARE_VERSIONS.tsv). Install the dependencies in a dedicated Python environment and run the commands from the repository root.

```bash
python3 -m pip install -r requirements.txt
```

- **Figures.** `bash figures/run_figures.sh` uses the supplied tables and writes the figures to `figures/final/`. The [figure index](figures/FIGURE_SOURCE_DATA_MANIFEST.tsv) lists sources and outputs. The TOC TIFF is a separate submission file.
- **Core results.** Follow [DATA_ACQUISITION.md](DATA_ACQUISITION.md) to obtain the three ProteinSummary files and Additional files 5 and 7 from Sun et al. Save the two workbooks as `data/public/mmc5.xlsx` and `data/public/MOESM7.xlsx`. File 5 is required for a diagnostic comparison. The input check verifies all five files before analysis. Then run `bash run_all.sh` for identity counts, A01 and candidate reconciliation. The optional GO comparison requires both OBO files listed there. The July mirror and the original archived file have different checksums.
- **Stratified estimates.** `python3 scripts/verify_mh_from_strata.py` checks the final Mantel–Haenszel estimates and confidence intervals against the ten retained strata in Table S3b. This verification program was written after the original stratified analysis.

The scripts write to the results and figure directories. Use a separate working copy to retain the supplied files for comparison. The [checksum list](SHA256SUMS.txt) covers all distributed files except itself. Before running any scripts, verify it from the repository root with `sha256sum -c SHA256SUMS.txt` on a system with GNU coreutils. The [input manifest](INPUT_MANIFEST.tsv) separately identifies files to obtain from their providers.

## KEGG data access

The historical annotation step used KEGG data retrieved on November 6, 2026. Eligible academic users can retrieve the following tab-delimited responses under the [KEGG REST API terms](https://www.kegg.jp/kegg/rest/). Save them locally in the historical `inputs/annotation/` directory, outside version control.

| Local file | Request |
| --- | --- |
| `kegg_bmf_pathways.tsv` | [Pathway list](https://rest.kegg.jp/list/pathway/bmf) |
| `kegg_bmf_pathway_links.tsv` | [Gene-to-pathway links](https://rest.kegg.jp/link/pathway/bmf) |

Record the retrieval date and compare checksums with [INPUT_MANIFEST.tsv](INPUT_MANIFEST.tsv). The original responses carried no release identifier, so current records may differ. The repository excludes KEGG downloads and restricted member-level annotations. The study retains its classification rules and aggregate statistics. The table-based reconstruction and plotting scripts do not need the KEGG files.

## Citation and reuse

[CITATION.cff](CITATION.cff) provides the suggested citation for this research software. Cite the source studies and datasets when using their data. See [DATA_ACQUISITION.md](DATA_ACQUISITION.md) for attribution and applicable third-party terms. No additional reuse license is granted here for the authors’ code or tables. Contact the corresponding author with permission requests.
