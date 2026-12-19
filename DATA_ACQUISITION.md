# Data acquisition

The core reconstruction requires five external files. Sections 1 and 2 give their locations. Section 3 describes the optional GO comparison. Figures can be drawn from the supplied tables without downloading these inputs.

Run the commands from the directory containing `run_all.sh`. The top-level reconstruction and plotting scripts do not download data. Record each source and verify the checksum in [INPUT_MANIFEST.tsv](INPUT_MANIFEST.tsv). A failed check may indicate an error page or a newer file at the same address.

## 1. PXD034842 ProteinSummary files (PRIDE)

Project page: https://www.ebi.ac.uk/pride/archive/projects/PXD034842

The subshell returns to the package root after the downloads and checks:

```bash
mkdir -p data/public/protein_summary
(
  cd data/public/protein_summary
  for f in \
    20200915-PG1-20060012_3iTRAQ_set1_ProteinSummary.txt \
    20200916-PG1-20060012_3iTRAQ_set2_ProteinSummary.txt \
    20200918-PG1-20060012_3iTRAQ_set3_ProteinSummary.txt; do
    curl -fL -O "https://ftp.pride.ebi.ac.uk/pride/data/archive/2023/10/PXD034842/$f"
  done
  cat <<'SUMS' | sha256sum -c -
8ff7bf2b73c27fe98160a1f43990d03b84bf68551f31a2cb6a950986eb09e5bb  20200915-PG1-20060012_3iTRAQ_set1_ProteinSummary.txt
4194fcdf13a332296eef1a9685a54678a5d20615538f60a54a93497332913348  20200916-PG1-20060012_3iTRAQ_set2_ProteinSummary.txt
4af92e821010594bc40622d25e2fb954eaf1601877d6627314ea829b8923c703  20200918-PG1-20060012_3iTRAQ_set3_ProteinSummary.txt
SUMS
)
```

All three files must print `OK`; otherwise stop and re-download. These files
are cited by PRIDE accession PXD034842 and are not redistributed.
`scripts/reproduce_core.py` and `scripts/reconstruct_c332_c286.py` require all
three files.

## 2. Additional files 5 and 7 from Sun et al. (2023)

The [publisher’s supplementary material](https://link.springer.com/article/10.1186/s13567-023-01200-x) provides both workbooks. Use the supplementary file numbers and preserve the original bytes. If a direct URL changes, open the [article](https://doi.org/10.1186/s13567-023-01200-x) and use the supplementary material section. The following paths are relative to the repository root.

| Publisher file | Local filename | Use |
| --- | --- | --- |
| [Additional file 5](https://static-content.springer.com/esm/art%3A10.1186%2Fs13567-023-01200-x/MediaObjects/13567_2023_1200_MOESM5_ESM.xlsx) | `data/public/mmc5.xlsx` | Diagnostic comparison |
| [Additional file 7](https://static-content.springer.com/esm/art%3A10.1186%2Fs13567-023-01200-x/MediaObjects/13567_2023_1200_MOESM7_ESM.xlsx) | `data/public/MOESM7.xlsx` | Integrated locus table |

Additional file 6 is included as `data/public/MOESM6.xls`. Files 5 and 7 are external inputs. After saving them with the indicated filenames, check both with GNU coreutils.

```bash
sha256sum -c - <<'SUMS'
79e89f8b76743c586ddab92390d9f7afc50a773520d2d4ac5098686730613d11  data/public/mmc5.xlsx
428b4497e5f9568708507508c0c531555d1b69aa87debdd375c193880eb9f00d  data/public/MOESM7.xlsx
SUMS
```

The same checks run before the core analysis. The file names in the historical inventory refer to separate working exports. They are documented in the [archive notes](archive/README.md).

## 3. GO OBO files (optional, for the GO version comparison)

The reported comparison used the GAF-matched release of March 25, 2026 and a Princeton
mirror with the July 26, 2026 data-version. The July file in the original
archive has a different checksum. Its SHA-256 is listed in Table S7b and in
`archive/phase5_20261109/release/INPUT_MANIFEST.tsv`. The Princeton URL may change over time. The recorded checksum, rather than the file name alone, identifies the copy used in the comparison.

### 2026-03-25 (GAF-matched)

```bash
mkdir -p data/public/go
curl -fL -o data/public/go/go-basic_2026-03-25.obo \
  https://release.geneontology.org/2026-03-25/ontology/go-basic.obo
printf '%s  %s\n' \
  'a77e356737dab39a4f620dce35fc4d6eb531c4b6153af6cacaaa322b49b804bd' \
  'data/public/go/go-basic_2026-03-25.obo' | sha256sum -c -
```

### 2026-07-26 (same-data-version Princeton mirror)

```bash
curl -fL -o data/public/go/go-basic_princeton_2026-07-26.obo \
  https://go.princeton.edu/GOTermFinder/goFiles/go-basic.obo
printf '%s  %s\n' \
  'b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc' \
  'data/public/go/go-basic_princeton_2026-07-26.obo' | sha256sum -c -
head -2 data/public/go/go-basic_princeton_2026-07-26.obo
# format-version: 1.2
# data-version: releases/2026-07-26
```

Certificate verification is left enabled. If the mirror cannot be validated on
your system, obtain the same-data-version file through your institution rather
than disabling verification. If either OBO file is absent, `run_all.sh` skips
the GO comparison and states so explicitly; it does not substitute or
re-validate the precomputed GO table.

## 4. Third-party files and licensing

- **Sun et al. (2023), *Veterinary Research* 54, 68.** [Original publication](https://doi.org/10.1186/s13567-023-01200-x). The article is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The publisher describes the terms for third-party material and data in the article’s rights statement. Additional file 6 is distributed unchanged with attribution. Obtain Additional files 5 and 7 from the publisher as described in section 2.
- **NCBI.** `data/public/annotation/brucella.gaf.gz` (GO annotation GAF) and
  `data/public/annotation/GCF_000054005.1_ASM5400v1_feature_table.txt.gz`
  (feature table) for GCF_000054005.1_ASM5400v1 are public NCBI data,
  downloaded from
  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/054/005/GCF_000054005.1_ASM5400v1/
  and included unmodified.
- **UniProt.** `data/derived/uniprot_dep_locus.tsv` is derived from UniProt
  release 2026_04 (2026-11-04) under CC BY 4.0
  (https://creativecommons.org/licenses/by/4.0/) with attribution; it is not an
  original UniProt file but a derived table generated by
  `scripts/fetch_uniprot_dep.py`.
- **GO OBO files.** The two OBO files are not redistributed; download them
  from the URLs in section 3.
- `data/frozen/` contains the study tables used for reconstruction and comparison.
  Table S7d omits restricted KEGG columns. Table S3b contains the final interval
  estimates and the ten strata used to check them.

## 5. Related public accessions

- [PXD034842](https://www.ebi.ac.uk/pride/archive/projects/PXD034842) is the source iTRAQ study.
- [GSE126915](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126915) is the source transcriptomic study.
- [PXD052252](https://www.ebi.ac.uk/pride/archive/projects/PXD052252) provides the separate comparison of analysis settings.

The 16 significance changes in `data/frozen/Table_S5b_PXD052252_q_crossings.tsv`
were calculated from the data of [Olivieri et al. (2024)](https://doi.org/10.1128/spectrum.00556-24).
The original analysis output in `archive/phase5_R3/results/stability/Q_CROSSINGS.tsv`
contains additional fields. Figure S2 uses the publication table. The workbook adds a display label.
The raw files from PXD052252 are available through PRIDE.

## 6. KEGG data

The [repository README](README.md#kegg-data-access) lists the API requests for the
two inputs read by the archived annotation script. The historical release inventory
also lists a gene file. It records which files were kept in that release and their
checksums. None of the three KEGG files is distributed.

## 7. Offline use

After the external inputs have been obtained, the reconstruction and figure entry points
use local files. The optional UniProt retrieval script uses the network. The existing
derived UniProt table is included, so a new query is unnecessary for the reported analysis.
