# Historical analysis files

The archived programs preserve the original calculations and their historical directory conventions. Some depend on files and software in the original working environment. The [script index](SCRIPTS.tsv) gives the source hashes and identifies changes to local paths. The repository checksum list covers the copies distributed here.

| Directory | Relation to the article |
| --- | --- |
| [early](early) | Earlier matching rules, the archived mmc4 table and the 2,202-string comparison. Some early programs use fixed counts. |
| [phase2_20261106](phase2_20261106) | The eleven original programs, keyword rules and the 19-setting analysis grid. The two containment examples were excluded before inference. |
| [phase3_20261106](phase3_20261106) | Overlap of the 17 retained settings. The matrix includes the diagonal and both orientations of every pair. |
| [phase4_20261108](phase4_20261108) | Original signed, absolute and stratified effect analyses. The reporting tables for the final confidence intervals are in [data/frozen](../data/frozen). |
| [phase5_20261109/release](phase5_20261109/release) | Earlier release wrapper, path-specific common module and historical input and output checksums. |
| [phase5_R1](phase5_R1) | Effect-size intervals. |
| [phase5_R2](phase5_R2) and [phase5_R3](phase5_R3) | Processing and sensitivity comparisons for PXD052252, including the original crossing table. |

## Version notes

The archived [mmc4 table](early/mmc4_proteomics.tsv) contains all 337 assignments. It is an earlier export and has a different checksum from the file named in the historical release inventory. The original crosswalk generator has not been established. The three historical sheet exports in that inventory must not be identified solely by their file numbers with the supplements to the published source article.

The release used the same first three programs as Phase 2, so those files are stored once under [phase2_20261106/scripts](phase2_20261106/scripts). The two versions of `phase2_common.py` differ in how they locate files. The historical wrapper refers to the original directory layout and the three scripts stored under Phase 2. Run the current reconstruction from the repository root. Older scripts still refer to working documents and internal filenames that are absent from this distribution. Historical dependencies for those three programs were Python 3.9.25, pandas 2.3.1, NumPy 1.26.4 and SciPy 1.13.1.

The archived PXD052252 comparison calls an external prototype, `proteo_audit.py` (v0.1.1). Redistribution has not been authorized, so this step cannot be rerun from this repository alone. Figure S2 uses the retained table and does not require the prototype. The 16 historical crossings and the publication table share the same records. The publication table uses fewer fields and small differences in the last decimal places of four log-transformed odds ratios reflect numerical precision. The separate export program has not been identified.

See the [repository README](../README.md) for the current entry points, external inputs and scope of reconstruction.
