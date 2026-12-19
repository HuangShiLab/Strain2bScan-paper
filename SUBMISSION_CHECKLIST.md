# Submission checklist

Target journal: **Microbiome** (BMC; primary). Backup: **Nature Microbiology**, **Microbiome**-scope alternatives (mSystems, Genome Biology).

## Completed

- [x] Authors, affiliations, corresponding author and email.
- [x] Funding award number (32572519; funder name to be confirmed by authors).
- [x] Author contributions using the standard two-author CRediT-style template.
- [x] Data and code availability with versioned repository tag (`results-simplified-2026-12-17`).
- [x] Figures 1–11 and Supplementary Figures S1–S6, all cited in the main text.
- [x] Tables 1–9 and Supplementary Tables S1–S22, all cited in citation order.
- [x] References renumbered by first appearance through the 2025–2026 literature; DOIs checked for Mash, sourmash and ART.
- [x] Methods for current Strain2bScan, StrainScan, inStrain and StrainGST comparators.
- [x] Gate-calibration and ported-layer results moved into Results; internal file paths removed.
- [x] Benchmark hardware/environment paragraph (16-core arm64 Apple Silicon, 51 GB RAM; emulation caveat).
- [x] Binary MiB/GiB units stated in Methods and applied in Tables 1–3 and 9.
- [x] Failure-aware and database-resolution benchmark sensitivity.
- [x] Frozen artifact checksums and manuscript claim checks (`check_manuscript_claims.py` passes).
- [x] Fig 11H any-shared panel regenerated from correct data; Fig 10B/C denominators and labels fixed.
- [x] Fig 03/Fig 05/Fig 09/Fig 10 rendered at 183 mm with >=5 pt PDF text and nature-figure collision audits; Fig 04/Fig 11 remain dense but reviewable.
- [x] Banned-vocabulary scan clean; em-dash usage within policy.
- [x] Readable DOCX with embedded figures and tables.

## Author action required before submission

- [ ] Confirm the funder name for award 32572519 (not recorded in the repository).
- [ ] Add ORCID identifiers if required by the target journal.
- [ ] Deposit the Zenodo package (manifest and checksums prepared in `results/monkey_spatial_148/`) and insert the DOI.
- [ ] Confirm Microbiome figure/table formatting and reference style at submission (numbered citations already used).
- [ ] Add any journal-specific competing-interest, ethics/data-use and acknowledgements statements.

## Recommended but not blocking

- [ ] Run a native Linux/x86_64 StrainScan timing benchmark to remove the emulation caveat.
- [ ] Restore raw inStrain genome tables and run call-filter sensitivity.
