# Submission checklist

Target journal: **Microbiome** (BMC; primary). Backup: **Nature Microbiology**, **Microbiome**-scope alternatives (mSystems, Genome Biology).

## Completed

- [x] Figure QA round 7: exact 176 mm widths, >=6 pt text floor, coincident-series markers (Fig 7, Fig S3), missing legends added (Fig 10B, Fig S1), cryptic annotations replaced (Fig 9C "not run"), crossing leader lines removed (Fig 1C, Fig S4A), bar gaps restored (Fig S5, Fig S6), panel titles shortened to fit (Fig 4, Fig 11), captions updated for the truncated Fig 6 axis and the Fig S4 gate band.
- [x] Figure QA round 8 (independent visual pass of all 17 rendered PDFs): Fig 7 column gutter widened and duplicated metric labels removed (panel D tick labels were crowding panel C); Fig 10D "chance" label lifted clear of the 1/8 line; every other figure confirmed clean at final size.

- [x] Authors, affiliations, corresponding author and email.
- [x] Funding award number (32572519; funder name to be confirmed by authors).
- [x] Author contributions using the standard two-author CRediT-style template.
- [x] Data and code availability with versioned repository tag (`results-simplified-2026-12-17`).
- [x] Figures 1–11 and Supplementary Figures S1–S6, all cited in the main text.
- [x] All 17 figures rebuilt at 176 mm double-column width (114 mm for the two single-column supplements) with the house palette; legend panel letters re-verified against the rendered panels (Fig 1 A–C, Fig 3 A–D, Fig 7 A–D, Fig 8 A–D, Fig 9 A–D, Fig 10 A–E, Fig 11 A–I).
- [x] Figure collision audit: no text–text collisions in any of the 17 figures; remaining text–stroke flags are gridlines/legend-handle false positives confirmed by final-size visual review.
- [x] BMC structure: structured abstract (Background/Results/Conclusions), 7 keywords, Background, Results, Discussion, Conclusions, Methods, Declarations (ethics, consent for publication, data availability, competing interests, funding, authors' contributions, acknowledgements).
- [x] ZipStrain (Genome Biology 2026, doi:10.1186/s13059-026-04391-6, published 2026-12-21) positioned as a mapping-based complement; Genome Biology DOI verified through Crossref; Table 9 row and Discussion paragraph state the mode-specific inStrain benchmark (16x profiling, 2.8x/175x/664x single-genome standard/CPU/GPU, 10x all-genomes; 25,000 samples in ~16 h on one A100) rather than the headline "500x" alone, and the Discussion explains why the marker-gene accuracy critique does not transfer to genome-wide 2bRAD tags. No algorithm change made before submission (LIS/IBS/gene-level constructs are written as future work).
- [x] Newly surfaced results written into the text: 99.9% host boundary (F1 0.095), MSA-1005/MSA-1007 clean-mock deficits, *K. pneumoniae* F1 0.286 vs 0.889, StrainGST P/R 1.0 at all depths, 43.7% macaque no-call rate.
- [x] Repeated-measures scope stated for the saliva (32 libraries / 8 subjects) and rhesus (128 libraries / 4 animals) PERMANOVA results; LI-enrichment confound with species biogeography stated.
- [x] Cover letter drafted (`manuscript/cover_letter.md`).
- [x] Tables 1–9 and Supplementary Tables S1–S22, all cited in first-mention order (verified mechanically on the assembled manuscript in round 8). Round 8 found S20/S21 cited only in the Fig 5 legend and out of sequence; they are now cited in the Fig 5 Results paragraph and the supplementary tables were renumbered monotonically (old S20/S21 -> S8/S9; old S8–S19 -> S10–S21) with the table blocks reordered to match. Reference [10]/[11] swapped so Sahil 2026 precedes ZipStrain in first-appearance order.
- [x] References renumbered by first appearance through the 2025–2026 literature; all 25 DOIs resolved through Crossref and matched to first author, year and title. Three wrong DOIs corrected in round 8 (Truong 2017 -> 10.1101/gr.216242.116; Wang 2012 2b-RAD -> 10.1038/nmeth.2023; Sun 2022 2bRAD-M -> 10.1186/s13059-021-02576-9); software URLs and both GitHub repositories return HTTP 200.
- [x] Methods for current Strain2bScan, StrainScan, inStrain and StrainGST comparators.
- [x] Gate-calibration and ported-layer results moved into Results; internal file paths removed.
- [x] Benchmark hardware/environment paragraph (16-core arm64 Apple Silicon, 51 GB RAM; emulation caveat).
- [x] Binary MiB/GiB units stated in Methods and applied in Tables 1–3 and 9.
- [x] Failure-aware and database-resolution benchmark sensitivity.
- [x] Frozen artifact checksums and manuscript claim checks (`check_manuscript_claims.py` passes).
- [x] Fig 11H any-shared panel regenerated from correct data; Fig 10B/C denominators and labels fixed.
- [x] All 17 figures exported at an exact journal width (176 mm) via an iterative tight-bbox fit, so no figure is shrunk at typesetting; every body-text run is >=6 pt at final size (only mathtext log-axis exponents are smaller).
- [x] Banned-vocabulary scan clean; em-dash usage within policy.
- [x] Readable DOCX with embedded figures and tables.

## Author action required before submission

- [x] Funder for award 32572519 confirmed by the author (2026-12-28): National Natural Science Foundation of China.
- [x] ORCID iD added to the title block for the corresponding author (Shi Huang, 0000-0002-7529-2269; verified to resolve to Shi Huang via the ORCID public API). Yufeng Zhang has no ORCID on file; add only if the submission form requires one.
- [x] Funding declaration already reads "National Natural Science Foundation of China (award 32572519)"; confirmed correct.
- [x] First-author email added to the title block (Yufeng Zhang, yfz96@connect.hku.hk, author-supplied 2026-12-28).
- [x] Suggested-reviewer line removed from the cover letter (the journal does not request them); add names only if the submission form asks.
- [x] Zenodo DOI: author confirmed (2026-12-28) that it is not needed before submission. The Availability statement already says the DOI will be assigned on acceptance; nothing to insert.
- [ ] Confirm Microbiome figure/table formatting and reference style at submission (numbered citations already used).
- [ ] Add any journal-specific competing-interest, ethics/data-use and acknowledgements statements.

## Recommended but not blocking

- [ ] Run a native Linux/x86_64 StrainScan timing benchmark to remove the emulation caveat.
- [ ] Restore raw inStrain genome tables and run call-filter sensitivity.
