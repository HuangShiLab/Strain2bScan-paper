# Figure layout

- `numbered/` is the publication figure set. It contains final Figures 1–11, Supplementary Figures
  S1–S6, and `MANIFEST.tsv` with PNG/PDF SHA-256 checksums.
- `source_panels/` contains only the current panel images used to build `numbered/`. Regeneration
  scripts write here; `scripts/number_figures.py` writes the final set to `numbered/`.

Superseded figures are in `../archive/legacy_figures/`.


## Figure QA

Primary PDFs are audited for rendered text collisions and PDF glyph floor with the local `nature-figure` tooling. Fig 5 and Fig 10 now pass with 0 collision findings; editable SVG companions are retained for the regenerated 183-mm figures.

## Release QA (latest)

All 17 numbered PDFs now pass the nature-figure rendered collision audit with `0 fail / 0 warn`.
All 17 also pass the PDF text floor audit at >=5 pt. QA outputs are generated with
`requirements-figure-qa.txt` and the local nature-figure scripts.
