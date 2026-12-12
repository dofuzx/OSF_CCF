# OSF_CCF V1.4 — reproducibility package

Versioned research artifacts accompanying the mSystems manuscript.
This folder corresponds to `reproducibility_package/` in the OSF_CCF GitHub
repository at tag V1.4. All files are open; no dbGaP-controlled data are
redistributed here.

## Directory map

- `verification_records/` — VER-2026-01 to VER-2026-05, English records only.
- `figures/` — 4 main and 7 supplementary figures (300 dpi PNG).
- `figure_1_source/` — primary eight-accession meta-analysis tables and the
  portable rendering script. Run `python render_figure1.py`; output goes to
  `../figures/Figure_1.png` and `Figure_1.pdf`.
- `locked_gate_audit/` — locked 261-cell gate code, deprecated 518-cell
  provenance, and P2 audit runner (local commit `f741e1b`).
- `gate_parameters/` — marker-expression cutoffs and threshold-grid counts.
- `analysis_scripts/` — analysis, QC and replay scripts cited by the
  verification records; manuscript-authoring and QA scripts are excluded.
- `replay_results/` — author-performed single-cell replay results and
  verification-stage comparison tables cited by VER-2026-03/04/05.
- `derived_tables/` — STORMS checklist and corrected accession-level tables.
- `archived_inputs/` — read-only archived inputs cited by the verification records:
  M2b gate summary (VER-2026-02) and the two per-cohort species tables
  used for the accession-level meta-analysis (VER-2026-04).
- `Supplementary_Materials/` — supplementary methods/results and transparency/audit
  documents; companion to the manuscript, with no manuscript version label.

## Provenance

- V1.3 analysis code: https://github.com/dofuzx/OSF_CCF/tree/V1.3
- V1.3 DOI: 10.5281/zenodo.24758581 (supersedes V1.2.2, 10.5281/zenodo.24459742)
- V1.4 analysis code: https://github.com/dofuzx/OSF_CCF/tree/V1.4 (commit e892c73d357bd9b7694d0ae103f414e4b640192e, released 12 December 2026)
- V1.4 DOI: 10.5281/zenodo.25128646 (published 12 December 2026)
- Preregistration: 10.17605/OSF.IO/8GYQW

The V1.4 tag/commit and Zenodo DOI above are the final values cited in the
manuscript; no placeholder remains. The manifest needs no DOI field.

## Completeness note

The manuscript document is intentionally not part of this artifact deposit; the
deposit contains only reproducible materials (code, scripts, verification
records, figures, supplementary materials, and archived inputs). The V1.4 Git
tag/commit and the Zenodo DOI are assigned and recorded above. Do not use an
older SHA-256 manifest from the journal submission package: it references
filenames that do not exist in this deposit. Use `SHA256_MANIFEST_V1.4.txt`
from this directory.
