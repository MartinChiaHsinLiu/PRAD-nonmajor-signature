# `analysis/` — full provenance and code behind `report_signature_training_validation_v12.html`

This folder documents, in detail, every data source, processing step and statistical result behind the project's current
5-gene non-major-risk prognostic-signature report (`non-major-risk-PRAD/report_signature_training_validation_v12.html`,
2026-11-28), using the **original research code** in the project's `scripts/` directory (144 files, ~10,100 lines; R and
Python). It was written so that the details needed for a manuscript's Methods, Results and Supplementary text — exact data
versions, sample counts, processing choices, and which script produced which number — can be looked up directly, instead of
re-derived from the HTML report or re-read from the raw scripts each time.

**Relationship to the rest of this repository**: the top-level `download/`, `R/` and `python/` folders are a separate,
cleaned-up **public reproduction package** (see the repository's own `README.md` and `how_to_repeat.html`) — a consolidated
rewrite covering the cohorts and steps kept in the formal manuscript. This `analysis/` folder instead documents the
**original, dated research scripts** that actually produced every number in v12, including iterations, sensitivity checks,
abandoned branches and exploratory supplementary analyses that are not part of the public reproduction package. The two should
agree on every shared number; where the public package's simplified re-implementation differs in scope (e.g. it does not
cover the liquid-biopsy, PTEN-subgroup, S13 or S14 analyses, nor the scRNA main result 6, none of which exist in that package
as of its last update), this folder is the complete record.

## How to use this folder

- **Start with `01_data_sources_and_versions.md`** for a single table of every raw data source (accession/file, download
  date, version, resulting sample count) used anywhere in v12.
- **Go to `12_results_traceability.md`** for the master cross-reference: v12's own section order, each result mapped to its
  script(s), data and statistical method, with every external reference v12 cites reproduced in full. This is the fastest way
  to find "which script made this number" or "what is the citation for this claim".
- **Files `02`-`11`** hold the full source code of every script that feeds `report_signature_training_validation_v12.html`,
  grouped by pipeline stage, each with an introduction explaining the method (largely drawn from the scripts' own very
  detailed header comments, which were written as the analysis was run and already read like a methods section).
- **Files `13`-`14`** catalogue the *remaining* scripts in `scripts/` — companion reports on the same patients that are not
  cited by number in v12 (file `13`), and a **completely separate research line** (PTEN loss -> CAF-high stroma; file `14`)
  that happens to share this `scripts/` directory and must not be confused with the 5-gene signature results documented here.

## File index

| File | Contents | v12 sections covered |
|---|---|---|
| `01_data_sources_and_versions.md` | full data catalogue | (all) |
| `02_cohort_definition_actionability.md` | downloads; NCCN non-major rule (`ac1`-`ac4`) | 1, S2, S3 |
| `03_cohort_building_flowcharts.md` | cohort objects; flow charts | 1, S2, S3 |
| `04_signature_training.md` | stability selection + ridge lock (`ml1`, `ml2`, `ml7`, `ml9`) | 2, S3 |
| `05_main_validation_results.md` | training/validation Cox, KM, report builders `ml3`-`ml6`, `ml8`, `ml10`-`ml15`, `ml21`-`ml22` | 2-4, S1, S4-S5 |
| `06_psa_tme_cellorigin.md` | PSA (`ml16`); TME independence + gene origin (`ml17`, `ml18`, `ce1`-`ce4`, `tm1`, `tm2`) | S6, S7 |
| `07_liquid_biopsy.md` | GTEx blood, CTC datasets (`ml19`, `ld1`, `ld2`) | S8 |
| `08_drug_response.md` | oncoPredict + ranked candidate drugs (`tm8`, `tm9`, `dr1`-`dr6`) | 5, S9 |
| `09_pten_subgroup.md` | PTEN-loss exclusion re-evaluation (`pt1`, `ps1`-`ps2`); abandoned PTEN-branch retrain (`pt2`-`pt4`) | S11 |
| `10_correlation_incremental_value.md` | signature vs GPS/CCP correlation and incremental value (`ml23`-`ml26`) | S12, S13 |
| `11_extended_sensitivity_s14_and_scrna.md` | nested CV, HRD, pathways, definition sensitivity, Belfast/Moffitt, scRNA/Visium (`ex1`-`ex10`, `sc1`-`sc5`, `sp1`) | S14, main result 6 |
| `12_results_traceability.md` | **master index**: every v12 result -> script -> data -> stats -> references | all |
| `13_companion_reports_not_in_v12.md` | Aim1/Aim2 mechanistic drug/TME reports, CCLE cell-line branch — related but not cited by number in v12 | (none; companion reports) |
| `14_separate_study_pten_caf_signature.md` | **different study**: PTEN loss -> CAF-high stroma signature | (none; separate paper) |

## Conventions used throughout this folder

- Every script is shown with its full, unmodified source code from `scripts/`, preceded by its complete leading comment block
  (the original author's own description — data, method, output files), which is reproduced because it is already detailed
  enough to serve as draft methods text.
- "Non-major-risk" always means: no NCCN-guideline biomarker-matched drug and no FDA tumour-agnostic target, under NCCN
  Prostate Cancer v5.2026 (2026-01-23) — see `02_cohort_definition_actionability.md` for the exact rule.
- Sample sizes quoted here are the ones recomputed directly from the analysis files by `fc1_tcga_flow_counts.R`, not
  hand-counted, so they are guaranteed to match the pipeline that produced v12.
- CIBERSORT.R and LM22.txt (used by `tm1_deconv.R`) are excluded from this documentation and from this repository, as they are
  under a Stanford licence that forbids redistribution (same exclusion as the repository's public reproduction package; see
  `download/06_cibersort_manual.md`).
