# A 5-gene prognostic signature for non-major-risk prostate cancer

Code to reproduce the analyses of the paper from public data only. A step-by-step guide for reviewers is in **[how_to_repeat.html](how_to_repeat.html)**
(open it in a browser).

**Non-major-risk tumours** are primary prostate adenocarcinomas without any biomarker that the NCCN Prostate Cancer guideline (v5.2026)
matches to a targeted drug (HRR alterations, MSI-H / dMMR, TMB ≥ 10) and without an FDA tumour-agnostic target (NTRK / RET fusion,
BRAF V600E, ERBB2 amplification). The signature was trained in TCGA-PRAD (PFI) and validated in Stockholm, CamCaP and DKFZ (BCR). Each
cohort is analysed on its own.

## Quick start

```bash
# 1. software: R 4.6.0 + Bioconductor 3.23, Python 3.14, ImageMagick 7
Rscript environment/install_R_packages.R
pip install -r environment/python_requirements.txt
# 2. data (about 27 GB, all public); CIBERSORT.R + LM22.txt by hand (licence): download/06_cibersort_manual.md
bash download/download_all.sh
# 3. analysis (about 3-4 h on 24 cores)
bash run_all.sh                    # PRAD_RESEGMENT=1 also recomputes the copy-number segments (several hours more)
```

Tables are written to `results/tables/`, figures to `results/figures/`.

## Layout

| Path | Content |
|---|---|
| `download/` | one script per data source, sample manifests for the GEO raw arrays, md5 of every input file used in the paper |
| `R/00_setup.R` | paths, constants (NCCN gene lists), score definitions (5-gene signature, GPS, CCP) |
| `R/01`–`R/22`, `python/` | the analysis steps, in the order of `run_all.sh` (numbering follows the order features were added; not every number 1-22 is used) |
| `signature/locked_signature_genes.tsv` | the locked 5-gene signature (genes and weights) used in every analysis |
| `copy_number/` | Stockholm (SNP6) and CamCaP (Omni2.5) copy-number segments used in the paper (see below) |
| `scrna/` | small derived tables (pseudobulk, cell-type, Visium) behind main result 6 (signature in malignant vs benign luminal scRNA), used by default by `R/22_scrna_malignant.R`; see its header for how they were derived and why the raw-data recompute is not provided |
| `environment/` | R and Python package versions, installer |

## The locked signature

| Gene | Weight |
|---|---|
| FEN1 | +0.533 |
| RPS6KA4 | +0.527 |
| PTER | −0.400 |
| GHDC | −0.377 |
| SLC16A9 | −0.314 |

Score = Σ weight × log2 expression (log2(TPM + 1) for RNA-seq, the distributed log2 values for Illumina arrays); high risk = score above
the cohort median. The signature was locked on 2026-11-11 before any validation cohort was scored. `R/07_train_signature.R` documents the
training procedure; its stability selection ran in parallel without reproducible random-number streams, so a re-run can select a
different 4th / 5th gene (see the script header and how_to_repeat.html). All other steps read the locked file.

## Copy-number segments

Steps 2-3 derive copy-number segments from the raw GEO arrays. The CBS segmentation uses random permutations and the original run had
no seed; recomputing (now seeded) reproduces all CamCaP calls and 88 / 89 Stockholm calls, with one borderline tumour changing class
(Stockholm non-major 79 instead of 80). The segments of the paper are therefore included in `copy_number/` and used by default;
`PRAD_RESEGMENT=1 bash run_all.sh` recomputes them.

## Licence

Code: MIT (see `LICENSE`). The input data are public and are not redistributed here (except the derived copy-number segments in
`copy_number/`); their own terms apply. CIBERSORT.R and LM22 are not included (Stanford licence).
