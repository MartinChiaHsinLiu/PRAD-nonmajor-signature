# 01. Data sources, versions and sample counts

This is the full provenance catalogue for every dataset that feeds into `report_signature_training_validation_v12.html`
(the 5-gene non-major-risk prognostic signature report). For each source: what it is, exactly which files/accessions were used,
when/how they were obtained, and the patient/sample counts that reach the final analyses. A short final section lists the
*additional* raw sources used only by the separate PTEN/CAF research line (file `14_separate_study_pten_caf_signature.md`),
for completeness.

Download automation for the core cohorts is in `scripts/dl0_icgc_manifest.py`-`dl6_icgc_merge.py` (generic ICGC/cBioPortal/GDC/
GEO fetchers) and is also re-implemented, cleaned and consolidated, in this repository's `download/*.sh` (the public
reproduction package). The raw files are **not** redistributed here; only md5s (`download/checksums.md5`) and, where the
derived product is small and the licence allows it, processed derivatives (e.g. `copy_number/*_segments_paper.tsv`).

## A. Training cohort

| Item | Source | Accession / file | Notes |
|---|---|---|---|
| TCGA-PRAD expression (signature) | UCSC Xena GDC hub | `TCGA-PRAD.star_tpm.tsv.gz` (GDC STAR TPM) + `gencode.v36.annotation.gtf.gene.probemap` | log2(TPM+1); primary tumour aliquots ("01A") only; this is the scale the locked signature was trained and is scored on |
| TCGA-PRAD expression (gene-universe / CAF-line use) | cBioPortal `prad_tcga_pan_can_atlas_2018` | `data_mrna_seq_v2_rsem.txt` | PanCanAtlas RSEM, log2(x+1); used for the common gene-universe filter, not for the signature's own score |
| TCGA-PRAD mutations, GISTIC2 CNA, structural variants | cBioPortal `prad_tcga_pan_can_atlas_2018` | MAF, GISTIC thresholded calls, hg19 segments | input to `ac1` (non-major classification) |
| TCGA-PRAD clinical (Gleason, pT, age, PFI) | GDC BCR Biotab (open access) | `nationwidechildrens.org_clinical_patient_prad.txt` (GDC file `06efd272-a76f-4703-98b8-dfa751c0f019`), `..._follow_up_v1.0_prad.txt` (file `e0389b2e-debe-4722-a334-a548ff6316d5`); PFI also cross-checked against the TCGA Clinical Data Resource (cBioPortal PanCanAtlas PFS) | |
| TCGA-PRAD pre-operative PSA | cBioPortal `prad_tcga_pub` (*Cell* 2015) | clinical table | only 159/385 non-major patients have a value (S6) |
| TCGA-PRAD ABSOLUTE tumour purity | GDC PanCanAtlas publication page | `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` (file `4f277128-f793-4354-a13d-30cc7fe9f6b5`) | DNA-based purity, independent of expression; used in S7.1/S7.2 |
| TCGA-PRAD DDR footprints (HRD score, FGA, LOH, aneuploidy, mutational signature 3, PARPi7, RPS) | GDC PanCan-DDR (Knijnenburg et al. 2018) | `TCGA_DDR_Data_Resources.xlsx`, sheet "DDR footprints" (file `5dd5a767-8f9f-4579-abee-b1306a4d0ad2`) | used only in S14.2 |
| **TCGA-PRAD MSI / TMB** | TCGA MSIsensor scores + TCGA nonsynonymous TMB (per-sample, PanCanAtlas-derived) | — | used by `ac1` |

**Resulting counts**: 475 primary tumours with GDC STAR TPM and PFI; of these **385 are "non-major" (70 PFI events, 65 within
60 months)** = the training set; 90 are "major" (17 events).

## B. Validation cohorts (kept in the final 3-cohort validation set)

| Cohort | Source | Platform / files | Expression scale | DNA data used for non-major calling | n (non-major) / events |
|---|---|---|---|---|---|
| **Stockholm** | GEO `GSE70770` (sub-series `GSE70769`); Ross-Adams et al., *EBioMedicine* 2015, doi:10.1016/j.ebiom.2015.07.017 | Illumina HT-12 v4 (`GPL10558`) series-matrix; 180 Affymetrix SNP6 CEL files (`GPL6801`: 89 tumours + matched blood/benign) | published log2 values, probes collapsed to gene symbol (highest-mean probe) | SNP6 copy number -> PTEN/HRR deep-deletion calls, calibrated vs. TCGA GISTIC -2 and confirmed by own mRNA (`ac4`, `gs8` infrastructure) | 78 / 32 |
| **CamCaP** | GEO `GSE70770` (sub-series `GSE70768`); same paper | Illumina HT-12 v4 (`GPL10558`); 456 Illumina HumanOmni2.5 IDAT files (`GPL16104`/`GPL20641`) | published log2 values, same processing as Stockholm | Omni2.5 copy number -> deep-deletion calls (`ac4`, `gs10` infrastructure) | 90 / 14 |
| **DKFZ** (early-onset) | cBioPortal `prostate_dkfz_2018`; Gerhauser et al., *Cancer Cell* 2018, doi:10.1016/j.ccell.2018.10.016 | WGS mutations; RNA-seq RPKM | RPKM converted per-sample to TPM (`RPKM / sum(RPKM) x 1e6`), then log2(TPM+1) | WGS mutation calls (Hotspot field) — no copy-number data available | 82 / 18 |

**Combined validation set: 250 patients, 64 BCR events** (the numbers v12 Sections 3-5 and S4-S5 report).

## C. Validation-cohort candidates inventoried but *not* kept in the final 3-cohort set

| Cohort | Source | Why not in the final validation set |
|---|---|---|
| CPC-GENE (PRAD-CA) | ICGC 25K release 28 (WGS ssm) | mutation-only DNA data, inventoried by `ac3`; excluded per the user decision recorded in v12 S10 ("validation 只取 3 個 cohort...使用者指定") |
| MSKCC 2010 | cBioPortal `prad_mskcc` | GISTIC deep-deletion-only DNA; gene list used for the shared gene universe only |
| PRAD-FR | ICGC 25K release 28 (WGS ssm) | mutation-only DNA; inventoried, not used as a modelling cohort |
| Belfast (`GSE116918`) | GEO; Almac prostate DSA array | no DNA data at all -> non-major status unknown; used **only** in the exploratory S14.5 (all tumours, not restricted to non-major) |
| Moffitt (`GSE54460`) | GEO; RNA-seq FPKM (FFPE) | same reason; used **only** in S14.5 |
| SU2C/PCF 2019, MSK-IMPACT | cBioPortal `prad_su2c_2019`, `prostate_msk_2024` | metastatic clinical-sequencing cohorts; a separate patient-level actionability census (`ac2`), not a BCR/PFI modelling cohort |

## D. Reference gene panels (GPS, CCP) and the NCCN rule

| Item | Source |
|---|---|
| GPS (Oncotype DX Genomic Prostate Score) | Klein et al., *Eur Urol* 2014 — published module genes and weights |
| CCP (Prolaris) | Cuzick et al., *Lancet Oncol* 2011 — published cell-cycle gene list, unweighted mean of the 28/31 genes present |
| NCCN HRR gene list (PROfound / olaparib, 14 genes) | Lynparza (olaparib) US prescribing information, section 2.1 (DailyMed, version 38, 2025-07-25) |
| NCCN HRR gene list (TALAPRO-2 / talazoparib, 12 genes) | FDA approval notice, 2023-06-20 |
| NCCN guideline version used to define "non-major" | *NCCN Guidelines for Patients: Advanced-Stage Prostate Cancer*, 2026 (based on NCCN Prostate Cancer v5.2026, 2026-01-23); local archive `data/raw/nccn/prostate-advanced-patient.pdf` |
| 15 FDA approval notices behind each biomarker-drug pairing (BRCA/HRR PARP inhibitors, MSI-H/TMB-H pembrolizumab, PSMA Lu-177, capivasertib/PTEN, NTRK/RET/BRAF/HER2 tumour-agnostic) | see the full reference list in v12 Supplementary **S2**, reproduced in `12_results_traceability.md` of this folder |

## E. TME, drug-prediction and gene-origin data (Supplementary S7-S9)

| Item | Source | Notes |
|---|---|---|
| Digital cytometry (TIMER, quanTIseq, MCP-counter, EPIC, xCell, ESTIMATE) | `immunedeconv` R package | run by `tm1_deconv.R`; CIBERSORT is **excluded from this repository** (Stanford licence; see `download/06_cibersort_manual.md`) |
| TIDE | `tidepy` 1.3.9 | run by `tm2_tide.py` |
| oncoPredict training panels | OSF `c6tfx`, `DataFiles.zip`; Maeser et al., *Brief Bioinform* 2021 | GDSC2 (805 cell lines, RMA log2, IC50), CTRP2 (829 cell lines, log2(TPM+1), AUC) |
| TISCH2 curated scRNA (prostate) | `tisch.compbio.cn`; Han et al., *NAR* 2023 | `PRAD_GSE141445` (Chen et al. 2021, 12 patients, 33,440 cells), `PRAD_GSE176031` (11 patients, 18,807 cells; TISCH2 archive mislabelled `PAAD_`, content confirmed prostate), `PRAD_GSE137829` (CRPC, Dong et al. 2020, 6 patients); mean expression per cell type only, no per-cell matrix downloadable |
| Human Protein Atlas | `proteinatlas.org`; Uhlen et al., *Science* 2015, CC BY-SA 4.0 | single-cell RNA (nCPM by normal-tissue cell type) and IHC images, fetched by `ce3`/`ce4` |

## F. Liquid-biopsy feasibility data (Supplementary S8)

| Item | Source | n |
|---|---|---|
| GTEx v10 (same-donor prostate + whole blood) | GTEx Portal | 246 donors |
| GSE67980 | Miyamoto et al., *Science* 2015, doi:10.1126/science.aab0917 | 77 lineage-confirmed single CTCs (13 patients), 5 leukocytes, 12 bulk primary tumours |
| GSE153514 | León-Mateos et al., *J Clin Med* 2020, doi:10.3390/jcm9072066 | 9 mCRPC patients (baseline + progression) + 6 healthy-donor backgrounds, EpCAM-enriched |
| GSE115501 | Liu et al., *Cancers* 2019, doi:10.3390/cancers11121910 | 136 cells, 10 patients — **fails epithelial-identity QC here, excluded from interpretation** |

## G. Single-cell and spatial data for the gene-origin and main-result-6 analyses (Section 6, S14.6)

| Item | Source | n |
|---|---|---|
| Primary prostate-cancer scRNA (processed: `data/proc/sc/sc5_primary_annotated.rds`) | GEO `GSE181294`, `GSE193337`, `GSE157703` | 177,039 cells, 47 samples |
| Visium spatial | GEO `GSE278936`; Kiviaho et al. 2024 | 17 treatment-naive prostate-cancer + 4 BPH sections |

## H. Additional raw sources used **only** by the separate PTEN/CAF research line (file 14)

CCLE/DepMap 24Q4 (`depmap.org`), LINCS/CMap (`signatureSearch`, GSE92742 level-5, EH3226/EH3233), DGIdb (`dgidb.org` GraphQL
API), GSE297742 (YUHS), `prad_eururol_2017` (EurUrol/SMMU), GSE244267 (independent CAF check), GSE288484 (Basurto, PTEN IHC).
These are **not** inputs to `report_signature_training_validation_v12.html` and are documented in file 14 only.
