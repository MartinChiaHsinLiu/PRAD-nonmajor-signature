# 12. Results traceability: every result in v12, mapped to its script, data and references

This file walks `report_signature_training_validation_v12.html` section by section, in its own order, and for every
reported result gives: **which script computed it**, **which data it used**, **the statistical method**, and **external
references**, so that a Methods/Results section for a paper can be written directly from this table without having to re-derive
anything. Script source code is in files `02`-`14` of this folder (see the index in `00_README.md` for which file holds which
script). Version history (why a result changed between report v2 and v12) is in `11` of this folder's intro text and in the
scripts' own headers; v12's own "S15. 版本變更紀錄" is reproduced verbatim at the end of this file.

Throughout, **"no z-score"** is a deliberate, repeated design choice (user rule, 2026-11-11/12): the signature, GPS and CCP are
always computed from the *same* input expression values (log2(TPM+1) for RNA-seq, published log2 intensities for arrays) with
no further standardisation, so that the same fixed, locked weights can be applied to any new cohort without re-fitting anything
cohort-specific. High/low risk is always "above vs. at-or-below **that cohort's own** median", never a fixed numeric cutoff.
Follow-up is truncated at 60 months from report v3 onward (events after 60 months are censored at 60 months).

---

## Main results

### 1. Patient-selection flow chart ("病人篩選流程")

- **Result**: TCGA-PRAD non-major training set = 385 patients (70 PFI events; 65 within 60 months); each exclusion box's data
  source is colour-coded (mutation / MSI / TMB / copy number / fusion).
- **Scripts**: `ac1_tcga_nccn_actionability.R` (classification) -> `ml0_build_data.R` (merge) -> `ml7_tpm_signature.R` (TPM
  restriction) -> `fc1_tcga_flow_counts.R` (recomputes every box's count from those same files) -> `fc2_tcga_flowchart.py`
  (figure).
- **Data**: see `01_data_sources_and_versions.md` section A.
- **Stats**: counting only; no inferential statistics.
- **File**: `03_cohort_building_flowcharts.md`.

### 2. Building the 5 genes ("5 基因 signature 的建立")

- **Result**: FEN1 (+0.533), RPS6KA4 (+0.527), PTER (-0.400), GHDC (-0.377), SLC16A9 (-0.314); selection frequency 0.37-0.47 of
  500 stability-selection sub-samples; TCGA median log2(TPM+1) 3.63-5.97.
- **Each gene's individual Cox performance**, per cohort, with multivariable HR adjusted for Grade Group + pT3 (CamCaP: GG only)
  — the per-gene table and KM curves.
- **Scripts**: `ml7_tpm_signature.R` (the lock itself) -> `ml21_main_results.R` (per-gene Cox/KM statistics and forest-plot
  coefficients, cited by v12 S15 as *"主要結果 scripts/ml21_main_results.R（統計、各基因 KM、forest plot、S1）"*).
- **Data**: TCGA-PRAD GDC STAR TPM, 385 non-major patients, PFI; validation cohorts as in section B of `01_data_sources...`.
- **Stats**: Cox PH (univariable HR + Wald p, log-rank p; multivariable HR adjusted for GG 1-5 as factor + pT3).
- **References**: no external method citation beyond the signature-building pipeline itself (stability selection: Meinshausen
  & Buhlmann 2010-style frequency threshold, implemented with `glmnet` LASSO-Cox; ridge weights via `glmnet` alpha=0).
- **File**: `04_signature_training.md` (the lock) + `05_main_validation_results.md` (the per-gene statistics).

### 3. Training cohort vs. GPS/CCP ("Training cohort：與其他方法比較")

- **Result**: signature HR 4.28 (2.37-7.74), log-rank p 1.5e-7, apparent (training) C 0.780; GPS HR 1.79 (p 0.022), C 0.637;
  CCP HR 2.20 (p 0.002), C 0.634. After adjusting for GG+pT3, only the signature remains significant (HR 2.84, p 0.001).
- **Script**: `ml21_main_results.R`.
- **Caveat stated explicitly in v12**: this is the signature's own training set, so these numbers are *apparent* (optimistic)
  performance, not comparable in strength to GPS/CCP's numbers here (GPS/CCP use fixed published weights and are therefore
  "independently" evaluated even in TCGA). The honest, cross-validated TCGA performance is in S14.1 (section 14 below).
- **References**: GPS (Klein et al., *Eur Urol* 2014); CCP (Cuzick et al., *Lancet Oncol* 2011).
- **File**: `05_main_validation_results.md`.

### 4. Validation cohorts vs. GPS/CCP, each cohort separate ("Validation cohorts：與其他方法比較")

- **Result** (per cohort, HR high vs low / log-rank p / adjusted HR):
  - Stockholm: signature 2.62 (p 0.007) / adj. 1.82 (p 0.159); GPS 2.12 (p 0.035) / adj. 1.26 (p 0.585); CCP 2.01 (p 0.051) /
    adj. **2.51 (p 0.027)**.
  - CamCaP: signature 2.44 (p 0.101, GG-only adjustment, pT missing for 89/90); GPS 2.03 (p 0.197); CCP 2.42 (p 0.106).
  - DKFZ: signature 2.16 (p 0.114); **GPS 6.54 (p 6.6e-4)**, adj. 2.13 (p 0.312); CCP 1.85 (p 0.197).
- **Script**: `ml21_main_results.R` (statistics), `ml14_binary_cox_v2.R` run with `TRUNC_M=60` (the Kaplan-Meier figures;
  cited by v12 S15: *"KM（signature、GPS、CCP）scripts/ml14_binary_cox_v2.R（TRUNC_M=60）"*).
- **Noted caveat**: CamCaP's and DKFZ's GG1 stratum has zero events within 60 months, so the Grade-Group coefficient is not
  estimable in the multivariable model for those two cohorts (the signature-group coefficient still is) — a modelling detail
  unchanged since report v3.
- **File**: `05_main_validation_results.md`.

### 5. Candidate drugs for high-risk patients ("藥物反應分析")

- **Result**: 15 drugs (1 GDSC2, 14 CTRP2) pass in >= 3 of 4 cohorts, high-risk predicted more sensitive, same direction, ranked
  by signed Stouffer p; full ranked table and references reproduced in `08_drug_response.md`'s intro. Only **docetaxel**
  (rank 15) is current prostate-cancer standard-of-care, and it is the one drug that loses consistency after GG adjustment.
- **Scripts**: `tm8_oncopredict.R` (predictions) -> `tm9_drug_compare.R` (per-cohort comparison) -> `dr5_core_drugs.R` (final
  ranked list; v12 S9/S15 cite this script and `results/drug/dr5_core_drugs.tsv` directly).
- **Companion full report**: `non-major-risk-PRAD/report_drug_ranking_highrisk.html` (per-cohort detail, built by `dr2`/`dr6`).
- **References**: oncoPredict (Maeser et al., *Brief Bioinform* 2021); GDSC2/CTRP2 panels (via oncoPredict OSF `c6tfx`); each
  drug's target/mechanism annotation (GLDS Harmonized Compound Data) and clinical-stage annotation are in the table itself.
- **File**: `08_drug_response.md`.

### 6. Single-cell: malignant vs. benign luminal cells (v12's new main result, added 2026-11-28)

- **Result**: signature score higher in malignant luminal cells than the same patient's adjacent-normal luminal cells (7/7
  patients higher, p 0.016 — the smallest p achievable with n=7 paired Wilcoxon) and than healthy-donor luminal cells (p
  0.008); directionally concordant but not significant vs. the same tumour's own benign luminal cells (5/7, p 0.16). Driven
  mainly by RPS6KA4 (up in malignant cells) and SLC16A9 (down).
- **Scripts**: `ex6_sc_spatial.R` (pseudobulk construction) -> `ex9_sc_malignant_main.R` (this comparison; v12 S15/section text
  cite both explicitly: *"程式：scripts/ex6_sc_spatial.R（pseudobulk）、scripts/ex9_sc_malignant_main.R（本節）；結果
  results/ex/ex9_sc_malignant.tsv"*).
- **Data**: project-processed primary prostate-cancer scRNA (`GSE181294`, `GSE193337`, `GSE157703`; 177,039 cells, 47 samples),
  used with the user's explicit permission recorded 2026-11-28.
- **Correction note**: this result also corrects a statement in the v11 Supplementary S14.6 ("5 genes have the highest
  fraction of expressing cells in malignant luminal cells") that was confounded by sequencing depth (malignant luminal cells
  have ~5.7x the UMI/cell of other types); the corrected, depth-normalised (pseudobulk log2(CPM+1)) comparison is this
  section, not the earlier per-cell detection-rate statistic.
- **File**: `11_extended_sensitivity_s14_and_scrna.md`.

---

## Supplementary

### S1. Signature applied to all TCGA-PRAD ("5 基因 signature 套用到全部 TCGA-PRAD")

- **Result**: all tumours (n 475, 82 events) HR 3.79 (2.29-6.28), adjusted 2.34 (p 0.002); major-only subgroup (n 90, 17
  events, i.e. patients the signature never saw) HR 1.86 (p 0.202, not significant) while GPS/CCP *are* significant
  unadjusted in that subgroup. v12's own limitation note: 81% of "all tumours" are the training non-major patients, so this
  result is still mostly apparent performance; the major-only subgroup is the only truly held-out TCGA test, and the signature
  is not shown to generalise there.
- **Script**: `ml21_main_results.R` (same script that produces the main-text S1 table).
- **File**: `05_main_validation_results.md`.

### S2. NCCN guideline vs. the TCGA-rule comparison diagram ("NCCN 指引流程與本研究 TCGA 條件對照")

- **Result**: a side-by-side figure plus 15 numbered references. Basis version: **NCCN Prostate Cancer v5.2026 (2026-01-23)**,
  via the public patient guideline PDF (local archive `data/raw/nccn/prostate-advanced-patient.pdf`: biomarker testing p.23,
  mHSPC Guide 7 p.51, mCRPC Guide 9 p.54 — printed page numbers). The professional guideline (login-gated) was not read
  directly; post-v5.2026 changes (mCSPC BRCA2 niraparib/abiraterone; V1.2027 capivasertib/PARP adjustments) come only from two
  secondary reports (ASCO Post; a patient-advocacy Substack), flagged as unverified against the NCCN original. One
  **discrepancy is flagged explicitly**: FDA approved capivasertib + abiraterone for PTEN-deficient mHSPC on 2026-06-12 — after
  this project's non-major rule was fixed — so PTEN loss is **not** excluded from the main non-major definition (addressed
  separately in S11).
- **Script**: `fc3_nccn_flowchart.py`.
- **Full reference list** (as numbered in v12 S2):
  1. NCCN Guidelines for Patients: Advanced-Stage Prostate Cancer, 2026 (based on NCCN v5.2026, 2026-01-23).
  2. NCCN Clinical Practice Guidelines in Oncology: Prostate Cancer (professional version; not read for this report).
  3. Barbor M. "2026 NCCN Clinical Practice Guidelines in Oncology: key updates across tumor types." *The ASCO Post*, 2026-05-25 (secondary).
  4. "Prostate Blog Monthly: NCCN Prostate Cancer V1.2027" (2026-10-12) (patient-advocacy blog; secondary, unverified).
  5. FDA approves olaparib for HRR gene-mutated mCRPC, 2020-05-19 (PROfound); 14-gene list from Lynparza PI section 2.1.
  6. FDA approves olaparib + abiraterone/prednisone for BRCA-mutated mCRPC, 2023-05-31 (PROpel).
  7. FDA approves niraparib + abiraterone acetate/prednisone for BRCA-mutated mCRPC, 2023-08-11 (MAGNITUDE).
  8. FDA approves niraparib + abiraterone acetate/prednisone for BRCA2-mutated mCSPC, 2025-12-12 (AMPLITUDE).
  9. FDA grants accelerated approval to rucaparib for BRCA-mutated mCRPC, 2020-05-15 (TRITON2).
  10. FDA approves talazoparib + enzalutamide for HRR gene-mutated mCRPC, 2023-06-20 (TALAPRO-2); 12-gene list in the notice.
  11. FDA grants accelerated approval to pembrolizumab, first tissue/site-agnostic indication (MSI-H/dMMR), 2017-05-23.
  12. FDA approves pembrolizumab for TMB-H solid tumors (TMB >= 10 mut/Mb), 2020-06-16.
  13. FDA approves Pluvicto for mCRPC, 2022-03 (VISION); expanded 2025-03 (PSMAfore).
  14. FDA approves lutetium Lu177 vipivotide tetraxetan + ARPI (PSMAddition), 2026-07-31.
  15. FDA approves capivasertib + abiraterone/prednisone for PTEN-deficient mHSPC, 2026-06-12 (CAPItello-281; VENTANA PTEN SP218 IHC).
  16. FDA approves larotrectinib for NTRK-fusion solid tumors, 2018-11-26.
  17. FDA approves selpercatinib for RET-fusion-positive solid tumors, 2022-09-21.
  18. FDA grants accelerated approval to dabrafenib+trametinib for BRAF V600E solid tumors, 2022-06-22.
  19. FDA grants accelerated approval to fam-trastuzumab deruxtecan-nxki for HER2 (IHC 3+) solid tumors, 2024-04-05.
- **File**: `02_cohort_definition_actionability.md` (the classification logic these references justify) and
  `03_cohort_building_flowcharts.md` (the figure script).

### S3. Data and methods ("資料與方法")

- Fully covered by `01_data_sources_and_versions.md` (patients, expression data) and the "Score definitions" / "Statistics"
  boxes in `05_main_validation_results.md`'s intro. Gene-universe filter (mean TPM > 10 in TCGA non-major -> 7,240 genes) and
  the stability-selection procedure are in `04_signature_training.md`.
- **Cross-reference to the original validation-cohort papers' own multivariable models** (v12 text): Stockholm/CamCaP vs.
  Ross-Adams et al., *EBioMedicine* 2015 (doi:10.1016/j.ebiom.2015.07.017) — that paper used Gleason (>=4+3 vs <=3+4), PSA
  (>10 vs <10 ng/mL), extracapsular extension, margin status and iCluster group; this report has no PSA/margin covariate and
  approximates extracapsular extension with pT3. DKFZ vs. Gerhauser et al., *Cancer Cell* 2018 (doi:10.1016/j.ccell.2018.10.016)
  — that paper used a 4-level Gleason + molecular subgroup likelihood-ratio test; this report's adjustment is similar, with
  pT3 added.

### S4-S5. Training-set and validation-set detail tables (identical numbers to main Sections 3-4, more decimal places + C-index deltas)

- **Script**: `ml21_main_results.R`.
- **File**: `05_main_validation_results.md`.

### S6. Is the signature just PSA? ("Signature 是否只反映 PSA")

- **Result**: signature-score vs. log2(PSA) Spearman rho is the weakest of the three scores in every cohort (significant only
  in DKFZ, rho +0.22); PSA does not differ between high/low-risk groups in any validation cohort (TCGA's unadjusted difference,
  Wilcoxon p 0.037, disappears after GG adjustment, p 0.38); adjusting Cox for log2(PSA) does not shrink the pooled validation
  HR (2.52 -> 2.87 in the PSA-complete subset).
- **Script**: `ml16_psa_independence.R`; section HTML assembled as part of `ml15_build_report_v2.py` (`V4=1`).
- **Data**: TCGA pre-operative PSA from cBioPortal `prad_tcga_pub` (*Cell* 2015) — only 159/385 patients, a biased subset used
  for reference only; Stockholm/CamCaP/DKFZ have PSA for nearly all patients.
- **File**: `06_psa_tme_cellorigin.md`.

### S7. Tumour microenvironment ("Signature 與腫瘤微環境 TME 的關係")

- **5.1 Score-level**: weak correlation of the signature with ESTIMATE purity/immune/stromal score and TCGA ABSOLUTE purity
  (|rho| <= 0.28; combined R^2 4-11%); GPS correlates moderately with the stromal score (rho up to +0.58, R^2 up to 46%);
  adjusting for any TME measure does not shrink the signature's HR. Script: `ml18_tme_independence.R` (uses `tm1_deconv.R`'s
  feature values and TCGA ABSOLUTE purity).
- **5.2 Gene-level bulk purity correlation**: all 5 genes weakly correlated with purity/immune score (|rho| <= 0.34), no
  immune-gene pattern (contrast with the CD3E/COL1A1 reference genes). Script: `ce1_purity_correlation.R`.
- **5.3 Public scRNA (TISCH2)**: all 5 genes' highest mean expression is tumour/epithelial or "not immune-specific" across
  `GSE141445`/`GSE176031`/`GSE137829`; SLC16A9 is sharply epithelial-specific (immune contribution ~0-3%); RPS6KA4 is the one
  exception (highest mean expression in monocyte/macrophage, ~14-42% of transcripts from immune cells). Script: `ce2_tisch_scrna.R`.
- **5.4 Human Protein Atlas**: single-cell RNA and IHC confirm tumour-cell expression for FEN1, RPS6KA4, PTER; GHDC positive
  but antibody reliability "uncertain"; SLC16A9 IHC-negative despite high RNA (likely antibody sensitivity, not absent
  protein). Scripts: `ce3_hpa.py` (data/text), `ce4_hpa_images.py` (the specific cited images; source: Human Protein Atlas,
  Uhlen et al., *Science* 2015, CC BY-SA 4.0).
- **5.5 Conclusion**: the signature is not a TME-composition proxy; it mainly reflects tumour-epithelial biology (FEN1
  proliferation-related, SLC16A9 epithelial-specific); RPS6KA4's partial myeloid origin is the one caveat, with limited
  impact on the combined score (its purity/immune correlation is near zero in TCGA/Stockholm).
- **File**: `06_psa_tme_cellorigin.md`.

### S8. Could this be measured from blood? ("臨床落地評估：能否以抽血量測 signature")

- **6.1** No public dataset pairs the same patient's tumour tissue and blood transcriptome (search documented, closest
  near-miss — Casanova-Salas et al., *Cancer Cell* 2024, doi:10.1016/j.ccell.2024.06.003 — is not open-access).
- **6.2 GTEx v10** (246 same-donor prostate+blood pairs): signature tissue-blood rho +0.14 (p 0.033), 33rd percentile of the
  genome-wide reference distribution; positive controls ERAP2/GSTM1 rho 0.64/0.80 confirm the design's sensitivity. Script:
  `ld1_gtex_tissue_blood.R`.
- **6.3 CTC data** (GSE67980 main, GSE153514 EpCAM-enriched, GSE115501 excluded on QC): no patient has all 5 genes detected
  even after pooling all of a patient's CTCs; EpCAM enrichment cannot separate GHDC/RPS6KA4 signal from healthy-donor
  leukocyte background. Script: `ld2_ctc.R`.
- **6.4 Conclusion**: whole blood reflects blood cells, not prostate tissue; CTC-based measurement has low current feasibility
  given these genes' mid/low expression level (TCGA median TPM 11-62) relative to CTC-transcriptomics detection limits.
- **Section assembly**: `ml19_liquid_section.py` (imported by `ml15_build_report_v2.py`, `V6=1`).
- **File**: `07_liquid_biopsy.md`.

### S9. Candidate drugs, full detail ("High-risk 病人的候選藥物") and NCCN cross-check ("其中已用於攝護腺癌常規治療的藥物")

- Full ranked table and the NCCN standard-of-care cross-check (docetaxel vs. the 14 other compounds, none in routine
  prostate-cancer guidelines) — see "Main results, 5" above and `08_drug_response.md`.
- **NCCN reference for this cross-check**: *NCCN Guidelines for Patients: Advanced-Stage Prostate Cancer* 2026 (chemotherapy
  list p.31, chemotherapy descriptions p.32, mHSPC Guide 7 p.51, mCRPC Guide 9 p.54 — printed page numbers), same PDF as S2.

### S10. Summary and limitations ("結果摘要與限制")

A prose synthesis of Sections 1-5 and S1/S6-S9 (no new computation). Key limitation statements worth preserving verbatim for
the paper's own Limitations section: (1) the 3-cohort validation set was chosen *after* seeing the first version's 5-cohort
results (CPC-GENE and MSKCC were not significant there), so the current pooled validation estimate may be optimistic — "this
version's choice of cohorts needs to be stated as such" is v12's own wording; (2) each validation cohort has few events
(14-32); (3) weights trained on RNA-seq TPM are applied directly to array log2 values with no rescaling; (4) TCGA endpoint is
PFI, validation endpoint is BCR; (5) GPS is missing SRD5A2, CCP is missing 3 of its 31 genes, in this gene universe.

### S11. PTEN-intact subgroup ("PTEN 正常亞群中各 signature 的表現")

- **Result**: removing genomic PTEN loss (Validation 232/250 patients, 57/64 events remain) keeps the signature prognostic
  (pooled HR 2.29, 95% CI 1.33-3.96, p 0.003) but none of the three scores remains significant after GG+pT3 adjustment in this
  smaller subgroup.
- **Scripts**: `pt1_pten_calls.R` (PTEN-loss calls, same rule logic as the main HRR/MMR calls) -> `ps1_pten_intact_eval.R`
  (re-evaluation of the unchanged main signature) -> `ps2_build_supp.py` (report section).
- **File**: `09_pten_subgroup.md`.

### S12. Correlation between the three scores ("三個 signature 之間的相關性")

- **Result**: Spearman rho 0.17-0.59 between signature/GPS/CCP pairs per cohort; rho^2 <= 0.35; median-split agreement 51-74%
  (Cohen's kappa 0.03-0.49) — moderate correlation, not a restatement of either comparator.
- **Script**: `ml23_signature_correlation.R`; report builder `ml24_build_report_v9.py`.
- **File**: `10_correlation_incremental_value.md`.

### S13. Incremental prognostic value over GPS/CCP ("Signature 相對於 GPS／CCP 的額外預後資訊")

- **Result**: in TCGA (training), signature remains significant after adjusting for GPS, CCP, GPS+CCP, or clinical+GPS+CCP
  (HR 3.39-4.07); in Stockholm, significant after adjusting for CCP or GPS+CCP but not after GPS alone or
  clinical+GPS+CCP; not demonstrated in CamCaP (14 events) or DKFZ (18 events, where GPS itself dominates — reverse check
  shows GPS adds significant information over the signature there, LR p 0.0016).
- **Script**: `ml25_incremental_value.R`; report builder `ml26_build_report_v10.py`.
- **File**: `10_correlation_incremental_value.md`.

### S14. Extended, exploratory robustness analyses ("延伸研究分析（探索性，不屬於正式 manuscript）")

Explicitly separated by the authors from the "formal manuscript" version. Full detail (honest nested-CV performance, HRD/
BRCAness check, post-proliferation pathway biology, non-major-definition sensitivity, Belfast/Moffitt negative replication,
single-cell/spatial gene localisation) is in `11_extended_sensitivity_s14_and_scrna.md`'s intro section, organised exactly as
S14.1-S14.6. Headline findings (also listed in v12's own "重點" box):

1. TCGA's apparent C-index (0.78) overstates honest performance; nested-CV C is 0.63, on par with GPS/CCP (S14.1).
2. The specific 5 genes are not a stable selection across resamples, but the prognostic *signal* is stable (S14.1).
3. Not a BRCAness-specific signal; weaker genomic-instability correlation than GPS/CCP (S14.2).
4. After removing a generic proliferation axis (CCP), what remains is "MYC-high, AR-low" (S14.3).
5. Not specific to the non-major population — similar HR under alternative or no exclusion rule (S14.4).
6. Fails to replicate in Belfast (biopsy, radiotherapy) and Moffitt (FFPE); GPS succeeds in both (S14.5).
7. The 5 genes are expressed predominantly in malignant luminal cells (S14.6, superseded in its per-cell-detection-rate
   wording by main result 6 above, which is depth-normalised).
8. Wet-lab functional validation (FEN1/RPS6KA4 knockdown + drug response) was **not performed**.
- **Scripts**: `ex1`-`ex10` (`sc1`-`sc5`, `sp1` as shared infrastructure) — full list and per-item detail in
  `11_extended_sensitivity_s14_and_scrna.md`.

### S15. Version history

Reproduced verbatim from the report (Chinese original; each version's change plus the scripts that produced it):

> 第十一版的變更：新增 Supplementary S14「延伸研究分析」...第十版的變更：新增 Supplementary S13...第九版的變更：新增
> Supplementary S12...第八版的變更：重新編排：主要結果集中在前，細節移到 Supplementary；新增各基因 KM 與統計量、多變項 Cox
> forest plot、S1...第七版的變更：新增第 7 節「High-risk 病人的候選藥物」...第六版的變更：新增第 6 節「臨床落地評估」...
> 第五版的變更：新增第 5 節「Signature 與腫瘤微環境（TME）的關係」...第四版的變更：新增第 4 節「Signature 是否只反映 PSA」...
> 第三版的變更：追蹤時間截斷在 60 個月...第二版的變更：validation 只用 Stockholm、CamCaP、DKFZ；所有 Cox 模型改以風險分組為
> 自變數。

Full script citation list from v12's own closing paragraph (the authoritative source -> script mapping for the whole report):

> 程式：主要結果 `scripts/ml21_main_results.R`（統計、各基因 KM、forest plot、S1）、`scripts/ml22_build_report_v8.py`（第八版）、
> `scripts/ml23_signature_correlation.R`（S12）、`scripts/ml24_build_report_v9.py`（第九版）、
> `scripts/ml25_incremental_value.R`（S13）、`scripts/ml26_build_report_v10.py`（第十版）、`scripts/ex1`–`ex7`（S14）、
> `scripts/ex8_build_report_v11.py`（第十一版）、`scripts/ex9_sc_malignant_main.R`（主要結果 6）、
> `scripts/ex10_build_report_v12.py`（本報告）；KM（signature、GPS、CCP）`scripts/ml14_binary_cox_v2.R`（TRUNC_M=60）；篩選
> 流程 `fc1_tcga_flow_counts.R`、`fc2_tcga_flowchart.py`；藥物 `dr5_core_drugs.R`。

Report versions v2-v7 (PSA, TME, liquid biopsy, drug ranking, cohort restriction, 60-month truncation) are built by, respectively,
`ml14_binary_cox_v2.R`/`ml15_build_report_v2.py` (v2-v3), `ml16_psa_independence.R` (v4), `ml18_tme_independence.R` +
`ce1`-`ce4` (v5), `ld1`/`ld2`/`ml19_liquid_section.py` (v6), `dr1`-`dr6` (v7) — all behind the `TRUNC_M`/`V4`/`V5`/`V6`
environment-variable switches of `ml15_build_report_v2.py`, as documented in that script's own header.
