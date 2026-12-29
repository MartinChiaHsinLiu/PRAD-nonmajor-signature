#!/usr/bin/env bash
# Runs the whole analysis after the downloads (download/download_all.sh) and the manual CIBERSORT files (download/06_cibersort_manual.md).
# Run from the repository root: bash run_all.sh      Optional: PRAD_DATA, PRAD_RESULTS (default ./data, ./results), PRAD_CORES (default 20).
#   PRAD_RESEGMENT=1  also run the copy-number steps 2-3 (raw SNP6 / Omni arrays, several hours) and use their segments in step 5; by default
#                     step 5 uses the segment files of the paper in copy_number/ (see R/05_nonmajor_validation.R).
#   PRAD_RETRAIN=1    also run the signature training procedure (step 7; the analysis always uses the locked signature).
# Approximate run times on 24 cores / 250 GB RAM are given per step (about 3 h by default, 8-9 h with PRAD_RESEGMENT=1).
set -euo pipefail
cd "$(dirname "$0")"
step() { echo "=== $(date '+%F %T') $*"; "$@"; }
step Rscript R/01_cohorts.R                 # expression + clinical per cohort                            ~5 min
if [[ ${PRAD_RESEGMENT:-0} == 1 ]]; then
step Rscript R/02_cn_stockholm_snp6.R       # Stockholm SNP6 copy number (crlmm)                          ~4-6 h
step Rscript R/03_cn_camcap_omni.R          # CamCaP Omni2.5 copy number                                  ~1 h
export PRAD_SEGMENTS=recomputed
fi
step Rscript R/04_nonmajor_tcga.R           # NCCN non-major classification, TCGA                        <1 min
step Rscript R/05_nonmajor_validation.R     # non-major classification, validation cohorts               ~2 min
step Rscript R/06_analysis_data.R           # analysis object + gene universe                             ~2 min
if [[ ${PRAD_RETRAIN:-0} == 1 ]]; then
step Rscript R/07_train_signature.R         # signature training procedure (optional; see the script header) ~10 min
fi
step Rscript R/08_scores.R                  # signature, GPS, CCP scores                                  ~1 min
step Rscript R/09_survival.R                # Cox, log-rank, KM, forest plots, all-TCGA (S1)              ~3 min
step Rscript R/09b_pooled_validation.R      # pooled validation (REML, stratified Cox, pooled C, head-to-head) ~5 min
step Rscript R/22_scrna_malignant.R         # main result 6: signature in malignant vs benign luminal scRNA (+ S14.6 Visium) <1 min
step Rscript R/10_psa.R                     # PSA                                                        <1 min
step Rscript R/11_tme_deconvolution.R       # TIMER, CIBERSORT, quanTIseq, MCP-counter, EPIC, xCell, ESTIMATE ~1 h
step python python/tide.py                  # TIDE                                                       ~2 min
step Rscript R/13_tme_signature.R           # scores vs TME                                               ~5 min
step Rscript R/14_cell_origin.R             # bulk purity correlation + TISCH2 scRNA                      ~2 min
step python python/hpa_cell_origin.py       # Human Protein Atlas single-cell + IHC (S7.4)                ~2 min
step python python/hpa_images.py            # HPA IHC image montage (S7.4; needs ImageMagick `magick`)    ~2 min
step Rscript R/21_liquid_biopsy.R           # liquid biopsy feasibility: GTEx blood, CTC detection (S8)   ~2 min
step Rscript R/15_drug_oncopredict.R        # oncoPredict (GDSC2, CTRP2)                                  ~1-2 h
step Rscript R/16_drug_response.R           # high vs low risk drug response, core drugs, heatmap         ~5 min
step Rscript R/19_pten_subgroup.R           # PTEN-intact subgroup re-evaluation (S11)                    ~3 min
step Rscript R/17_signature_correlation.R   # correlation between signature, GPS, CCP                    <1 min
step Rscript R/20_incremental_value.R       # incremental value over GPS / CCP (S13)                      ~2 min
step Rscript R/18_flow_counts.R             # TCGA flow-chart counts                                     <1 min
step python python/flowchart_tcga.py        # TCGA selection flow chart (needs ImageMagick `magick`)
step python python/flowchart_nccn.py        # NCCN guideline vs TCGA criteria
echo "=== done: tables in ${PRAD_RESULTS:-results}/tables, figures in ${PRAD_RESULTS:-results}/figures"
