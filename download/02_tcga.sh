#!/usr/bin/env bash
# TCGA-PRAD files outside cBioPortal.
#   UCSC Xena GDC hub: TCGA-PRAD.star_tpm.tsv.gz (GDC STAR TPM, log2(TPM + 1)) and gencode.v36.annotation.gtf.gene.probemap
#     dataset page: https://xenabrowser.net/datapages/?cohort=GDC%20TCGA%20Prostate%20Cancer%20(PRAD)
#   GDC BCR Biotab clinical (open access): nationwidechildrens.org_clinical_patient_prad.txt (file 06efd272-a76f-4703-98b8-dfa751c0f019),
#     nationwidechildrens.org_clinical_follow_up_v1.0_prad.txt (file e0389b2e-debe-4722-a334-a548ff6316d5)
#   PanCanAtlas ABSOLUTE purity: TCGA_mastercalls.abs_tables_JSedit.fixed.txt (GDC PanCanAtlas publication page,
#     https://gdc.cancer.gov/about-data/publications/pancanatlas; file 4f277128-f793-4354-a13d-30cc7fe9f6b5)
set -euo pipefail
R=${PRAD_DATA:-data}/raw/tcga; mkdir -p "$R/xena" "$R/gdc_biotab" "$R/pancanatlas"
get() { [[ -s $2 ]] || { curl -fsSL --retry 5 --retry-delay 15 -o "$2.part" "$1" && mv -f "$2.part" "$2"; }; echo "OK $2"; }
get "https://gdc.xenahubs.net/download/TCGA-PRAD.star_tpm.tsv.gz" "$R/xena/TCGA-PRAD.star_tpm.tsv.gz"
get "https://gdc.xenahubs.net/download/gencode.v36.annotation.gtf.gene.probemap" "$R/xena/gencode.v36.annotation.gtf.gene.probemap"
get "https://api.gdc.cancer.gov/data/06efd272-a76f-4703-98b8-dfa751c0f019" "$R/gdc_biotab/nationwidechildrens.org_clinical_patient_prad.txt"
get "https://api.gdc.cancer.gov/data/e0389b2e-debe-4722-a334-a548ff6316d5" "$R/gdc_biotab/nationwidechildrens.org_clinical_follow_up_v1.0_prad.txt"
get "https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5" "$R/pancanatlas/TCGA_mastercalls.abs_tables_JSedit.fixed.txt"
