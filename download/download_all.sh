#!/usr/bin/env bash
# Download every public input (about 27 GB) into ${PRAD_DATA:-data}/raw and check the md5 of the files used in the paper.
# Run from the repository root: bash download/download_all.sh
set -euo pipefail
cd "$(dirname "$0")/.."
bash download/01_cbioportal.sh
bash download/02_tcga.sh
bash download/04_icgc.sh
bash download/05_oncopredict_tisch2.sh
bash download/03_geo.sh
bash download/07_liquid_biopsy.sh
bash download/08_hpa.sh
bash download/check_downloads.sh
echo "CIBERSORT.R and LM22.txt must be added by hand: see download/06_cibersort_manual.md"
