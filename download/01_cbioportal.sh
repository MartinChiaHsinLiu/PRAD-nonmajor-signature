#!/usr/bin/env bash
# cBioPortal datahub study archives (https://github.com/cBioPortal/datahub; served at https://datahub.assets.cbioportal.org/<study>.tar.gz).
#   prad_tcga_pan_can_atlas_2018  TCGA-PRAD PanCanAtlas: RSEM, mutations, GISTIC CNA, SV, hg19 segments, clinical (PFI, MSI, TMB)
#   prad_tcga_pub                 TCGA-PRAD (Cell 2015): pre-operative PSA
#   prad_mskcc                    MSKCC 2010 (Taylor et al.): mRNA gene list only (gene universe)
#   prostate_dkfz_2018            DKFZ early-onset (Gerhauser et al. 2018): RNA-seq RPKM, WGS mutations, clinical (BCR)
# The archives are versioned only by download date; download/checksums.md5 lists the md5 of the files used in the paper (downloaded
# 2026-10-25 and 2026-11-10). Usage: bash download/01_cbioportal.sh   (run from the repository root)
set -euo pipefail
D=${PRAD_DATA:-data}/raw/cbioportal; mkdir -p "$D/tarballs"
for s in prad_tcga_pan_can_atlas_2018 prad_tcga_pub prad_mskcc prostate_dkfz_2018; do
    t="$D/tarballs/$s.tar.gz"
    if [[ ! -s $t ]]; then curl -fsSL --retry 5 --retry-delay 15 -o "$t.part" "https://datahub.assets.cbioportal.org/$s.tar.gz"; mv -f "$t.part" "$t"; fi
    tar -xzf "$t" -C "$D" --no-same-owner --no-same-permissions
    echo "OK $s"
done
