#!/usr/bin/env bash
# oncoPredict training data (Maeser et al., Brief Bioinform 2021; OSF project c6tfx, file DataFiles.zip): GDSC2 and CTRP2 cell-line
#   expression and drug response, GLDS compound annotation (Harmonized_Compound_Data_v1.0.xlsx).
# TISCH2 (Han et al., NAR 2023; http://tisch.comp-genomics.org): cell-type mean expression and cell metadata of PRAD_GSE141445, PRAD_GSE176031
#   (archive named PAAD_ by TISCH2; content is prostate) and PRAD_GSE137829.
set -euo pipefail
R=${PRAD_DATA:-data}/raw; mkdir -p "$R/oncopredict" "$R/tisch2"
get() { [[ -s $2 ]] || { curl -fsSL --retry 5 --retry-delay 15 -o "$2.part" "$1" && mv -f "$2.part" "$2"; }; echo "OK $2"; }
get "https://osf.io/download/temyk/" "$R/oncopredict/DataFiles.zip"
[[ -d "$R/oncopredict/DataFiles/DataFiles" ]] || unzip -q "$R/oncopredict/DataFiles.zip" -d "$R/oncopredict"
for id in GSE141445 GSE176031 GSE137829; do
    get "https://tisch.compbio.cn/static/data/PRAD_$id/PRAD_${id}_CellMetainfo_table.tsv" "$R/tisch2/PRAD_${id}_CellMetainfo_table.tsv"
    get "https://tisch.compbio.cn/static/data/PRAD_$id/PRAD_${id}_Expression.zip" "$R/tisch2/PRAD_${id}_Expression.zip"
    unzip -qo "$R/tisch2/PRAD_${id}_Expression.zip" -d "$R/tisch2"
done
