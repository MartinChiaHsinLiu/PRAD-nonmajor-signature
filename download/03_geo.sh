#!/usr/bin/env bash
# GEO GSE70770 (Ross-Adams et al., EBioMedicine 2015; super-series of GSE70768 CamCaP and GSE70769 Stockholm).
#   Expression: GSE70770-GPL10558_series_matrix.txt.gz (Illumina HT-12 v4, normalised log2 values as distributed).
#   Stockholm copy number: 180 Affymetrix SNP6 CEL files (GPL6801; 89 tumours + matched blood / benign), listed in
#     download/manifests/GSE70770_snp6_manifest.tsv (GSM, title, file URL; from the GPL6801 series matrix).
#   CamCaP copy number: 456 Illumina HumanOmni2.5 IDAT files (GPL16104 / GPL20641; tumours with HT-12 expression + one matched normal per
#     patient, germline preferred over benign tissue), listed in download/manifests/GSE70770_omni_idat_manifest.tsv; plus the array manifest
#     GPL20641_HumanOmni25M-8v1-1_B.csv.gz (GEO platform GPL20641).
# Files are fetched one by one from the GEO download endpoint (the FTP mirror dropped connections for large series); about 25 GB.
set -euo pipefail
R=${PRAD_DATA:-data}/raw/geo; M=$(dirname "$0")/manifests; mkdir -p "$R/GSE70770" "$R/GSE70770_snp6" "$R/GSE70770_omni"
get() { local url=$1 out=$2; for k in 1 2 3 4 5; do
        if [[ -s $out ]] && { [[ $out != *.gz ]] || gzip -t "$out" 2>/dev/null; }; then return 0; fi
        rm -f "$out"; curl -sSL --retry 3 -m 1800 -o "$out" "$url" || true; sleep 2; done
    [[ -s $out ]] || { echo "FAILED $url" >&2; return 1; }; }
get "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE70nnn/GSE70770/matrix/GSE70770-GPL10558_series_matrix.txt.gz" "$R/GSE70770/GSE70770-GPL10558_series_matrix.txt.gz"
get "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GPL20641&format=file&file=GPL20641_HumanOmni25M-8v1-1_B.csv.gz" "$R/GSE70770_omni/GPL20641_HumanOmni25M-8v1-1_B.csv.gz"
while IFS=$'\t' read -r gsm title url; do f=$(basename "$url")
    get "https://www.ncbi.nlm.nih.gov/geo/download/?acc=$gsm&format=file&file=$f" "$R/GSE70770_snp6/$f"; done < "$M/GSE70770_snp6_manifest.tsv"
echo "SNP6 CEL: $(ls "$R/GSE70770_snp6"/*.CEL.gz | wc -l) / 180"
tail -n +2 "$M/GSE70770_omni_idat_manifest.tsv" | while IFS=$'\t' read -r gsm pid type platform f size; do
    get "https://www.ncbi.nlm.nih.gov/geo/download/?acc=$gsm&format=file&file=$f" "$R/GSE70770_omni/$f"; done
echo "Omni IDAT: $(ls "$R/GSE70770_omni"/*.idat.gz | wc -l) / 456"
