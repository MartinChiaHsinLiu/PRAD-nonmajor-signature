#!/usr/bin/env bash
# Data for Supplementary S7.4 (Human Protein Atlas single-cell + immunohistochemistry; python/hpa_cell_origin.py).
#   (a) rna_single_cell_type.tsv: the HPA bulk "RNA single cell type" download (nCPM per cell type, pooled over normal tissues;
#       proteinatlas.org/about/download), filtered at analysis time to the signature + reference genes and cell types.
#   (b) per-gene XML (proteinatlas.org/<ENSG>.xml): immunohistochemistry staining (normal prostate + lymphoid tissue, prostate cancer
#       tumour cells) and image URLs, one file per gene, named by gene symbol (genes.tsv maps symbol -> Ensembl gene ID; these are
#       stable, current Ensembl IDs and do not need to be refetched).
# Image files themselves (figures/cellexpr/hpa/) are fetched lazily by python/hpa_cell_origin.py's image step, from the URLs listed
# inside the XML (images.proteinatlas.org, CC BY-SA 4.0) -- not pre-downloaded here.
set -euo pipefail
R=${PRAD_DATA:-data}/raw/hpa; mkdir -p "$R/xml" "$R/images"
get() { local url=$1 out=$2; for k in 1 2 3 4 5; do
        if [[ -s $out ]] && { [[ $out != *.gz && $out != *.zip ]] || gzip -t "$out" 2>/dev/null || unzip -tq "$out" >/dev/null 2>&1; }; then return 0; fi
        rm -f "$out"; curl -sSL --retry 3 -m 1800 -o "$out" "$url" || true; sleep 2; done
    [[ -s $out ]] || { echo "FAILED $url" >&2; return 1; }; }

## symbol -> Ensembl gene ID for the 5 signature genes + the ce1/ce3 reference genes (stable IDs; GRCh38)
cat > "$R/genes.tsv" <<'EOF'
FEN1	ENSG00000168496
RPS6KA4	ENSG00000162302
PTER	ENSG00000165983
GHDC	ENSG00000167925
SLC16A9	ENSG00000165449
KLK3	ENSG00000142515
EPCAM	ENSG00000119888
AR	ENSG00000169083
PTPRC	ENSG00000081237
CD3E	ENSG00000198851
CD68	ENSG00000129226
COL1A1	ENSG00000108821
EOF

## (a) bulk single-cell-type expression (all genes; filtered to the panel above at analysis time)
get "https://www.proteinatlas.org/download/rna_single_cell_type.tsv.zip" "$R/rna_single_cell_type.tsv.zip"
unzip -qo "$R/rna_single_cell_type.tsv.zip" -d "$R"

## (b) per-gene XML (IHC + image URLs), one file per gene in the panel above
while IFS=$'\t' read -r sym ensg; do
    get "https://www.proteinatlas.org/$ensg.xml" "$R/xml/$sym.xml"
done < "$R/genes.tsv"

echo "HPA: $(ls "$R/xml" | wc -l) / 12 gene XML files, rna_single_cell_type.tsv $( [[ -s "$R/rna_single_cell_type.tsv" ]] && echo OK || echo MISSING )"
