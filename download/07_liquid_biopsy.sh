#!/usr/bin/env bash
# Data for Supplementary S8 (liquid biopsy feasibility; R/21_liquid_biopsy.R).
#   GTEx v10 (open access, gtexportal.org "Bulk tissue expression" downloads): per-tissue gene TPM (prostate, whole blood) and the
#     sample / subject annotation files, used to pair each donor's prostate and whole-blood RNA-seq.
#   GSE67980 (Miyamoto et al. Science 2015): single CTCs, single leukocytes, bulk primary tumours, cell-line single cells (read counts).
#   GSE115501 (Liu et al. Cancers 2019): single CTCs, RSEM quant.genes.results.txt.gz per cell, fetched as the series' single RAW.tar.
#   GSE153514 (Leon-Mateos et al. J Clin Med 2020): EpCAM-enriched blood, quantile-normalised array signal + the GPL10332 probe table.
#   UCSC hg19 knownGene / knownToLocusLink (for GSE67980 TPM: read counts -> union exon length per Entrez gene).
# If the GTEx URLs below have moved, re-copy them from https://www.gtexportal.org/home/downloads/adult-gtex/bulk_tissue_expression
# (Prostate, Whole Blood) and https://www.gtexportal.org/home/downloads/adult-gtex/annotations ; the local file names must stay as below
# (read by R/21_liquid_biopsy.R via source("R/00_setup.R")'s RAW path).
set -euo pipefail
R=${PRAD_DATA:-data}/raw
GX="$R/gtex"; CT="$R/ctc"; mkdir -p "$GX" "$CT/ucsc_hg19" "$CT/GSE67980" "$CT/GSE115501" "$CT/GSE153514"
get() { local url=$1 out=$2; for k in 1 2 3 4 5; do
        if [[ -s $out ]] && { [[ $out != *.gz ]] || gzip -t "$out" 2>/dev/null; }; then return 0; fi
        rm -f "$out"; curl -sSL --retry 3 -m 1800 -o "$out" "$url" || true; sleep 2; done
    [[ -s $out ]] || { echo "FAILED $url" >&2; return 1; }; }

## GTEx v10: per-tissue bulk gene TPM + sample/subject annotations
GBASE="https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/tissue-gene-tpm"
get "$GBASE/gene_tpm_v10_prostate.gct.gz"      "$GX/gene_tpm_v10_prostate.gct.gz"
get "$GBASE/gene_tpm_v10_whole_blood.gct.gz"   "$GX/gene_tpm_v10_whole_blood.gct.gz"
ABASE="https://storage.googleapis.com/adult-gtex/annotations/v10/metadata-files"
get "$ABASE/GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt"  "$GX/GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt"
get "$ABASE/GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt" "$GX/GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt"

## GSE67980 (Miyamoto et al. 2015): read counts + sample properties (GEO supplementary files)
get "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE67980&format=file&file=GSE67980_readCounts.txt.gz" "$CT/GSE67980/GSE67980_readCounts.txt.gz"
get "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE67980&format=file&file=GSE67980_sampleProperties.txt.gz" "$CT/GSE67980/GSE67980_sampleProperties.txt.gz"

## GSE115501 (Liu et al. 2019): one RAW.tar of per-cell quant.genes.results.txt.gz files
get "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE115501&format=file" "$CT/GSE115501/GSE115501_RAW.tar"
mkdir -p "$CT/GSE115501/raw"; tar -xf "$CT/GSE115501/GSE115501_RAW.tar" -C "$CT/GSE115501/raw"

## GSE153514 (Leon-Mateos et al. 2020): normalised matrix + the GPL10332 (Agilent 4x44K) probe-to-gene table
get "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE153514&format=file&file=GSE153514_normalized_by_probe_id.txt.gz" "$CT/GSE153514/GSE153514_normalized_by_probe_id.txt.gz"
get "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GPL10332&format=file&file=GPL10332_table.txt" "$CT/GSE153514/GPL10332_table.txt"

## UCSC hg19 knownGene (exon coordinates) + knownToLocusLink (tx -> Entrez), for GSE67980 TPM conversion
UBASE="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database"
get "$UBASE/knownGene.txt.gz"         "$CT/ucsc_hg19/knownGene.txt.gz"
get "$UBASE/knownToLocusLink.txt.gz"  "$CT/ucsc_hg19/knownToLocusLink.txt.gz"

echo "liquid biopsy data: $(ls "$GX" | wc -l) GTEx files, $(ls "$CT/GSE115501/raw" | wc -l) GSE115501 cells"
