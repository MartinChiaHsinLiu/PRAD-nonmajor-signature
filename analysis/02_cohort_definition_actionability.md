# 02. Data download and the non-major-risk patient-selection rule

Scripts in this file build the raw-data layer and implement the **NCCN v5.2026 "non-major-risk" definition** used to select the
training set (TCGA-PRAD) and every validation cohort. This corresponds to v12 report **Section 1** ("病人篩選流程") and
**Supplementary S2/S3** ("NCCN 指引流程對照" / "資料與方法 - 病人").

## What "non-major-risk" means (the rule implemented by `ac1`-`ac4`)

A tumour is **excluded** (called "major", i.e. NCCN-biomarker-matched) if it carries any of:
- a deleterious alteration in one of the HRR genes used by an FDA-approved PARP inhibitor label
  (PROfound/olaparib 14-gene list, or TALAPRO-2/talazoparib 12-gene list) or an MMR gene (dMMR proxy);
- MSI-H (MSIsensor > 10 or MANTIS > 0.6) or TMB >= 10 mut/Mb (pembrolizumab tumour-agnostic indications);
- an NTRK1/2/3 or RET fusion, a BRAF V600E mutation, or ERBB2 amplification (other FDA tumour-agnostic approvals, not listed in
  the NCCN prostate guideline itself but reported separately).

"Deleterious" = truncating (nonsense / frameshift / splice-site / nonstop / start-loss), or missense/in-frame that is a hotspot or
ClinVar pathogenic/likely-pathogenic, or a GISTIC2 deep deletion (-2). The exact gene lists and the primary literature/FDA-label
references are in `ac1`'s header below and in v12 Supplementary **S2** (15 numbered references, NCCN patient guideline PDF page
numbers, FDA approval notices).

Each cohort can only evaluate part of this rule with the DNA data it has:
- **TCGA-PRAD**: full rule (mutation MAF, GISTIC2 calls, MSIsensor, TMB) -> `ac1`.
- **CPC-GENE (ICGC PRAD-CA WGS), PRAD-FR (ICGC WGS), DKFZ (WGS), MSKCC 2010**: mutation-only or deletion-only subsets of the rule
  -> `ac3` (validation-cohort inventory; this is where the decision to keep only Stockholm/CamCaP/DKFZ for validation, stated in
  v12 S10 "limitations", was informed).
- **Stockholm, CamCaP**: no mutation data at all; HRR/MMR/PTEN deep-deletion calls from the arrays (SNP6, Omni2.5), calibrated
  against TCGA's GISTIC -2 threshold and confirmed with each gene's own mRNA level within the cohort -> `ac4`.
- **SU2C/PCF, MSK-IMPACT** (metastatic clinical-sequencing cohorts): a separate actionability census at the patient level, not
  used as a modelling cohort in v12, run for context -> `ac2`.

`dl0`-`dl6` are the generic download/merge utilities (ICGC 25K, cBioPortal datahub tarballs, GDC clinical, GEO series-matrix and
supplementary files) that fetch the raw files `ac1`-`ac4` and the cohort-building scripts (next file) read. `inv1`-`inv4` are
one-off inventory scripts run early in the project to see what clinical columns / DNA data each candidate cohort actually has,
before deciding the final cohort set.

**Reproducibility note:** the curated public reproduction package of this repository (`download/01_cbioportal.sh` ...
`download/05_oncopredict_tisch2.sh`, `R/00_setup.R`-`R/05_nonmajor_validation.R`) is a cleaned, consolidated rewrite of the
logic in this file's scripts, covering only the cohorts kept in the final paper (TCGA, Stockholm, CamCaP, DKFZ). The scripts
below are the original, dated research code that produced every number quoted in `report_signature_training_validation_v12.html`,
including cohorts that were inventoried and not kept (CPC-GENE, MSKCC, PRAD-FR, SU2C, MSK-IMPACT) — keeping their code here
documents *why* they were excluded, which matters for the Methods/robustness text of the paper.


---

## Source code

### `scripts/dl0_icgc_manifest.py`

*37 lines.*


```python
#!/usr/bin/env python3
"""List all ICGC 25K release_28 objects for the prostate projects -> manifest TSV."""
import re, sys, urllib.request, urllib.parse

BUCKET = "https://object.genomeinformatics.org/icgc25k-open"
PROJECTS = ["PRAD-CA", "PRAD-UK", "PRAD-CN", "PRAD-FR", "EOPC-DE"]
out = sys.argv[1]

def list_prefix(prefix):
    token = None
    while True:
        q = {"list-type": "2", "prefix": prefix, "max-keys": "1000"}
        if token:
            q["continuation-token"] = token
        x = urllib.request.urlopen(BUCKET + "?" + urllib.parse.urlencode(q), timeout=120).read().decode()
        for k, s in re.findall(r"<Key>(.*?)</Key>.*?<Size>(\d+)</Size>", x):
            yield k, int(s)
        m = re.search(r"<NextContinuationToken>(.*?)</NextContinuationToken>", x)
        if not m:
            break
        token = m.group(1)

with open(out, "w") as fh:
    fh.write("project\tdonor\ttype\tkey\tsize\n")
    for p in PROJECTS + ["__headers__"]:
        prefix = "release_28/headers/" if p == "__headers__" else f"release_28/data/{p}/"
        n = 0
        for k, s in list_prefix(prefix):
            parts = k.split("/")
            if p == "__headers__":
                fh.write(f"headers\t-\t{parts[-1].split('.')[0]}\t{k}\t{s}\n")
            else:
                donor, typ = (parts[3], parts[4]) if len(parts) > 5 else ("-", parts[-1])
                fh.write(f"{p}\t{donor}\t{typ}\t{k}\t{s}\n")
            n += 1
        print(p, n, "objects", file=sys.stderr)
```

### `scripts/dl1_icgc_download.sh`

*15 lines.*


```bash
#!/usr/bin/env bash
# Download ICGC 25K release_28 objects listed in the manifest (skips files already complete).
# Usage: dl1_icgc_download.sh <manifest.tsv> <outdir> [parallel]
set -euo pipefail
manifest=$1; outdir=$2; par=${3:-16}
B="https://object.genomeinformatics.org/icgc25k-open"
extra="Supplementary/PRAD-UK/batches1to3_Battenberg_DCC.tsv.gz"
{ awk -F'\t' 'NR>1 && $3!="_SUCCESS"{print $4"\t"$5}' "$manifest"; echo -e "$extra\t-1"; } |
while IFS=$'\t' read -r key size; do
    dest="$outdir/$key"
    if [[ -f $dest && ( $size == -1 || $(stat -c %s "$dest") == "$size" ) ]]; then continue; fi
    printf '%s\t%s\n' "$key" "$dest"
done | xargs -P "$par" -L 1 bash -c 'mkdir -p "$(dirname "$1")"; curl -sSf --retry 5 --retry-delay 10 -o "$1" "'"$B"'/$0" || echo "FAIL $0"'
echo "done: $(find "$outdir" -type f | wc -l) files"
```

### `scripts/dl2_cbioportal_download.sh`

*15 lines.*


```bash
#!/usr/bin/env bash
# Download + extract cBioPortal datahub study tarballs.
# Usage: dl2_cbioportal_download.sh <outdir> <study_id>...
set -euo pipefail
outdir=$1; shift
mkdir -p "$outdir/tarballs"
for s in "$@"; do
    tgz="$outdir/tarballs/$s.tar.gz"
    if [[ ! -s $tgz ]]; then
        curl -sSfL --retry 5 --retry-delay 15 -o "$tgz.part" "https://datahub.assets.cbioportal.org/$s.tar.gz" && mv "$tgz.part" "$tgz" || { echo "FAIL $s"; continue; }
    fi
    tar -xzf "$tgz" -C "$outdir" --no-same-owner --no-same-permissions
    echo "OK $s $(du -sh "$tgz" | cut -f1)"
done
```

### `scripts/dl3_gdc_clinical.R`

*45 lines.*


```r
#!/usr/bin/env Rscript
# GDC downloads: TCGA-PRAD clinical (case-level + BCR Biotab) and CMI-MPC (RNA, MAF, clinical, sample sheet).
# Molecular TCGA-PRAD data is symlinked from the hypoxia project (data/raw/tcga/GDCdata/TCGA-PRAD).
suppressPackageStartupMessages({ library(TCGAbiolinks); library(data.table) })
root <- "/mnt/raid5/martinliu/PRAD/data/raw"

## TCGA-PRAD clinical
out <- file.path(root, "tcga/clinical"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (ty in c("clinical", "biospecimen")) {
    d <- GDCquery_clinic("TCGA-PRAD", type = ty, save.csv = FALSE)
    d[] <- lapply(d, function(x) if (is.list(x)) vapply(x, paste, "", collapse = ";") else x)
    fwrite(d, file.path(out, sprintf("gdc_%s_TCGA-PRAD.tsv", ty)), sep = "\t")
    message("TCGA-PRAD ", ty, ": ", nrow(d), " rows x ", ncol(d), " cols")
}
q <- GDCquery("TCGA-PRAD", data.category = "Clinical", data.format = "bcr biotab")
GDCdownload(q, directory = file.path(root, "tcga/GDCdata_clinical"), method = "api")
# GDCprepare() fails on these files ("order" error), so read the Biotab txt files directly.
# Rows 2-3 are extra CDE header rows.
for (f in list.files(file.path(root, "tcga/GDCdata_clinical"), "^nationwidechildrens.org_clinical_.*txt$", recursive = TRUE, full.names = TRUE)) {
    bt <- fread(f, sep = "\t", colClasses = "character", quote = "")[-(1:2)]
    nm <- sub("^nationwidechildrens.org_clinical_(.*)_prad.txt$", "\\1", basename(f))
    fwrite(bt, file.path(out, paste0("biotab_", nm, ".tsv")), sep = "\t")
    message("BCR Biotab ", nm, ": ", nrow(bt), " rows x ", ncol(bt), " cols")
}

## CMI-MPC
out <- file.path(root, "gdc_cmi"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
gdir <- file.path(out, "GDCdata")
qr <- GDCquery("CMI-MPC", data.category = "Transcriptome Profiling",
               data.type = "Gene Expression Quantification", workflow.type = "STAR - Counts")
GDCdownload(qr, directory = gdir, method = "api")
fwrite(getResults(qr), file.path(out, "sample_sheet_rna.tsv"), sep = "\t")
qm <- GDCquery("CMI-MPC", data.category = "Simple Nucleotide Variation",
               data.type = "Masked Somatic Mutation", access = "open")
GDCdownload(qm, directory = gdir, method = "api")
fwrite(getResults(qm), file.path(out, "sample_sheet_maf.tsv"), sep = "\t")
for (ty in c("clinical", "biospecimen")) {
    d <- tryCatch(GDCquery_clinic("CMI-MPC", type = ty, save.csv = FALSE), error = function(e) { message(ty, ": ", conditionMessage(e)); NULL })
    if (is.null(d)) next
    d[] <- lapply(d, function(x) if (is.list(x)) vapply(x, paste, "", collapse = ";") else x)
    fwrite(d, file.path(out, sprintf("gdc_%s_CMI-MPC.tsv", ty)), sep = "\t")
    message("CMI-MPC ", ty, ": ", nrow(d), " rows x ", ncol(d), " cols")
}
message("DONE")
```

### `scripts/dl4_geo_list_suppl.sh`

*13 lines.*


```bash
#!/usr/bin/env bash
# List GEO series-level supplementary + matrix files with sizes (from the NCBI FTP HTTPS index).
# Usage: dl4_geo_list_suppl.sh GSE... > list.tsv
for g in "$@"; do
    stub=${g:0:${#g}-3}nnn
    for sub in suppl matrix; do
        curl -s --retry 3 "https://ftp.ncbi.nlm.nih.gov/geo/series/$stub/$g/$sub/" |
        grep -oP '<a href="[^"/?]+">[^<]+</a>\s+\S+ \S+\s+\S+' |
        sed -E 's|<a href="([^"]+)">[^<]+</a>\s+(\S+ \S+)\s+(\S+)|\1\t\3|' |
        awk -v g="$g" -v s="$sub" -v stub="$stub" 'BEGIN{OFS="\t"}{print g,s,$1,$2,"https://ftp.ncbi.nlm.nih.gov/geo/series/"stub"/"g"/"s"/"$1}'
    done
done
```

### `scripts/dl5_geo_download.sh`

*17 lines.*


```bash
#!/usr/bin/env bash
# Download GEO series matrix + supplementary files listed by dl4 (skip list via SKIP), extract RAW tars.
# Usage: dl5_geo_download.sh <suppl_list.tsv> <outdir>
set -euo pipefail
list=$1; outdir=$2
SKIP="GSE70770_RAW.tar"   # 16 GB IDAT/CEL; normalized HT-12 values are in the series matrix
awk -F'\t' -v skip="$SKIP" '$3!=skip{print $1"\t"$2"\t"$3"\t"$5}' "$list" |
while IFS=$'\t' read -r g sub f url; do
    d="$outdir/$g/$sub"; mkdir -p "$d"
    [[ -s $d/$f ]] && continue
    printf '%s\t%s\n' "$d/$f" "$url"
done | xargs -P 6 -L 1 bash -c 'curl -sSf --retry 5 --retry-delay 15 -o "$0.part" "$1" && mv "$0.part" "$0" && echo "OK $0" || echo "FAIL $1"'
for t in "$outdir"/*/suppl/*_RAW.tar; do
    x="${t%.tar}"; [[ -d $x ]] && continue
    mkdir -p "$x" && tar -xf "$t" -C "$x" --no-same-owner --no-same-permissions && echo "extracted $t"
done
```

### `scripts/dl6_icgc_merge.py`

*25 lines.*


```python
#!/usr/bin/env python3
"""Merge ICGC release_28 per-donor part files into <outdir>/<type>.<project>.tsv.gz with the header from headers/."""
import gzip, os, sys, glob

raw, outdir = sys.argv[1], sys.argv[2]
os.makedirs(outdir, exist_ok=True)
hdr_alias = {"ssm_open": "ssm_open"}
for proj in sorted(os.listdir(os.path.join(raw, "release_28/data"))):
    types = sorted({p.split("/")[-2] for p in glob.glob(f"{raw}/release_28/data/{proj}/*/*/part-*.gz")})
    for t in types:
        hf = f"{raw}/release_28/headers/{hdr_alias.get(t, t)}.tsv.gz"
        with gzip.open(hf, "rt") as fh:
            header = fh.read().rstrip("\n")
        parts = sorted(glob.glob(f"{raw}/release_28/data/{proj}/*/{t}/part-*.gz"))
        out = f"{outdir}/{t}.{proj}.tsv.gz"
        n = 0
        with gzip.open(out, "wt", compresslevel=3) as fo:
            fo.write(header + "\n")
            for p in parts:
                with gzip.open(p, "rt") as fi:
                    for line in fi:
                        if line.strip():
                            fo.write(line if line.endswith("\n") else line + "\n"); n += 1
        print(f"{proj}\t{t}\t{len(parts)} parts\t{n} rows", flush=True)
```

### `scripts/inv1_cbio_clinical.R`

*21 lines.*


```r
#!/usr/bin/env Rscript
# Inventory cBioPortal clinical columns: non-missing n and example values per study.
suppressPackageStartupMessages(library(data.table))
root <- "/mnt/raid5/martinliu/PRAD/data/raw/cbioportal"
na_tok <- c("", "NA", "[Not Available]", "[Not Applicable]", "[Unknown]", "[Not Evaluated]", "[Discrepancy]", "Unknown", "unknown", "N/A", "NaN", "[Completed]")
res <- rbindlist(lapply(setdiff(list.files(root), "tarballs"), function(s) {
    rbindlist(lapply(c("patient", "sample"), function(lv) {
        f <- file.path(root, s, sprintf("data_clinical_%s.txt", lv))
        if (!file.exists(f)) return(NULL)
        d <- fread(f, skip = "#", sep = "\t", colClasses = "character", na.strings = na_tok)
        d <- fread(f, sep = "\t", skip = 4, colClasses = "character", na.strings = na_tok)
        rbindlist(lapply(names(d), function(cn) {
            v <- d[[cn]]; v <- v[!is.na(v)]
            u <- unique(v)
            data.table(study = s, level = lv, n_rows = nrow(d), column = cn, n_nonmissing = length(v),
                       n_unique = length(u), examples = paste(head(names(sort(table(v), decreasing = TRUE)), 6), collapse = " | "))
        }))
    }))
}))
fwrite(res, "/mnt/raid5/martinliu/PRAD/results/inventory_cbioportal_clinical.tsv", sep = "\t")
```

### `scripts/inv2_geo_pheno.R`

*27 lines.*


```r
#!/usr/bin/env Rscript
# Parse local GEO series matrices -> per-GSE sample pheno tables + column inventory.
suppressPackageStartupMessages({ library(GEOquery); library(data.table) })
root <- "/mnt/raid5/martinliu/PRAD/data/raw/geo"
out <- file.path(root, "pheno"); dir.create(out, showWarnings = FALSE)
skip_cols <- "^(contact_|data_processing|supplementary_file|relation|status|submission_date|last_update|channel_count|data_row_count|taxid|geo_accession$|platform_id$|type$|extract_protocol|label|hyb_protocol|scan_protocol|growth_protocol|treatment_protocol)"
inv <- list()
for (g in list.dirs(root, recursive = FALSE, full.names = FALSE)) {
    mats <- list.files(file.path(root, g, "matrix"), "series_matrix.txt.gz$", full.names = TRUE)
    if (!length(mats)) next
    pd <- rbindlist(lapply(mats, function(m) {
        e <- getGEO(filename = m, getGPL = FALSE)
        p <- as.data.table(pData(e), keep.rownames = "gsm")
        p[, platform := annotation(e)]
        p[, lapply(.SD, as.character)]
    }), fill = TRUE)
    pd <- pd[, !grepl(skip_cols, names(pd)), with = FALSE]
    fwrite(pd, file.path(out, paste0(g, "_pheno.tsv")), sep = "\t")
    for (cn in setdiff(names(pd), "gsm")) {
        v <- pd[[cn]]; v <- v[!is.na(v) & v != ""]
        inv[[length(inv) + 1]] <- data.table(gse = g, n_samples = nrow(pd), column = cn, n_nonmissing = length(v),
            n_unique = uniqueN(v), examples = paste(head(names(sort(table(v), decreasing = TRUE)), 6), collapse = " | "))
    }
    message(g, ": ", nrow(pd), " samples, ", ncol(pd), " cols")
}
fwrite(rbindlist(inv), "/mnt/raid5/martinliu/PRAD/results/inventory_geo_pheno.tsv", sep = "\t")
```

### `scripts/inv3_icgc_gdc_clinical.R`

*33 lines.*


```r
#!/usr/bin/env Rscript
# Inventory ICGC donor/specimen/therapy columns, TCGA Biotab and CMI-MPC clinical; ICGC specimen types and expression coverage.
suppressPackageStartupMessages(library(data.table))
root <- "/mnt/raid5/martinliu/PRAD/data/raw"
na_tok <- c("", "NA", "[Not Available]", "[Not Applicable]", "[Unknown]", "[Not Evaluated]", "[Discrepancy]", "'--", "not reported", "Unknown")
inv_tab <- function(d, src, tab) rbindlist(lapply(names(d), function(cn) {
    v <- d[[cn]]; v <- v[!is.na(v)]
    data.table(source = src, table = tab, n_rows = nrow(d), column = cn, n_nonmissing = length(v), n_unique = uniqueN(v),
               examples = paste(head(names(sort(table(v), decreasing = TRUE)), 6), collapse = " | "))
}))
inv <- list()
for (f in list.files(file.path(root, "icgc/merged"), "^(donor|specimen|sample|donor_therapy|donor_surgery)\\..*tsv.gz$", full.names = TRUE)) {
    d <- fread(f, colClasses = "character", na.strings = na_tok)
    p <- strsplit(sub(".tsv.gz", "", basename(f)), ".", fixed = TRUE)[[1]]
    inv[[f]] <- inv_tab(d, p[2], p[1])
}
for (f in list.files(file.path(root, "tcga/clinical"), "tsv$", full.names = TRUE))
    inv[[f]] <- inv_tab(fread(f, colClasses = "character", na.strings = na_tok), "TCGA-PRAD", sub(".tsv", "", basename(f)))
for (f in list.files(file.path(root, "gdc_cmi"), "^gdc_.*tsv$", full.names = TRUE))
    inv[[f]] <- inv_tab(fread(f, colClasses = "character", na.strings = na_tok), "CMI-MPC", sub(".tsv", "", basename(f)))
fwrite(rbindlist(inv), "/mnt/raid5/martinliu/PRAD/results/inventory_icgc_gdc_clinical.tsv", sep = "\t")

# specimen types per project, and donors with expression
for (pr in c("PRAD-CA", "PRAD-UK", "PRAD-CN", "PRAD-FR", "EOPC-DE")) {
    sp <- fread(file.path(root, sprintf("icgc/merged/specimen.%s.tsv.gz", pr)))
    cat("\n==", pr, "specimen_type\n"); print(sp[, .(n_specimen = .N, n_donor = uniqueN(icgc_donor_id)), by = specimen_type])
    for (ty in c("exp_seq", "exp_array")) {
        f <- file.path(root, sprintf("icgc/merged/%s.%s.tsv.gz", ty, pr)); if (!file.exists(f)) next
        e <- fread(cmd = sprintf("zcat %s | cut -f1-4", f))
        cat(ty, ": donors", uniqueN(e$icgc_donor_id), " specimens", uniqueN(e$icgc_specimen_id), " samples", uniqueN(e$icgc_sample_id), "\n")
    }
}
```

### `scripts/inv4_expr_endpoint_overlap.R`

*55 lines.*


```r
#!/usr/bin/env Rscript
# Per cohort: n with expression, n with each endpoint, n with both (events among them).
suppressPackageStartupMessages(library(data.table))
R <- "/mnt/raid5/martinliu/PRAD/data/raw"
na <- c("", "NA", "[Not Available]", "[Unknown]", "[Not Applicable]", "[Discrepancy]", "N/A", "UNK")
cb <- function(s, lv) fread(sprintf("%s/cbioportal/%s/data_clinical_%s.txt", R, s, lv), skip = 4, na.strings = na)
cbx <- function(s, f) names(fread(sprintf("%s/cbioportal/%s/%s", R, s, f), nrows = 0))[-(1:2)]
res <- list()
add <- function(cohort, expr, n_expr, endpoint, ids_expr, ids_ep, events) {
    both <- intersect(ids_expr, ids_ep)
    res[[length(res) + 1]] <<- data.table(cohort, expr, n_expr, endpoint, n_endpoint = length(unique(ids_ep)),
        n_both = length(both), events_both = sum(unique(events)[] %in% both))
}
## TCGA: RNA (GDC STAR counts tumours, symlinked) x BCR (Biotab) / PFI (PanCan)
ss <- fread(sprintf("%s/tcga/clinical/gdc_biospecimen_TCGA-PRAD.tsv", R))
rna_files <- list.files(sprintf("%s/tcga/GDCdata/TCGA-PRAD/Transcriptome_Profiling/Gene_Expression_Quantification", R), recursive = TRUE)
pt <- cb("prad_tcga", "patient"); pc <- cb("prad_tcga_pan_can_atlas_2018", "patient")
st <- cb("prad_tcga", "sample"); tum <- unique(substr(st[SAMPLE_TYPE == "Primary"]$SAMPLE_ID, 1, 12))
rs <- cbx("prad_tcga_pan_can_atlas_2018", "data_mrna_seq_v2_rsem.txt"); rs_pt <- unique(substr(rs[substr(rs, 14, 15) == "01"], 1, 12))
bt <- fread(sprintf("%s/tcga/clinical/biotab_patient.tsv", R), na.strings = na)
add("TCGA-PRAD", "RNA-seq (PanCan RSEM tumours)", length(rs_pt), "BCR (Biotab indicator)", rs_pt, bt[!is.na(biochemical_recurrence_indicator)]$bcr_patient_barcode, bt[biochemical_recurrence_indicator == "YES"]$bcr_patient_barcode)
add("TCGA-PRAD", "RNA-seq (PanCan RSEM tumours)", length(rs_pt), "PFI (TCGA-CDR)", rs_pt, pc$PATIENT_ID, pc[PFS_STATUS == "1:PROGRESSION"]$PATIENT_ID)
add("TCGA-PRAD", "RNA-seq (PanCan RSEM tumours)", length(rs_pt), "OS", rs_pt, pc$PATIENT_ID, pc[OS_STATUS == "1:DECEASED"]$PATIENT_ID)
## CPC-GENE: ICGC exp_array / exp_seq / GSE84043 CEL x BCR (prad_cpcg_2017)
dn <- fread(sprintf("%s/icgc/merged/donor.PRAD-CA.tsv.gz", R))
cp <- cb("prad_cpcg_2017", "patient")[grepl("^CPCG", PATIENT_ID)]
cp[, id := sub("^(CPCG)0*([0-9]+).*", "\\1\\2", PATIENT_ID)]
norm <- function(x) sub("^(CPCG)_?0*([0-9]+).*", "\\1\\2", x)
dn[, id := norm(submitted_donor_id)]
for (ty in c("exp_array", "exp_seq")) {
    e <- fread(cmd = sprintf("zcat %s/icgc/merged/%s.PRAD-CA.tsv.gz | cut -f1 | sort -u", R, ty))
    ids <- dn[icgc_donor_id %in% e[[1]]]$id
    add("CPC-GENE", paste0("ICGC ", ty), length(ids), "BCR (cBioPortal prad_cpcg_2017)", ids, cp[!is.na(BIOCHEMICAL_RECURRENCE_INDICATOR)]$id, cp[BIOCHEMICAL_RECURRENCE_INDICATOR == "YES"]$id)
}
cel <- unique(norm(sub(".*_(CPCG_[0-9]+).*", "\\1", list.files(sprintf("%s/geo/GSE84043/suppl/GSE84043_RAW", R), "CEL.gz$"))))
add("CPC-GENE", "GSE84043 HuGene 2.0 CEL", length(cel), "BCR (cBioPortal prad_cpcg_2017)", cel, cp[!is.na(BIOCHEMICAL_RECURRENCE_INDICATOR)]$id, cp[BIOCHEMICAL_RECURRENCE_INDICATOR == "YES"]$id)
cat("CPC-GENE example donor ids:", head(dn$submitted_donor_id, 3), "| cbio:", head(cp$PATIENT_ID, 3), "\n")
## PRAD-FR
fr <- fread(sprintf("%s/icgc/merged/donor.PRAD-FR.tsv.gz", R))
add("PRAD-FR", "ICGC exp_seq/exp_array", 25, "relapse (ICGC donor)", fr$icgc_donor_id, fr[!is.na(disease_status_last_followup)]$icgc_donor_id, fr[disease_status_last_followup %in% c("relapse", "progression")]$icgc_donor_id)
## CamCaP GSE70770 HT-12 tumours
g <- fread(sprintf("%s/geo/pheno/GSE70770_pheno.tsv", R))[platform == "GPL10558" & tolower(`sample type:ch1`) %in% c("tumour", "tumor")]
add("CamCaP GSE70770", "HT-12 array tumours", nrow(g), "BCR (GEO)", g$gsm, g[`biochemical relapse (bcr):ch1` %in% c("Y", "N")]$gsm, g[`biochemical relapse (bcr):ch1` == "Y"]$gsm)
## GSE297742
k <- fread(sprintf("%s/geo/GSE297742/suppl/GSE297742_clinical_metadata.csv.gz", R))
add("GSE297742 (Yonsei)", "biopsy TPM", nrow(k), "1st-line progression", k$patient_id, k[!is.na(`1st_Progression`)]$patient_id, k[`1st_Progression` == 1]$patient_id)
## SU2C 2019 OS x polyA / capture RNA
ss <- cb("prad_su2c_2019", "sample"); sp <- cb("prad_su2c_2019", "patient")
for (f in c("data_mrna_seq_fpkm_polya.txt", "data_mrna_seq_fpkm_capture.txt")) {
    ids <- unique(ss[SAMPLE_ID %in% cbx("prad_su2c_2019", f)]$PATIENT_ID)
    add("SU2C 2019 mCRPC", f, length(ids), "OS", ids, sp[!is.na(OS_STATUS)]$PATIENT_ID, sp[OS_STATUS == "1:DECEASED"]$PATIENT_ID)
}
out <- rbindlist(res); print(out)
fwrite(out, "/mnt/raid5/martinliu/PRAD/results/inventory_expr_endpoint_overlap.tsv", sep = "\t")
```

### `scripts/ac1_tcga_nccn_actionability.R`

*70 lines.*


```r
#!/usr/bin/env Rscript
# New research line (2026-11-10): how many TCGA-PRAD tumours carry NO biomarker that the current NCCN Prostate Cancer guideline
# (v5.2026, 23 Jan 2026; patient version checked) matches to a targeted drug.
# NCCN biomarker-matched options (all in metastatic disease; gene lists from the FDA labels the guideline follows):
#   BRCA1/2                      olaparib + abiraterone, niraparib + abiraterone, rucaparib
#   HRR (PROfound, olaparib)     BRCA1 BRCA2 ATM BARD1 BRIP1 CDK12 CHEK1 CHEK2 FANCL PALB2 RAD51B RAD51C RAD51D RAD54L
#   HRR (TALAPRO-2, talazoparib + enzalutamide)  ATM ATR BRCA1 BRCA2 CDK12 CHEK2 FANCA MLH1 MRE11A NBN PALB2 RAD51C
#   MSI-H / dMMR / TMB-H         pembrolizumab: MSIsensor > 10 or MANTIS > 0.6; deleterious MLH1/MSH2/MSH6/PMS2 (dMMR proxy);
#                                TMB >= 10 mut/Mb (TCGA nonsynonymous TMB)
#   PSMA-positive (PSMA-PET)     177Lu-PSMA-617; imaging-defined, so only reported as an FOLH1 mRNA proxy, not counted as genomic
# Tumour-agnostic FDA approvals not listed in the NCCN prostate guideline (reported separately): NTRK1/2/3 or RET fusion, BRAF V600E,
#   ERBB2 amplification (proxy for HER2 IHC 3+; trastuzumab deruxtecan).
# Deleterious = truncating (nonsense, frameshift, splice site, nonstop, start loss), or missense/in-frame that is a hotspot or
#   ClinVar pathogenic / likely pathogenic, or GISTIC deep deletion (-2). Mono-allelic counts (as in the FDA labels).
# Limits: somatic only (TCGA germline is controlled access); primary untreated tumours, whereas the drugs are for mCRPC/mHSPC.
suppressPackageStartupMessages({ library(data.table) })
D <- "/mnt/raid5/martinliu/PRAD/data/raw/cbioportal/prad_tcga_pan_can_atlas_2018"; RES <- "/mnt/raid5/martinliu/PRAD/results/actionability"
dir.create(RES, showWarnings = FALSE)
brca <- c("BRCA1", "BRCA2")
hrr_o <- c("BRCA1", "BRCA2", "ATM", "BARD1", "BRIP1", "CDK12", "CHEK1", "CHEK2", "FANCL", "PALB2", "RAD51B", "RAD51C", "RAD51D", "RAD54L")
hrr_t <- c("ATM", "ATR", "BRCA1", "BRCA2", "CDK12", "CHEK2", "FANCA", "MLH1", "MRE11A", "MRE11", "NBN", "PALB2", "RAD51C")
mmr <- c("MLH1", "MSH2", "MSH6", "PMS2")
genes <- unique(c(hrr_o, hrr_t, mmr))
cs <- fread(file.path(D, "data_clinical_sample.txt"), skip = 4)
mu <- fread(file.path(D, "data_mutations.txt"), select = c("Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode", "HGVSp_Short", "Hotspot", "CLIN_SIG"))
cn <- fread(file.path(D, "data_cna.txt")); sv <- fread(file.path(D, "data_sv.txt"))
smp <- intersect(cs$SAMPLE_ID, intersect(unique(mu$Tumor_Sample_Barcode), names(cn)))
smp <- union(smp, intersect(cs[SOMATIC_STATUS == "Matched", SAMPLE_ID], names(cn)))  # tumours with zero mutations still count
cat(sprintf("tumours with mutation + CNA data: %d\n", length(smp)))
trunc <- c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Nonstop_Mutation", "Translation_Start_Site")
mu <- mu[Hugo_Symbol %in% genes & Tumor_Sample_Barcode %in% smp]
mu[, deleterious := Variant_Classification %in% trunc | Hotspot == 1 |
       (grepl("pathogenic", CLIN_SIG, ignore.case = TRUE) & !grepl("conflicting|benign", CLIN_SIG, ignore.case = TRUE))]
cat("\nall mutations in guideline genes (deleterious flag):\n"); print(mu[, .N, by = .(Hugo_Symbol, Variant_Classification, deleterious)][order(Hugo_Symbol)])
dd <- melt(cn[Hugo_Symbol %in% genes, c("Hugo_Symbol", smp), with = FALSE], id.vars = "Hugo_Symbol", variable.name = "sample", value.name = "gistic")[gistic == -2]
alt <- rbind(mu[deleterious == TRUE, .(sample = Tumor_Sample_Barcode, gene = Hugo_Symbol, type = paste0("mut:", HGVSp_Short))],
             dd[, .(sample = as.character(sample), gene = Hugo_Symbol, type = "deep_del")])
alt[gene == "MRE11A", gene := "MRE11"]; hrr_t[hrr_t == "MRE11A"] <- "MRE11"; hrr_t <- unique(hrr_t)
has <- function(g) smp %in% alt[gene %in% g, sample]
tab <- data.table(sample = smp)
tab[, `:=`(BRCA = has(brca), HRR_olaparib = has(hrr_o), HRR_talazoparib = has(hrr_t), MMR_gene = has(mmr))]
c2 <- cs[match(smp, SAMPLE_ID)]
tab[, `:=`(MSIsensor = c2$MSI_SENSOR_SCORE, MANTIS = c2$MSI_SCORE_MANTIS, TMB = c2$TMB_NONSYNONYMOUS)]
tab[, `:=`(MSI_H = (!is.na(MSIsensor) & MSIsensor > 10) | (!is.na(MANTIS) & MANTIS > 0.6), TMB_H = !is.na(TMB) & TMB >= 10)]
tab[, pembro := MSI_H | MMR_gene | TMB_H]
tab[, NCCN_any := HRR_olaparib | HRR_talazoparib | pembro]
## tumour-agnostic (not in NCCN prostate)
fus <- sv[Sample_Id %in% smp & (Site1_Hugo_Symbol %in% c("NTRK1", "NTRK2", "NTRK3", "RET") | Site2_Hugo_Symbol %in% c("NTRK1", "NTRK2", "NTRK3", "RET")) &
          Site1_Hugo_Symbol != Site2_Hugo_Symbol]
bm <- fread(file.path(D, "data_mutations.txt"), select = c("Hugo_Symbol", "Tumor_Sample_Barcode", "HGVSp_Short"))[Hugo_Symbol == "BRAF" & HGVSp_Short == "p.V600E"]
er <- unlist(cn[Hugo_Symbol == "ERBB2", smp, with = FALSE]);
tab[, `:=`(NTRK_RET_fusion = sample %in% fus$Sample_Id, BRAF_V600E = sample %in% bm$Tumor_Sample_Barcode, ERBB2_amp = er[sample] == 2)]
tab[, agnostic := NTRK_RET_fusion | BRAF_V600E | ERBB2_amp]
## PSMA proxy
rs <- fread(file.path(D, "data_mrna_seq_v2_rsem.txt"))[Hugo_Symbol == "FOLH1"]
fol <- log2(unlist(rs[1, -(1:2)]) + 1); tab[, FOLH1_log2 := fol[sample]]
fwrite(tab, file.path(RES, "ac1_tcga_actionability.tsv"), sep = "\t"); fwrite(alt, file.path(RES, "ac1_tcga_alterations.tsv"), sep = "\t")

n <- nrow(tab); pc <- function(x) sprintf("%d (%.1f%%)", sum(x, na.rm = TRUE), 100 * mean(x, na.rm = TRUE))
sm <- data.table(category = c("BRCA1/2", "HRR, olaparib list", "HRR, talazoparib list", "MSI-H (MSIsensor>10 or MANTIS>0.6)", "MMR gene deleterious",
                              "TMB >= 10", "pembrolizumab-eligible (any of above three)", "ANY NCCN biomarker-matched drug",
                              "NO NCCN biomarker-matched drug", "tumour-agnostic only (NTRK/RET fusion, BRAF V600E, ERBB2 amp)",
                              "NO NCCN and NO tumour-agnostic target"),
                 n_pct = c(pc(tab$BRCA), pc(tab$HRR_olaparib), pc(tab$HRR_talazoparib), pc(tab$MSI_H), pc(tab$MMR_gene), pc(tab$TMB_H), pc(tab$pembro),
                           pc(tab$NCCN_any), pc(!tab$NCCN_any), pc(!tab$NCCN_any & tab$agnostic), pc(!tab$NCCN_any & !tab$agnostic)))
fwrite(sm, file.path(RES, "ac1_tcga_summary.tsv"), sep = "\t")
options(width = 200); cat(sprintf("\n== TCGA-PRAD, n = %d ==\n", n)); print(sm)
cat("\nalterations per gene (deleterious, unique tumours):\n"); print(alt[, .(tumours = uniqueN(sample), deep_del = sum(type == "deep_del")), by = gene][order(-tumours)])
cat("\nFOLH1 (PSMA) log2 RSEM: "); print(summary(tab$FOLH1_log2))
```

### `scripts/ac2_metastatic_actionability.R`

*63 lines.*


```r
#!/usr/bin/env Rscript
# ac1 repeated in the metastatic / clinical-sequencing cohorts, at PATIENT level (a patient is actionable if any of their samples is):
#   SU2C/PCF 2019 (prad_su2c_2019; mCRPC WES, 444 samples), MSK-IMPACT (prostate_msk_2024; 2,260 samples, primary + metastasis,
#   targeted panels IMPACT341-505). Same NCCN v5.2026 biomarker rules as ac1; TCGA (ac1) re-run with the same function for comparison.
# Differences forced by the data:
#   - MSK mutation files have no Hotspot / ClinVar fields: deleterious = truncating or deep deletion (missense pathogenic missed);
#     a "truncating + deep deletion only" variant is also computed for TCGA and SU2C so cohorts are comparable.
#   - MSI: TCGA MSIsensor > 10 or MANTIS > 0.6; MSK MSI_TYPE == "Instable"; SU2C has no MSI score (MMR gene + TMB only).
#   - FANCL is not on IMPACT panels.
# Also reported for the non-major group: outcome (OS / PFS) and RNA availability, the sample sizes usable for validation.
suppressPackageStartupMessages({ library(data.table) })
B <- "/mnt/raid5/martinliu/PRAD/data/raw/cbioportal"; RES <- "/mnt/raid5/martinliu/PRAD/results/actionability"
hrr <- c("BRCA1", "BRCA2", "ATM", "BARD1", "BRIP1", "CDK12", "CHEK1", "CHEK2", "FANCL", "PALB2", "RAD51B", "RAD51C", "RAD51D", "RAD54L",
         "ATR", "FANCA", "MRE11", "MRE11A", "NBN")
mmr <- c("MLH1", "MSH2", "MSH6", "PMS2"); genes <- c(hrr, mmr)
trunc <- c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Nonstop_Mutation", "Translation_Start_Site")
rd <- function(f) fread(f, skip = sum(grepl("^#", readLines(f, n = 10))))
run <- function(study, msi_fun) {
    d <- file.path(B, study); cs <- rd(file.path(d, "data_clinical_sample.txt")); cp <- rd(file.path(d, "data_clinical_patient.txt"))
    cnf <- list.files(d, "^data_(cna|CNA)\\.txt$", full.names = TRUE); cn <- fread(cnf)
    mu <- fread(file.path(d, "data_mutations.txt"), skip = "Hugo_Symbol")
    for (k in c("Hotspot", "CLIN_SIG")) if (!k %in% names(mu)) mu[[k]] <- NA
    smp <- cs$SAMPLE_ID
    mu <- mu[Hugo_Symbol %in% genes & Tumor_Sample_Barcode %in% smp]
    mu[, tr := Variant_Classification %in% trunc]
    mu[, del := tr | (!is.na(Hotspot) & Hotspot == 1) |
           (grepl("pathogenic", CLIN_SIG, ignore.case = TRUE) & !grepl("conflicting|benign", CLIN_SIG, ignore.case = TRUE))]
    g1 <- intersect(genes, cn$Hugo_Symbol); sc <- intersect(smp, names(cn))
    dd <- melt(cn[Hugo_Symbol %in% g1, c("Hugo_Symbol", sc), with = FALSE], id.vars = "Hugo_Symbol", variable.name = "s", value.name = "v")[v == -2]
    alt <- rbind(mu[del == TRUE, .(sample = Tumor_Sample_Barcode, gene = Hugo_Symbol, tr)], dd[, .(sample = as.character(s), gene = Hugo_Symbol, tr = TRUE)])
    alt[, gene := sub("MRE11A", "MRE11", gene)]
    t <- data.table(sample = smp, patient = cs$PATIENT_ID)
    t[, `:=`(HRR = sample %in% alt$sample[alt$gene %in% hrr], HRR_tr = sample %in% alt[tr == TRUE & gene %in% hrr, sample],
             MMR = sample %in% alt$sample[alt$gene %in% mmr], MMR_tr = sample %in% alt[tr == TRUE & gene %in% mmr, sample],
             BRCA = sample %in% alt[gene %in% c("BRCA1", "BRCA2"), sample])]
    t[, MSI_H := msi_fun(cs)]; t[, TMB_H := !is.na(cs$TMB_NONSYNONYMOUS) & cs$TMB_NONSYNONYMOUS >= 10]
    t[, `:=`(act = HRR | MMR | MSI_H | TMB_H, act_tr = HRR_tr | MMR_tr | MSI_H | TMB_H)]
    if ("SAMPLE_TYPE" %in% names(cs)) t[, type := cs$SAMPLE_TYPE] else t[, type := "Metastasis (mCRPC)"]
    p <- t[, .(n_samples = .N, BRCA = any(BRCA), act = any(act), act_tr = any(act_tr), MSI_TMB = any(MSI_H | TMB_H | MMR),
               any_met = any(grepl("Metast|mCRPC", type))), by = patient]
    keep <- intersect(c("OS_STATUS", "OS_MONTHS", "PFS_STATUS", "PFS_MONTHS"), names(cp))
    p <- merge(p, cp[, c("PATIENT_ID", keep), with = FALSE], by.x = "patient", by.y = "PATIENT_ID", all.x = TRUE)
    rna <- list.files(d, "^data_mrna_seq_(v2_rsem|fpkm_polya|fpkm_capture)\\.txt$", full.names = TRUE)
    rs <- if (length(rna)) unique(unlist(lapply(rna, function(f) names(fread(f, nrows = 0))))) else character()
    p[, has_rna := patient %in% t[sample %in% rs, patient]]
    p[, cohort := study]; p
}
co <- list(
    TCGA = run("prad_tcga_pan_can_atlas_2018", function(cs) (!is.na(cs$MSI_SENSOR_SCORE) & cs$MSI_SENSOR_SCORE > 10) | (!is.na(cs$MSI_SCORE_MANTIS) & cs$MSI_SCORE_MANTIS > 0.6)),
    SU2C_2019 = run("prad_su2c_2019", function(cs) rep(FALSE, nrow(cs))),
    MSK_IMPACT_2024 = run("prostate_msk_2024", function(cs) !is.na(cs$MSI_TYPE) & cs$MSI_TYPE == "Instable"))
P <- rbindlist(co, fill = TRUE, idcol = "set"); fwrite(P, file.path(RES, "ac2_patient_actionability.tsv"), sep = "\t")
ev <- function(s) sum(grepl("^1", s), na.rm = TRUE)
sm <- function(x, lab) x[, .(group = lab, patients = .N, BRCA = sum(BRCA), MSI_TMB_MMR = sum(MSI_TMB), actionable = sum(act),
                              non_major = sum(!act), non_major_pct = round(100 * mean(!act), 1), non_major_strict = sum(!act_tr),
                              nm_with_OS = sum(!act & !is.na(OS_STATUS) & OS_STATUS != ""), nm_OS_events = ev(OS_STATUS[!act]),
                              nm_PFS_events = if ("PFS_STATUS" %in% names(x)) ev(PFS_STATUS[!act]) else NA_integer_, nm_with_RNA = sum(!act & has_rna)), by = set]
out <- rbind(sm(P, "all patients"), sm(P[set == "MSK_IMPACT_2024" & any_met == TRUE], "MSK: patients with a metastatic sample"),
             sm(P[set == "MSK_IMPACT_2024" & any_met == FALSE], "MSK: primary samples only"), fill = TRUE)[!(group != "all patients" & set != "MSK_IMPACT_2024")]
fwrite(out, file.path(RES, "ac2_cohort_summary.tsv"), sep = "\t")
options(width = 250); print(out)
cat("\nnote: 'non_major_strict' = also counts missense-only callers as non-actionable (truncating + deep deletion rule, as MSK)\n")
```

### `scripts/ac3_primary_validation_inventory.R`

*60 lines.*


```r
#!/usr/bin/env Rscript
# Validation inventory for the non-major-risk group in primary-tumour cohorts that have RNA + outcome (BCR) and some DNA data.
# Same NCCN v5.2026 rule as ac1/ac2 (deleterious HRR / MMR alteration, MSI-H, TMB >= 10), but each cohort only has part of the DNA:
#   CPCGENE (ICGC PRAD-CA WGS ssm): mutations only (ICGC CNA "loss" does not separate homozygous deletions); TMB = coding non-silent / 30 Mb
#   PRAD-FR (ICGC PRAD-FR WGS ssm): mutations only
#   DKFZ (cBioPortal prostate_dkfz_2018, WGS): mutations only (Hotspot field used)
#   MSKCC 2010 (cBioPortal prad_mskcc): GISTIC deep deletions only (its mutation data is a hotspot Sequenom panel)
# Mutation rule: truncating (stop gained, frameshift, splice donor/acceptor, start/stop lost) or hotspot where available.
# Because one alteration class is missing in each cohort, the non-major count is an upper bound (some actionable cases are missed);
# expected miss: in TCGA, of the 93 actionable patients, the share found by mutations only and by deep deletion only is printed.
suppressPackageStartupMessages({ library(data.table); library(org.Hs.eg.db) })
IC <- "/mnt/raid5/martinliu/PRAD/data/raw/icgc/merged"; CB <- "/mnt/raid5/martinliu/PRAD/data/raw/cbioportal"
PB <- "/mnt/raid5/martinliu/PRAD/data/proc/bulk"; RES <- "/mnt/raid5/martinliu/PRAD/results/actionability"
hrr <- c("BRCA1", "BRCA2", "ATM", "BARD1", "BRIP1", "CDK12", "CHEK1", "CHEK2", "FANCL", "PALB2", "RAD51B", "RAD51C", "RAD51D", "RAD54L",
         "ATR", "FANCA", "MRE11", "NBN"); mmr <- c("MLH1", "MSH2", "MSH6", "PMS2"); genes <- c(hrr, mmr)
icgc <- function(p) {
    s <- fread(cmd = paste("zcat", file.path(IC, paste0("ssm_open.", p, ".tsv.gz"))), select = c("icgc_mutation_id", "icgc_donor_id", "consequence_type", "gene_affected"))
    don <- unique(s$icgc_donor_id)
    tr <- c("stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant", "start_lost", "stop_lost")
    ns <- c(tr, "missense_variant", "inframe_deletion", "inframe_insertion", "disruptive_inframe_deletion", "disruptive_inframe_insertion")
    s <- unique(s[consequence_type %in% ns, .(icgc_mutation_id, icgc_donor_id, gene_affected, tr = consequence_type %in% tr)])
    s[, gene := suppressMessages(mapIds(org.Hs.eg.db, gene_affected, "SYMBOL", "ENSEMBL"))]
    tmb <- s[, .(tmb = uniqueN(icgc_mutation_id) / 30), by = icgc_donor_id]
    a <- s[tr == TRUE & gene %in% genes, unique(icgc_donor_id)]
    data.table(sample = don, act = don %in% a | don %in% tmb[tmb >= 10, icgc_donor_id]) }
cbio_mut <- function(st) {
    m <- fread(file.path(CB, st, "data_mutations.txt"), skip = "Hugo_Symbol"); cs <- fread(file.path(CB, st, "data_clinical_sample.txt"), skip = 4)
    tr <- c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Nonstop_Mutation", "Translation_Start_Site")
    a <- m[Hugo_Symbol %in% genes & (Variant_Classification %in% tr | (!is.na(Hotspot) & Hotspot == 1)), unique(Tumor_Sample_Barcode)]
    cs[, .(sample = SAMPLE_ID, patient = PATIENT_ID, act = SAMPLE_ID %in% a | (!is.na(TMB_NONSYNONYMOUS) & TMB_NONSYNONYMOUS >= 10))] }
link <- function(x, co) { o <- readRDS(file.path(PB, paste0(co, ".rds"))); cl <- as.data.table(o$clin)
    m <- merge(x, cl[, .(sample, bcr_event, bcr_time_m)], by = "sample")
    m[, .(cohort = co, dna_patients = nrow(x), with_RNA_BCR = .N, non_major = sum(!act), non_major_pct = round(100 * mean(!act), 1),
          nm_BCR_events = sum(bcr_event[!act] == 1, na.rm = TRUE))] }
out <- list(); calls <- list()
calls$CPCGENE <- icgc("PRAD-CA"); calls$PRADFR <- icgc("PRAD-FR")
out$CPCGENE <- cbind(link(calls$CPCGENE, "CPCGENE"), dna = "WGS mutations (no deep-deletion calls)")
out$PRADFR <- cbind(link(calls$PRADFR, "PRADFR"), dna = "WGS mutations (no deep-deletion calls)")
## DKFZ: RNA + BCR inside cBioPortal
dk <- cbio_mut("prostate_dkfz_2018"); dcp <- fread(file.path(CB, "prostate_dkfz_2018/data_clinical_patient.txt"), skip = 4)
rn <- names(fread(file.path(CB, "prostate_dkfz_2018/data_mrna_seq_rpkm.txt"), nrows = 0))
dkp <- dk[, .(act = any(act), rna = any(sample %in% rn)), by = patient][dcp, on = c(patient = "PATIENT_ID"), nomatch = 0]
calls$DKFZ <- dk[, .(sample, patient, act)]
out$DKFZ <- dkp[, .(cohort = "DKFZ (early-onset)", dna_patients = .N, with_RNA_BCR = sum(rna & !is.na(BCR_STATUS)), non_major = sum(!act & rna & !is.na(BCR_STATUS)),
                    non_major_pct = round(100 * mean(!act[rna & !is.na(BCR_STATUS)]), 1), nm_BCR_events = sum(!act & rna & BCR_STATUS == 1, na.rm = TRUE),
                    dna = "WGS mutations (no deep-deletion calls)")]
## MSKCC 2010: deep deletions only
cn <- fread(file.path(CB, "prad_mskcc/data_cna.txt")); sm <- setdiff(names(cn), c("Hugo_Symbol", "Entrez_Gene_Id"))
dd <- sm[colSums(as.matrix(cn[Hugo_Symbol %in% genes, ..sm]) == -2, na.rm = TRUE) > 0]
calls$MSKCC <- data.table(sample = sm, act = sm %in% dd)
out$MSKCC <- cbind(link(calls$MSKCC, "MSKCC"), dna = "aCGH deep deletions only (no mutation calls)")
res <- rbindlist(out, fill = TRUE)
## how much is missed when one class is absent (TCGA reference)
tc <- fread(file.path(RES, "ac1_tcga_alterations.tsv")); ta <- fread(file.path(RES, "ac1_tcga_actionability.tsv"))
act <- ta[NCCN_any == TRUE, sample]; mut_only <- union(tc[type != "deep_del", sample], ta[pembro == TRUE, sample]); dd_only <- tc[type == "deep_del", sample]
cat(sprintf("TCGA reference: actionable %d; found by mutations/MSI/TMB alone %d (%.0f%%); by deep deletions alone %d (%.0f%%)\n", length(act),
    length(intersect(act, mut_only)), 100 * length(intersect(act, mut_only)) / length(act), length(intersect(act, dd_only)), 100 * length(intersect(act, dd_only)) / length(act)))
fwrite(res, file.path(RES, "ac3_primary_validation_inventory.tsv"), sep = "\t")
fwrite(rbindlist(calls, idcol = "cohort", fill = TRUE), file.path(RES, "ac3_sample_calls.tsv"), sep = "\t"); options(width = 220); print(res)
```

### `scripts/ac4_stockholm_camcap_deepdel.R`

*68 lines.*


```r
#!/usr/bin/env Rscript
# Deep (homozygous-level) deletion calls of the NCCN HRR / MMR genes in Stockholm (SNP6, gs8) and CamCaP (Omni2.5, gs10) segments,
# to classify non-major-risk tumours (these cohorts have no mutation, MSI or TMB data, so the non-major count is an upper bound).
# Calibration (array log2 ratios are compressed by purity and platform):
#   1. TCGA (SNP6 segments + GISTIC thresholded calls, same gene set + PTEN NKX3-1 CHD1 RB1 TP53 CDKN1B MAP3K7 as calibration genes):
#      gene seg value = length-weighted mean of segments overlapping the gene; threshold t_TCGA = the value that best separates
#      GISTIC -2 from the rest (Youden).
#   (threshold chosen to separate GISTIC -2 from -1, i.e. deep from hemizygous; separating -2 from all calls picks a hemizygous level)
#   2. Platform scale factor = median over the three most often deleted genes (PTEN, NKX3-1, CHD1) and quantiles 5% / 10% of
#      (cohort quantile / TCGA quantile), using only quantiles < -0.2 in TCGA; deletion frequencies are similar across RP cohorts.
#   3. Cohort threshold = t_TCGA x factor. Sensitivity: x 0.75 and x 1.25.
# Stricter rule (sensitivity): CN call AND own-gene mRNA z <= -1. In TCGA only 47% of GISTIC -2 calls in these genes have z <= -1
#   (FANCA median z 0.03), so array CN calls alone over-call.
# Checks: call rate vs TCGA; own-gene mRNA (z within cohort) in called vs other tumours (homozygous loss should lower it).
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(TxDb.Hsapiens.UCSC.hg19.knownGene); library(org.Hs.eg.db) })
G <- "/mnt/raid5/martinliu/PRAD/data/proc/genomic"; CB <- "/mnt/raid5/martinliu/PRAD/data/raw/cbioportal/prad_tcga_pan_can_atlas_2018"
PB <- "/mnt/raid5/martinliu/PRAD/data/proc/bulk"; RES <- "/mnt/raid5/martinliu/PRAD/results"
hrr <- c("BRCA1", "BRCA2", "ATM", "BARD1", "BRIP1", "CDK12", "CHEK1", "CHEK2", "FANCL", "PALB2", "RAD51B", "RAD51C", "RAD51D", "RAD54L",
         "ATR", "FANCA", "MRE11", "NBN"); mmr <- c("MLH1", "MSH2", "MSH6", "PMS2"); tg <- c(hrr, mmr)
calg <- c("PTEN", "NKX3-1", "CHD1", "RB1", "TP53", "CDKN1B", "MAP3K7")
txg <- suppressMessages(genes(TxDb.Hsapiens.UCSC.hg19.knownGene)); txg$symbol <- suppressMessages(mapIds(org.Hs.eg.db, txg$gene_id, "SYMBOL", "ENTREZID"))
gr <- txg[txg$symbol %in% c(tg, calg) & seqnames(txg) %in% paste0("chr", 1:22)]; seqlevels(gr) <- sub("chr", "", seqlevels(gr))
genecn <- function(seg) { s <- GRanges(as.character(seg$chrom), IRanges(seg$loc.start, seg$loc.end), id = seg$ID, v = seg$seg.mean)
    ov <- findOverlaps(gr, s); w <- width(pintersect(gr[queryHits(ov)], s[subjectHits(ov)]))
    data.table(gene = gr$symbol[queryHits(ov)], ID = s$id[subjectHits(ov)], v = s$v[subjectHits(ov)], w = w)[, .(cn = sum(v * w) / sum(w)), by = .(gene, ID)] }
## 1. TCGA calibration
tc <- genecn(fread(file.path(CB, "data_cna_hg19.seg")))
gi <- melt(fread(file.path(CB, "data_cna.txt"))[Hugo_Symbol %in% c(tg, calg), -2], id.vars = "Hugo_Symbol", variable.name = "ID", value.name = "gistic")
tc <- merge(tc, gi[, .(gene = Hugo_Symbol, ID = as.character(ID), gistic)], by = c("gene", "ID"))
ts <- seq(-1.5, -0.1, by = 0.01)
yj <- sapply(ts, function(t) mean(tc[gistic == -2, cn] <= t) + mean(tc[gistic == -1, cn] > t) - 1)  # deep vs hemizygous
t0 <- ts[which.max(yj)]
cat(sprintf("TCGA: %d gene-tumour pairs, GISTIC -2 = %d; best threshold %.2f (sens %.2f; spec vs -1 %.2f, vs all others %.3f)\n", nrow(tc), sum(tc$gistic == -2), t0,
    mean(tc[gistic == -2, cn] <= t0), mean(tc[gistic == -1, cn] > t0), mean(tc[gistic != -2, cn] > t0)))
## 2-3. cohorts
co <- list(Stockholm = list(seg = fread(file.path(G, "stockholm_segments.tsv")), map = fread(file.path(RES, "bulk/gs9_stockholm_merged.tsv"))[, .(ID = patient, sample)]),
           CamCaP = list(seg = fread(file.path(G, "camcap_omni_segments.tsv")), map = fread(file.path(RES, "bulk/gs10_camcap_merged.tsv"))[, .(ID = pid, sample)]))
qs <- c(0.05, 0.10); out <- list(); calls <- list()
for (k in names(co)) {
    x <- genecn(co[[k]]$seg[ID %in% co[[k]]$map$ID])
    fr <- unlist(lapply(c("PTEN", "NKX3-1", "CHD1"), function(g) { a <- quantile(tc[gene == g, cn], qs); b <- quantile(x[gene == g, cn], qs); (b / a)[a < -0.2] }))
    f <- median(fr); t1 <- t0 * f
    o <- readRDS(file.path(PB, paste0(k, ".rds"))); cl <- as.data.table(o$clin)
    ez <- t(scale(t(o$expr[intersect(tg, rownames(o$expr)), , drop = FALSE])))
    for (m in c(1, 0.75, 1.25)) {  # threshold_mult as character below
        th <- t1 * m; d <- x[gene %in% tg & cn <= th]
        tum <- merge(co[[k]]$map, cl[, .(sample, bcr_event, bcr_time_m)], by = "sample")
        tum[, act := ID %in% d$ID]
        mr <- merge(d, co[[k]]$map, by = "ID")[gene %in% rownames(ez) & sample %in% colnames(ez)]
        mz <- if (nrow(mr)) mean(ez[cbind(mr$gene, mr$sample)]) else NA
        out[[paste(k, m)]] <- data.table(cohort = k, scale_factor = round(f, 2), threshold_mult = as.character(m), threshold = round(th, 3), tumours = nrow(tum),
            deepdel_tumours = sum(tum$act), deepdel_pct = round(100 * mean(tum$act), 1), genes_called = paste(names(sort(table(d$gene), decreasing = TRUE)), collapse = ","),
            own_mRNA_z_called = round(mz, 2), non_major = sum(!tum$act), nm_BCR_events = sum(tum[act == FALSE, bcr_event] == 1, na.rm = TRUE))
        if (m == 1) {  # stricter rule: CN call confirmed by own-gene mRNA z <= -1 (biallelic loss should silence the gene)
            mr[, z := ez[cbind(gene, sample)]]; tum[, act_conc := ID %in% mr[z <= -1, ID]]
            out[[paste(k, "conc")]] <- data.table(cohort = k, scale_factor = round(f, 2), threshold_mult = "1 + mRNA z<=-1", threshold = round(th, 3),
                tumours = nrow(tum), deepdel_tumours = sum(tum$act_conc), deepdel_pct = round(100 * mean(tum$act_conc), 1),
                genes_called = paste(names(sort(table(mr[z <= -1, gene]), decreasing = TRUE)), collapse = ","), own_mRNA_z_called = round(mean(mr[z <= -1, z]), 2),
                non_major = sum(!tum$act_conc), nm_BCR_events = sum(tum[act_conc == FALSE, bcr_event] == 1, na.rm = TRUE))
            calls[[k]] <- tum[, .(cohort = k, sample, ID, act, act_conc, bcr_event, bcr_time_m)] }
    }
}
tref <- fread(file.path(RES, "actionability/ac1_tcga_alterations.tsv"))[type == "deep_del"]
cat(sprintf("TCGA reference deep-deletion rate in these genes: %.1f%% of tumours\n", 100 * uniqueN(tref$sample) / 489))
res <- rbindlist(out); fwrite(res, file.path(RES, "actionability/ac4_stockholm_camcap_deepdel.tsv"), sep = "\t")
fwrite(rbindlist(calls), file.path(RES, "actionability/ac4_stockholm_camcap_calls.tsv"), sep = "\t")
options(width = 220); print(res)
```
