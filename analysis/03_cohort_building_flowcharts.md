# 03. Cohort objects, the TCGA selection flow-chart, and the NCCN comparison diagram

Corresponds to v12 **Section 1** (flow chart), **Supplementary S2** (NCCN flow chart), and the patient/cohort-count statements in
**S3**.

- `bk1_build_cohorts.R` builds the harmonised per-cohort objects (`expr` = gene x sample matrix, `clin` = outcome + covariates)
  for TCGA-PRAD, Stockholm, CamCaP and DKFZ that every downstream `ml*` script reads.
- `bk5_build_validation.R` builds the *additional* cohorts used elsewhere in v12: MSKCC (inventoried, not in the final 3-cohort
  validation set), **Belfast (GSE116918)** and **Moffitt (GSE54460)**, which are only used later in **S14.5** (`ex5`).
- `bk7_build_stockholm.R` is the Stockholm-specific expression step (same Illumina HT-12 processing as CamCaP in `bk1`).
- `ml0_build_data.R` is "Phase 0": merges every cohort's expression + the `ac1`/`ac3`/`ac4` non-major calls into one object with
  a `nonmajor` flag per tumour (kept for all tumours, not just non-major, so Phase-5 specificity checks (`ml4`, superseded line)
  can compare the two groups), and defines the common gene universe used for the signature search.
- `fc1_tcga_flow_counts.R` recomputes every box of the training-set flow chart directly from the files the analysis actually
  used (so the published figure's numbers are guaranteed consistent with the pipeline, not typed in by hand).
- `fc2_tcga_flowchart.py` draws that flow chart (Section 1 figure).
- `fc3_nccn_flowchart.py` draws the NCCN-guideline-vs-TCGA-rule comparison diagram (Supplementary S2 figure).

**Resulting counts** (from v12 Section 1 / S3, recomputed by `fc1`): TCGA-PRAD non-major training set = **385 patients, 70 PFI
events (65 within the 60-month truncation)**; Validation (Stockholm 78/32, CamCaP 90/14, DKFZ 82/18) = **250 patients, 64 BCR
events** combined.


---

## Source code

### `scripts/bk1_build_cohorts.R`

*94 lines.*


```r
#!/usr/bin/env Rscript
# Build harmonized primary-tumour bulk cohorts: expression (gene symbol x sample, log2 scale) + clinical
# (time_m, event for BCR; TCGA also PFI) + covariates (age, gleason_sum, grade_group, pT, psa).
suppressPackageStartupMessages({ library(data.table); library(org.Hs.eg.db); library(AnnotationDbi) })
R <- "/mnt/raid5/martinliu/PRAD/data/raw"; P <- "/mnt/raid5/martinliu/PRAD/data/proc/bulk"
na <- c("", "NA", "[Not Available]", "[Unknown]", "[Not Applicable]", "[Discrepancy]", "N/A", "UNKNOWN", "unknown")
cb <- function(s, lv) fread(sprintf("%s/cbioportal/%s/data_clinical_%s.txt", R, s, lv), skip = 4, na.strings = na)
gg <- function(p, s) { g <- p + s; fifelse(g <= 6, 1L, fifelse(p == 3 & s == 4, 2L, fifelse(p == 4 & s == 3, 3L, fifelse(g == 8, 4L, fifelse(g >= 9, 5L, NA_integer_))))) }
pT_simplify <- function(x) { x <- toupper(gsub("^P", "", x)); fifelse(grepl("^T[12]", x), "T2", fifelse(grepl("^T3A", x), "T3a", fifelse(grepl("^T3B|^T4", x), "T3b+", fifelse(grepl("^T3", x), "T3a", NA_character_)))) }
collapse_max_mean <- function(m, sym) {  # keep the row with the highest mean per symbol
    ok <- !is.na(sym) & sym != ""; m <- m[ok, , drop = FALSE]; sym <- sym[ok]
    o <- order(-rowMeans(m, na.rm = TRUE)); m <- m[o, , drop = FALSE]; sym <- sym[o]
    k <- !duplicated(sym); m <- m[k, , drop = FALSE]; rownames(m) <- sym[k]; m
}
save_cohort <- function(name, expr, clin) {
    clin <- clin[match(colnames(expr), sample)]; stopifnot(identical(clin$sample, colnames(expr)))
    saveRDS(list(expr = expr, clin = clin), file.path(P, paste0(name, ".rds")))
    message(sprintf("%-10s genes=%d samples=%d | BCR known=%d events=%d | PFI events=%s", name, nrow(expr), ncol(expr),
        sum(!is.na(clin$bcr_event)), sum(clin$bcr_event, na.rm = TRUE), if ("pfi_event" %in% names(clin)) sum(clin$pfi_event, na.rm = TRUE) else "-"))
}

## TCGA-PRAD: PanCanAtlas RSEM (primary tumours) ; BCR from Biotab ; PFI from TCGA-CDR (cBioPortal PanCan PFS)
x <- fread(sprintf("%s/cbioportal/prad_tcga_pan_can_atlas_2018/data_mrna_seq_v2_rsem.txt", R))
m <- as.matrix(x[, -(1:2)]); m <- log2(pmax(m, 0) + 1)
m <- collapse_max_mean(m, x$Hugo_Symbol)
m <- m[, substr(colnames(m), 14, 15) == "01"]; colnames(m) <- substr(colnames(m), 1, 12); m <- m[, !duplicated(colnames(m))]
bt <- fread(sprintf("%s/tcga/clinical/biotab_patient.tsv", R), na.strings = na)
fu <- fread(sprintf("%s/tcga/clinical/biotab_follow_up_v1.0.tsv", R), na.strings = na)
num <- function(v) suppressWarnings(as.numeric(v))
fu_l <- fu[, .(last_fu = max(num(last_contact_days_to), num(death_days_to), na.rm = TRUE),
               bcr_fu = suppressWarnings(min(num(days_to_biochemical_recurrence_first), na.rm = TRUE)),
               bcr_any = any(new_tumor_event_type %in% "Biochemical evidence of disease")), by = bcr_patient_barcode]
cl <- merge(bt[, .(sample = bcr_patient_barcode, age = num(age_at_initial_pathologic_diagnosis), gleason_p = num(gleason_pattern_primary),
                  gleason_s = num(gleason_pattern_secondary), pT = pT_simplify(pathologic_T), bcr_ind = biochemical_recurrence_indicator,
                  bcr_d = num(days_to_biochemical_recurrence_first), last_d = pmax(num(last_contact_days_to), num(death_days_to), na.rm = TRUE))],
            fu_l, by.x = "sample", by.y = "bcr_patient_barcode", all.x = TRUE)
cl[, bcr_event := as.integer(bcr_ind == "YES" | bcr_any %in% TRUE)][is.na(bcr_ind) & !(bcr_any %in% TRUE), bcr_event := NA]
cl[, bcr_days := fifelse(bcr_event == 1, pmin(bcr_d, fifelse(is.finite(bcr_fu), bcr_fu, NA_real_), na.rm = TRUE), pmax(last_d, fifelse(is.finite(last_fu), last_fu, NA_real_), na.rm = TRUE))]
cl[, `:=`(bcr_time_m = bcr_days / 30.44, gleason_sum = gleason_p + gleason_s, grade_group = gg(gleason_p, gleason_s))]
cl[!(bcr_time_m > 0), c("bcr_time_m", "bcr_event") := NA]
pc <- cb("prad_tcga_pan_can_atlas_2018", "patient")
cl[pc, `:=`(pfi_time_m = i.PFS_MONTHS, pfi_event = as.integer(i.PFS_STATUS == "1:PROGRESSION")), on = c(sample = "PATIENT_ID")]
tp <- cb("prad_tcga_pub", "patient"); cl[tp, psa := as.numeric(i.PREOPERATIVE_PSA), on = c(sample = "PATIENT_ID")]
cl[, cohort := "TCGA"]
save_cohort("TCGA", m, cl[, .(sample, cohort, age, gleason_sum, grade_group, pT, psa, bcr_time_m, bcr_event, pfi_time_m, pfi_event)])

## CamCaP GSE70770 HT-12 tumours
library(illuminaHumanv4.db)
x <- fread(cmd = sprintf("zcat %s/geo/GSE70770/matrix/GSE70770-GPL10558_series_matrix.txt.gz | grep -v '^!'", R))
m <- as.matrix(x[, -1]); rownames(m) <- x$ID_REF
sym <- mapIds(illuminaHumanv4.db, rownames(m), "SYMBOL", "PROBEID")
m <- collapse_max_mean(m, unname(sym))
g <- fread(sprintf("%s/geo/pheno/GSE70770_pheno.tsv", R), na.strings = na)[platform == "GPL10558" & tolower(`sample type:ch1`) %in% c("tumour", "tumor")]
gs <- strsplit(g$`tumour gleason:ch1`, "[=+]")
g[, `:=`(gp = num(vapply(gs, `[`, "", 2)), gsd = num(vapply(gs, `[`, "", 3)))]
cl <- g[, .(sample = gsm, cohort = "CamCaP", age = num(`age at diag:ch1`), gleason_sum = gp + gsd, grade_group = gg(gp, gsd),
            pT = pT_simplify(sub(" .*", "", `pathology stage:ch1`)), psa = num(`psa at diag:ch1`),
            bcr_event = fifelse(`biochemical relapse (bcr):ch1` == "Y", 1L, fifelse(`biochemical relapse (bcr):ch1` == "N", 0L, NA_integer_)),
            t_bcr = num(`time to bcr (months):ch1`), t_fu = num(`total follow up (months):ch1`))]
cl[, bcr_time_m := fifelse(bcr_event == 1, t_bcr, t_fu)][!(bcr_time_m > 0), c("bcr_time_m", "bcr_event") := NA]
m <- m[, cl$sample]
save_cohort("CamCaP", m, cl[, .(sample, cohort, age, gleason_sum, grade_group, pT, psa, bcr_time_m, bcr_event)])

## CPC-GENE: ICGC exp_array (HuGene 1.0 ST, RefSeq) ; BCR from cBioPortal prad_cpcg_2017
e <- fread(cmd = sprintf("zcat %s/icgc/merged/exp_array.PRAD-CA.tsv.gz | cut -f1,8,9", R))
w <- dcast(e, gene_id ~ icgc_donor_id, value.var = "normalized_expression_value", fun.aggregate = mean)
m <- as.matrix(w[, -1]); rownames(m) <- w$gene_id
sym <- mapIds(org.Hs.eg.db, sub("\\..*", "", rownames(m)), "SYMBOL", "REFSEQ")
m <- collapse_max_mean(m, unname(sym))
dn <- fread(sprintf("%s/icgc/merged/donor.PRAD-CA.tsv.gz", R))
cp <- cb("prad_cpcg_2017", "patient")[grepl("^CPCG", PATIENT_ID)]; cs <- cb("prad_cpcg_2017", "sample")[grepl("^CPCG", PATIENT_ID)]
cp[, id := sub("-.*", "", PATIENT_ID)]; cs[, id := sub("-.*", "", PATIENT_ID)]
gsx <- strsplit(cs$GLEASON_SCORE, "[+;]"); cs[, `:=`(gp = num(vapply(gsx, `[`, "", 1)), gsd = num(vapply(gsx, `[`, "", 2)))]
cl <- data.table(sample = colnames(m), id = dn$submitted_donor_id[match(colnames(m), dn$icgc_donor_id)])
cl[, id := sprintf("CPCG%04d", as.integer(sub("^CPCG_?", "", id)))]
cl <- merge(cl, cp[, .(id, age = AGE, pT = pT_simplify(PATH_T_STAGE), psa = PSA_MOST_RECENT_RESULTS,
                       bcr_event = as.integer(BIOCHEMICAL_RECURRENCE_INDICATOR == "YES"), bcr_time_m = DAYS_TO_BIOCHEMICAL_RECURRENCE_FIRST / 30.44)], by = "id", all.x = TRUE)
cl <- merge(cl, cs[, .(id, gleason_sum = gp + gsd, grade_group = gg(gp, gsd))], by = "id", all.x = TRUE)
cl[, cohort := "CPCGENE"]
save_cohort("CPCGENE", m, cl[, .(sample, cohort, age, gleason_sum, grade_group, pT, psa, bcr_time_m, bcr_event)])

## PRAD-FR: ICGC exp_seq (Ensembl, DESeq2-normalized) ; relapse from ICGC donor
e <- fread(cmd = sprintf("zcat %s/icgc/merged/exp_seq.PRAD-FR.tsv.gz | cut -f1,8,9", R))
w <- dcast(e, gene_id ~ icgc_donor_id, value.var = "normalized_read_count", fun.aggregate = mean)
m <- log2(as.matrix(w[, -1]) + 1); rownames(m) <- w$gene_id
sym <- mapIds(org.Hs.eg.db, sub("\\..*", "", rownames(m)), "SYMBOL", "ENSEMBL")
m <- collapse_max_mean(m, unname(sym))
d <- fread(sprintf("%s/icgc/merged/donor.PRAD-FR.tsv.gz", R), na.strings = na)
cl <- d[, .(sample = icgc_donor_id, cohort = "PRADFR", age = donor_age_at_diagnosis, gleason_sum = NA_real_, grade_group = NA_integer_,
            pT = NA_character_, psa = NA_real_,  # ICGC stage here is clinical (cT), not pathological
            bcr_event = as.integer(disease_status_last_followup %in% c("relapse", "progression")),
            bcr_time_m = fifelse(disease_status_last_followup %in% c("relapse", "progression") & !is.na(donor_relapse_interval), donor_relapse_interval, donor_interval_of_last_followup) / 30.44)]
save_cohort("PRADFR", m, cl)
```

### `scripts/bk5_build_validation.R`

*66 lines.*


```r
#!/usr/bin/env Rscript
# Additional independent BCR validation cohorts -> data/proc/bulk/<cohort>.rds, list(expr = gene x sample log2, clin).
# MSKCC (cBioPortal prad_mskcc, Affymetrix Human Exon 1.0 ST, log2 gene level; cBioPortal file name says "agilent" but meta says Affymetrix, gene level, Entrez -> symbol): primary tumours only, neoadjuvant-treated
#   (Gleason "Tx_Effects") excluded; BCR = DFS. pT from PATH_T_STAGE.
# Belfast (GSE116918, Almac prostate DSA, biopsies before RT + ADT): sense fully-exonic probesets, highest-mean probeset per gene;
#   BCR (biochemical failure) and metastasis endpoints; clinical T, PSA, biopsy Gleason.
# Moffitt (GSE54460, FFPE RP RNA-seq FPKM): log2(FPKM + 1); BCR time = months to BCR if event else total follow-up.
suppressPackageStartupMessages({ library(data.table); library(GEOquery); library(org.Hs.eg.db); library(AnnotationDbi) })
R <- "/mnt/raid5/martinliu/PRAD/data/raw"; P <- "/mnt/raid5/martinliu/PRAD/data/proc/bulk"
gg_from <- function(p, s, tot) fifelse(tot <= 6, 1L, fifelse(tot == 7 & p == 3, 2L, fifelse(tot == 7 & p == 4, 3L, fifelse(tot == 8, 4L, fifelse(tot >= 9, 5L, NA_integer_)))))
pT_cat <- function(x) { x <- toupper(sub("^P", "", toupper(x))); fifelse(grepl("^T[12]", x), "T2", fifelse(grepl("^T3A", x), "T3a", fifelse(grepl("^T3[BC]|^T4", x), "T3b+", NA_character_))) }
collapse_max <- function(m, g) { keep <- !is.na(g) & g != "" & g != "---"; m <- m[keep, , drop = FALSE]; g <- g[keep]
    o <- order(-rowMeans(m)); m <- m[o, , drop = FALSE]; g <- g[o]; m <- m[!duplicated(g), , drop = FALSE]; rownames(m) <- g[!duplicated(g)]; m }

## MSKCC
d <- file.path(R, "cbioportal/prad_mskcc")
pt <- fread(file.path(d, "data_clinical_patient.txt"), skip = 4); sm <- fread(file.path(d, "data_clinical_sample.txt"), skip = 4)
e <- fread(file.path(d, "data_mrna_agilent_microarray.txt"))
sym <- mapIds(org.Hs.eg.db, as.character(e$Entrez_Gene_Id), "SYMBOL", "ENTREZID")
m <- as.matrix(e[, -1]); m <- collapse_max(m, unname(sym))
s <- sm[match(colnames(m), SAMPLE_ID)][SAMPLE_TYPE == "Primary" & GLEASON_SCORE != "Tx_Effects"]
p <- pt[match(s$PATIENT_ID, PATIENT_ID)]
gs1 <- suppressWarnings(as.integer(s$GLEASON_SCORE_1)); gs2 <- suppressWarnings(as.integer(s$GLEASON_SCORE_2)); tot <- suppressWarnings(as.integer(s$GLEASON_SCORE))
clin <- data.table(sample = s$SAMPLE_ID, cohort = "MSKCC", age = NA_real_, gleason_sum = tot, grade_group = gg_from(gs1, gs2, tot),
    pT = pT_cat(p$PATH_T_STAGE), psa = NA_real_, bcr_time_m = p$DFS_MONTHS, bcr_event = fifelse(p$DFS_STATUS == "1:Recurred", 1L, fifelse(p$DFS_STATUS == "0:DiseaseFree", 0L, NA_integer_)))
saveRDS(list(expr = m[, clin$sample], clin = clin), file.path(P, "MSKCC.rds"))
message("MSKCC: ", nrow(m), " genes x ", nrow(clin), " samples; BCR known ", clin[!is.na(bcr_event), .N], ", events ", clin[, sum(bcr_event, na.rm = TRUE)])

## Belfast GSE116918
es <- getGEO(filename = file.path(R, "geo/GSE116918/matrix/GSE116918_series_matrix.txt.gz"), getGPL = FALSE)
ph <- as.data.table(pData(es), keep.rownames = "gsm"); x <- exprs(es)
ann <- fread(cmd = paste("zcat", file.path(R, "geo/GSE116918/platform/GPL25318_family.soft.gz"), "| sed -n '/^!platform_table_begin/,/^!platform_table_end/p' | sed '1d;$d'"), sep = "\t", quote = "")
ann <- ann[Orientation == "Sense (Fully Exonic)" & `Gene Symbol` != "---"][, sym := sub(" ///.*", "", `Gene Symbol`)]
x <- x[intersect(rownames(x), ann$ID), ]
m <- collapse_max(x, ann$sym[match(rownames(x), ann$ID)])
num <- function(v) suppressWarnings(as.numeric(v))
gl <- num(ph$`gleason grade:ch1`)
clin <- data.table(sample = ph$gsm, cohort = "Belfast", age = num(ph$`patient age (years):ch1`), gleason_sum = gl,
    grade_group = fifelse(gl <= 6, 1L, fifelse(gl == 7, NA_integer_, fifelse(gl == 8, 4L, fifelse(gl >= 9, 5L, NA_integer_)))),
    gleason_cat = factor(fifelse(gl <= 6, "<=6", fifelse(gl == 7, "7", fifelse(gl >= 8, ">=8", NA_character_)))),
    cT = fifelse(ph$`t-stage:ch1` == "Unknown", NA_character_, ph$`t-stage:ch1`), pT = NA_character_, psa = num(ph$`psa (ng/ml):ch1`),
    bcr_time_m = num(ph$`follow-up time (bcr, months):ch1`), bcr_event = as.integer(num(ph$`bcr event (1=yes, 0=no):ch1`)),
    met_time_m = num(ph$`follow-up time (met, months):ch1`), met_event = as.integer(num(ph$`met event (1=yes, 0=no):ch1`)))
saveRDS(list(expr = m[, clin$sample], clin = clin), file.path(P, "Belfast.rds"))
message("Belfast: ", nrow(m), " genes x ", nrow(clin), " samples; BCR events ", clin[, sum(bcr_event, na.rm = TRUE)], "; met events ", clin[, sum(met_event, na.rm = TRUE)])
print(clin[, .N, by = .(gleason_cat, cT)][order(gleason_cat, cT)])

## Moffitt GSE54460
f <- file.path(R, "geo/GSE54460/suppl/GSE54460_FPKM-genes-TopHat2-106samples-12-4-13.txt.gz")
# 14 sample-annotation rows (row 1 = sample ID), a blank row, then "Entrez SYMBOL" header and gene rows
hdr <- fread(f, nrows = 14, header = FALSE, fill = TRUE, colClasses = "character")
ids <- unlist(hdr[1, -(1:2)])
d <- fread(f, skip = 16, header = FALSE)
stopifnot(ncol(d) == length(ids) + 2)
m <- as.matrix(d[, -(1:2)]); colnames(m) <- ids
m <- collapse_max(log2(m + 1), d$V2)
row <- function(lbl) unlist(hdr[V1 == lbl, -(1:2)])
gs <- row("Gleason Score"); bcr <- as.integer(row("BCR")); tbcr <- num(row("Months to BCR")); tfu <- num(row("Months total F/U"))
p1 <- as.integer(substr(gs, 1, 1)); tot <- as.integer(num(row("tgleason")))
clin <- data.table(sample = ids, cohort = "Moffitt", age = num(row("age")), gleason_sum = tot, grade_group = gg_from(p1, NA, tot),
    pT = pT_cat(row("pstage")), psa = num(row("prepsa")), bcr_event = bcr, bcr_time_m = fifelse(bcr == 1L & !is.na(tbcr), tbcr, tfu),
    margin = row("Surg Margins"))
saveRDS(list(expr = m[, clin$sample], clin = clin), file.path(P, "Moffitt.rds"))
message("Moffitt: ", nrow(m), " genes x ", nrow(clin), " samples; BCR events ", clin[, sum(bcr_event, na.rm = TRUE)])
for (co in c("MSKCC", "Moffitt")) { cl <- readRDS(file.path(P, paste0(co, ".rds")))$clin; print(cl[, .(.N, events = sum(bcr_event, na.rm = TRUE)), by = .(grade_group, pT)][order(grade_group, pT)]) }
```

### `scripts/bk7_build_stockholm.R`

*25 lines.*


```r
#!/usr/bin/env Rscript
# Stockholm cohort (Ross-Adams 2015, GSE70770 / GSE70769): 94 RRP tumours on Illumina HT-12 with BCR; matched SNP6 (GSE70770 GPL6801) processed in gs8.
# Same expression processing as CamCaP in bk1 (series-matrix values, illuminaHumanv4 symbols, highest-mean probe per symbol).
suppressPackageStartupMessages({ library(data.table); library(illuminaHumanv4.db) })
R <- "/mnt/raid5/martinliu/PRAD/data/raw"; P <- "/mnt/raid5/martinliu/PRAD/data/proc/bulk"
na <- c("", "NA", "N/A", "UNKNOWN", "unknown"); num <- function(v) suppressWarnings(as.numeric(v))
gg <- function(p, s) { g <- p + s; fifelse(g <= 6, 1L, fifelse(p == 3 & s == 4, 2L, fifelse(p == 4 & s == 3, 3L, fifelse(g == 8, 4L, fifelse(g >= 9, 5L, NA_integer_))))) }
pT_simplify <- function(x) { x <- toupper(gsub("^P", "", x)); fifelse(grepl("^T[12]", x), "T2", fifelse(grepl("^T3A", x), "T3a", fifelse(grepl("^T3B|^T4", x), "T3b+", fifelse(grepl("^T3", x), "T3a", NA_character_)))) }
x <- fread(cmd = sprintf("zcat %s/geo/GSE70770/matrix/GSE70770-GPL10558_series_matrix.txt.gz | grep -v '^!'", R))
m <- as.matrix(x[, -1]); rownames(m) <- x$ID_REF
sym <- unname(mapIds(illuminaHumanv4.db, rownames(m), "SYMBOL", "PROBEID"))
ok <- !is.na(sym); m <- m[ok, ]; sym <- sym[ok]; o <- order(-rowMeans(m, na.rm = TRUE)); m <- m[o, ]; sym <- sym[o]; k <- !duplicated(sym); m <- m[k, ]; rownames(m) <- sym[k]
g <- fread(sprintf("%s/geo/pheno/GSE70770_pheno.tsv", R), na.strings = na)[platform == "GPL10558" & grepl("STKHLM", title)]
gs <- strsplit(g$`tumour gleason:ch1`, "[=+]")
g[, `:=`(gp = num(vapply(gs, `[`, "", 2)), gsd = num(vapply(gs, `[`, "", 3)))]
cl <- g[, .(sample = gsm, patient = sub(".*_", "", title), cohort = "Stockholm", gleason_sum = gp + gsd, grade_group = gg(gp, gsd),
            pT = pT_simplify(sub("M.*", "", `pathology stage:ch1`)), psa = num(`psa at diag:ch1`),
            margin = fifelse(`positive surgical margins (psm):ch1` == "Y", 1L, fifelse(`positive surgical margins (psm):ch1` == "N", 0L, NA_integer_)),
            bcr_event = fifelse(`biochemical relapse (bcr):ch1` == "Y", 1L, fifelse(`biochemical relapse (bcr):ch1` == "N", 0L, NA_integer_)),
            t_bcr = num(`time to bcr (months):ch1`), t_fu = num(`total follow up (months):ch1`))]
cl[, bcr_time_m := fifelse(bcr_event == 1, t_bcr, t_fu)][!(bcr_time_m > 0), c("bcr_time_m", "bcr_event") := NA]
m <- m[, cl$sample]; stopifnot(identical(colnames(m), cl$sample))
saveRDS(list(expr = m, clin = cl[, .(sample, patient, cohort, gleason_sum, grade_group, pT, psa, margin, bcr_time_m, bcr_event)]), file.path(P, "Stockholm.rds"))
message(sprintf("Stockholm: genes=%d samples=%d | BCR known=%d events=%d | GG known %d | pT known %d", nrow(m), ncol(m), sum(!is.na(cl$bcr_event)), sum(cl$bcr_event, na.rm = TRUE), sum(!is.na(cl$grade_group)), sum(!is.na(cl$pT))))
```

### `scripts/fc1_tcga_flow_counts.R`

*30 lines.*


```r
#!/usr/bin/env Rscript
# Flow chart of the TCGA-PRAD non-major-risk training set (user request 2026-11-16): counts at every step, recomputed from the files
# the analysis used (ac1 classification, ml0 merge, ml7 TPM restriction), so the figure (fc2) shows the numbers of the actual pipeline.
# Output: results/actionability/fc1_tcga_flow_counts.tsv (item, n).
suppressPackageStartupMessages({ library(data.table) })
R <- "/mnt/raid5/martinliu/PRAD"; D <- file.path(R, "data/raw/cbioportal/prad_tcga_pan_can_atlas_2018"); AC <- file.path(R, "results/actionability")
cs <- fread(file.path(D, "data_clinical_sample.txt"), skip = 4)
t <- fread(file.path(AC, "ac1_tcga_actionability.tsv")); a <- fread(file.path(AC, "ac1_tcga_alterations.tsv"))
t[, HRR := HRR_olaparib | HRR_talazoparib]
nc <- t[NCCN_any == TRUE, sample]
how <- a[sample %in% nc, .(mut = any(grepl("^mut", type)), del = any(type == "deep_del")), by = sample]
nm <- t[NCCN_any == FALSE & agnostic == FALSE, substr(sample, 1, 12)]
o <- readRDS(file.path(R, "data/proc/bulk/TCGA.rds")); cl <- as.data.table(o$clin)[sample %in% nm]
s <- names(fread(file.path(R, "data/raw/tcga/xena_tpm/TCGA-PRAD.star_tpm.tsv.gz"), nrows = 1))[-1]
tr <- readRDS(file.path(R, "data/proc/ml/ml0_data.rds"))$D$TCGA$clin[nonmajor == TRUE]
tp <- tr[sample %in% unique(substr(s[grepl("-01A$", s)], 1, 12))]
v <- c(cbio_samples = nrow(cs), cbio_patients = uniqueN(cs$PATIENT_ID), mut_cna = nrow(t), no_mut_cna = nrow(cs) - nrow(t),
       nccn_any = length(nc), hrr = sum(t$HRR), hrr_olaparib = sum(t$HRR_olaparib), hrr_talazoparib = sum(t$HRR_talazoparib), brca = sum(t$BRCA),
       pembro = sum(t$pembro), msi_h = sum(t$MSI_H), mmr = sum(t$MMR_gene), tmb_h = sum(t$TMB_H), hrr_and_pembro = sum(t$HRR & t$pembro),
       by_del_only = how[del & !mut, .N], by_mut_only = how[mut & !del, .N], by_mut_and_del = how[mut & del, .N],
       by_tmb_only = length(setdiff(nc, how$sample)),
       no_nccn = sum(!t$NCCN_any), agnostic = t[NCCN_any == FALSE, sum(agnostic)], agn_erbb2 = t[NCCN_any == FALSE, sum(ERBB2_amp)],
       agn_fusion = t[NCCN_any == FALSE, sum(NTRK_RET_fusion)], agn_braf = t[NCCN_any == FALSE, sum(BRAF_V600E)],
       nonmajor = length(nm), with_rsem_pfi = nrow(cl[!is.na(pfi_event)]), pfi_events = cl[!is.na(pfi_event), sum(pfi_event)],
       no_01A_tpm = nrow(tr) - nrow(tp), train = nrow(tp), train_events = sum(tp$event))
v["no_rsem"] <- v[["nonmajor"]] - v[["with_rsem_pfi"]]
stopifnot(v[["train"]] == 385, v[["by_del_only"]] + v[["by_mut_only"]] + v[["by_mut_and_del"]] + v[["by_tmb_only"]] == v[["nccn_any"]])
fwrite(data.table(item = names(v), n = as.integer(v)), file.path(AC, "fc1_tcga_flow_counts.tsv"), sep = "\t")
print(v)
```

### `scripts/fc2_tcga_flowchart.py`

*156 lines.*


```python
#!/usr/bin/env python3
"""Flow chart: how the TCGA-PRAD non-major-risk training set was selected (user request 2026-11-16), with the data source of every
criterion. Counts from fc1 (results/actionability/fc1_tcga_flow_counts.tsv); criteria as in ac1 (classification), ml0 (merge with
expression and PFI) and ml7 (GDC STAR TPM, primary-tumour aliquot 01A).
Drawn as SVG and rendered to PNG with ImageMagick (librsvg).
Output: figures/actionability/fc2_tcga_nonmajor_flowchart.svg / .png."""
import csv, os, subprocess
from xml.sax.saxutils import escape

R = "/mnt/raid5/martinliu/PRAD"
FG = f"{R}/figures/actionability"
os.makedirs(FG, exist_ok=True)
N = {r["item"]: int(r["n"]) for r in csv.DictReader(open(f"{R}/results/actionability/fc1_tcga_flow_counts.tsv"), delimiter="\t")}

# data sources (tag, colour, label, detail)
SRC = [
    ("M", "#2f6f8f", "Somatic mutations", "cBioPortal prad_tcga_pan_can_atlas_2018: data_mutations.txt (PanCanAtlas MC3 WES calls; "
                                         "cBioPortal Hotspot flag; ClinVar CLIN_SIG from the MAF annotation)"),
    ("C", "#8e5ea2", "Copy number", "same study: data_cna.txt (GISTIC2 gene-level calls; -2 = deep deletion, +2 = amplification)"),
    ("Q", "#c07a1f", "MSI / TMB scores", "same study: data_clinical_sample.txt (MSIsensor score, MANTIS score, TMB_NONSYNONYMOUS mut/Mb)"),
    ("F", "#5b8c3a", "Fusions", "same study: data_sv.txt (structural variants; NTRK1/2/3, RET partners)"),
    ("E", "#b03a48", "Expression", "same study: data_mrna_seq_v2_rsem.txt (PanCanAtlas RSEM; defines the merged clinical-expression set)"),
    ("P", "#4a5a6a", "Outcome (PFI)", "same study: data_clinical_patient.txt PFS_MONTHS / PFS_STATUS (= TCGA-CDR progression-free interval, Liu et al. Cell 2018)"),
    ("T", "#1f8a8a", "Training expression", "UCSC Xena GDC hub: TCGA-PRAD.star_tpm.tsv.gz (GDC STAR TPM, GENCODE v36), log2(TPM + 1)"),
    ("G", "#7a7a2a", "Guideline", "NCCN Prostate Cancer v5.2026; gene lists from the FDA labels it follows (olaparib PROfound, "
                                  "talazoparib TALAPRO-2, pembrolizumab MSI-H / dMMR / TMB-H)"),
]
COL = {s[0]: s[1] for s in SRC}
W, FONT = 1500, "Noto Sans, DejaVu Sans, Arial, sans-serif"
out = []


def text(x, y, lines, size=15, weight="normal", fill="#1d2430", anchor="start"):
    for i, ln in enumerate(lines):
        bold = ln.startswith("**")
        ln = ln.strip("*"); ind = (len(ln) - len(ln.lstrip(" "))) * size * 0.45; ln = ln.lstrip(" ")  # SVG drops leading spaces
        out.append(f'<text x="{x + ind:.1f}" y="{y + i * size * 1.38:.1f}" font-family="{FONT}" font-size="{size}" '
                   f'font-weight="{"bold" if bold else weight}" fill="{fill}" text-anchor="{anchor}">{escape(ln)}</text>')


def tags(x, y, ts):
    for i, t in enumerate(ts):
        cx = x + i * 30
        out.append(f'<rect x="{cx}" y="{y}" width="25" height="22" rx="5" fill="{COL[t]}"/>')
        text(cx + 12.5, y + 16, [t], size=13, weight="bold", fill="#fff", anchor="middle")


def box(x, y, w, lines, ts=(), fill="#ffffff", stroke="#5b6573", size=15, sw=1.6):
    h = 24 + len(lines) * size * 1.38 + (6 if ts else 0)
    out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h:.0f}" rx="8" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
    text(x + 16, y + 28, lines, size=size)
    if ts:
        tags(x + w - 12 - 30 * len(ts) + 5, y + 10, ts)
    return h


def arrow(x1, y1, x2, y2):
    out.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="#5b6573" stroke-width="2" marker-end="url(#ah)"/>')


MX, MW, EX, EW = 40, 560, 680, 780  # main column, exclusion column
y = 30
text(MX, y + 18, ["**TCGA-PRAD: selection of the non-major-risk training set"], size=22)
text(MX, y + 46, ["Non-major risk = no biomarker that the NCCN guideline matches to a targeted drug, and no tumour-agnostic FDA target. "
                  "Coloured tags = data source (key below)."], size=14, fill="#4a5568")
y += 80
steps = []  # (y, h) of main boxes, to draw arrows


def main(lines, ts, **k):
    global y
    h = box(MX, y, MW, lines, ts, **k); steps.append((y, h)); return h


def excl(y0, lines, ts, **k):
    return box(EX, y0, EW, lines, ts, fill="#fbf3f3", stroke="#b03a48", **k)


def side_arrow(ym, ye):
    out.append(f'<path d="M{MX + MW // 2} {ym} H{EX - 6}" stroke="#b03a48" stroke-width="2" fill="none" marker-end="url(#ahr)"/>')


# 1
h = main([f"**{N['cbio_samples']} primary tumours ({N['cbio_patients']} patients)",
          "TCGA PanCanAtlas, cBioPortal prad_tcga_pan_can_atlas_2018"], ["M", "C"])
y += h + 34; side_arrow(y - 17, y)
eh = excl(y - 40, [f"**Excluded {N['no_mut_cna']}: no gene-level CNA call",
                   "(classification needs both mutation and CNA data)"], ["C"])
y += max(0, eh - 40) + 10
# 2
h = main([f"**{N['mut_cna']} tumours with WES mutations + GISTIC2 CNA",
          "Each tumour checked against the NCCN biomarker list"], ["M", "C", "G"])
y0 = y; y += h + 40
# NCCN exclusion (big box)
side_arrow(y0 + h + 20, y0 + h + 20)
eh = excl(y0 + h - 10, [
    f"**Excluded {N['nccn_any']}: NCCN biomarker-matched targeted drug (any of):",
    f"**• HRR gene, deleterious: {N['hrr']} tumours  [M, C]",
    f"   olaparib list (PROfound, 14 genes): {N['hrr_olaparib']};  talazoparib list (TALAPRO-2, 12 genes): {N['hrr_talazoparib']}",
    f"   of which BRCA1/2: {N['brca']}",
    "   deleterious = truncating (nonsense, frameshift, splice site, nonstop, start loss),",
    "   or missense / in-frame that is a hotspot or ClinVar pathogenic / likely pathogenic  [M],",
    "   or GISTIC2 deep deletion (-2)  [C]; mono-allelic counts (as in the FDA labels)",
    f"**• Pembrolizumab-eligible: {N['pembro']} tumours",
    f"   MSI-H, MSIsensor > 10 or MANTIS > 0.6: {N['msi_h']}  [Q]",
    f"   dMMR proxy, deleterious MLH1 / MSH2 / MSH6 / PMS2: {N['mmr']}  [M, C]",
    f"   TMB-H, ≥ 10 nonsynonymous mut/Mb: {N['tmb_h']}  [Q]",
    f"   ({N['hrr_and_pembro']} tumours meet both an HRR and a pembrolizumab criterion)",
    f"**How the {N['nccn_any']} were called: deep deletion only {N['by_del_only']}, mutation only {N['by_mut_only']},",
    f"**   both {N['by_mut_and_del']}, TMB-H only {N['by_tmb_only']}",
    "Somatic only (TCGA germline calls are controlled access)."], ["M", "C", "Q", "G"], size=14)
y = max(y, y0 + h - 10 + eh + 24)
# 3
h = main([f"**{N['no_nccn']} tumours with no NCCN biomarker-matched drug"], ["G"])
y0 = y; y += h + 34; side_arrow(y - 17, y)
eh = excl(y - 40, [f"**Excluded {N['agnostic']}: tumour-agnostic FDA target (not in the NCCN prostate guideline)",
                   f"ERBB2 amplification, GISTIC2 +2 (proxy for HER2 IHC 3+): {N['agn_erbb2']}  [C]",
                   f"NTRK1/2/3 or RET fusion: {N['agn_fusion']}  [F];  BRAF V600E: {N['agn_braf']}  [M]"], ["C", "F", "M"], size=14)
y += max(0, eh - 40) + 10
# 4
h = main([f"**{N['nonmajor']} non-major-risk tumours"], [], fill="#eef5fa", stroke="#2f6f8f", sw=2.2)
y += h + 34; side_arrow(y - 17, y)
eh = excl(y - 40, [f"**Excluded {N['no_rsem']}: not in the PanCanAtlas RSEM expression matrix",
                   "(TCGA-KC-A4BO; no merged expression-clinical record)"], ["E"], size=14)
y += max(0, eh - 40) + 10
# 5
h = main([f"**{N['with_rsem_pfi']} with expression and PFI ({N['pfi_events']} events)",
          "Endpoint PFI from TCGA-CDR"], ["E", "P"])
y += h + 34; side_arrow(y - 17, y)
eh = excl(y - 40, [f"**Excluded {N['no_01A_tpm']}: no primary-tumour aliquot 01A in GDC STAR TPM",
                   "(only aliquot 01B available; rule fixed in ml7)"], ["T"], size=14)
y += max(0, eh - 40) + 10
# 6
h = main([f"**Training set: {N['train']} patients, {N['train_events']} PFI events",
          "log2(TPM + 1); 5-gene signature trained and locked here"], ["T", "P"], fill="#e8f3ec", stroke="#2e7d4f", sw=2.4)
y += h
for (ya, ha), (yb, _) in zip(steps, steps[1:]):
    arrow(MX + MW // 2, ya + ha, MX + MW // 2, yb - 4)
# key
y += 40
text(MX, y, ["**Data sources"], size=17); y += 14
for t, c, lab, det in SRC:
    out.append(f'<rect x="{MX}" y="{y}" width="25" height="22" rx="5" fill="{c}"/>')
    text(MX + 12.5, y + 16, [t], size=13, weight="bold", fill="#fff", anchor="middle")
    text(MX + 38, y + 16, [f"**{lab}"], size=14)
    text(MX + 210, y + 16, [det], size=13, fill="#3a4350")
    y += 30
H = y + 20
svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
       '<defs><marker id="ah" markerWidth="10" markerHeight="10" refX="8" refY="5" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#5b6573"/></marker>'
       '<marker id="ahr" markerWidth="10" markerHeight="10" refX="8" refY="5" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#b03a48"/></marker></defs>'
       f'<rect width="{W}" height="{H}" fill="#ffffff"/>' + "".join(out) + "</svg>")
open(f"{FG}/fc2_tcga_nonmajor_flowchart.svg", "w").write(svg)
subprocess.run(["magick", "-density", "144", f"{FG}/fc2_tcga_nonmajor_flowchart.svg", f"{FG}/fc2_tcga_nonmajor_flowchart.png"], check=True)
print(f"{FG}/fc2_tcga_nonmajor_flowchart.png", W, H)
```

### `scripts/fc3_nccn_flowchart.py`

*204 lines.*


```python
#!/usr/bin/env python3
"""NCCN flow chart (user request 2026-11-17): biomarker testing and biomarker-directed therapy in metastatic prostate cancer, side by side
with the criterion used to call each biomarker in TCGA-PRAD (ac1), so the non-major definition can be checked line by line.
Sources (numbers = REFS, the same list is printed in report v6):
  NCCN: patient guide Advanced-Stage Prostate Cancer 2026 (based on NCCN Prostate v5.2026, 2026-01-23; local copy data/raw/nccn/), the
  professional guideline needs a login and was not read; later changes from secondary reports (ASCO Post 2026-05-25; V1.2027, 2026-10-12).
  FDA: approval notices; HRR gene lists from the FDA notice (talazoparib) and the Lynparza label (DailyMed, data/raw/nccn/lynparza_spl.xml).
PTEN count: genomic proxy (GISTIC2 -2 or deleterious mutation, ac1 rules) in the 385 training patients, computed for this figure.
Output: figures/actionability/fc3_nccn_flowchart.svg / .png."""
import os, subprocess
from xml.sax.saxutils import escape

R = "/mnt/raid5/martinliu/PRAD"
FG = f"{R}/figures/actionability"
W, FONT = 1500, "Noto Sans, DejaVu Sans, Arial, sans-serif"
REFS = [  # (short label for the figure, full text, url)
    ("NCCN Patients: Advanced-Stage Prostate Cancer 2026 (= NCCN Prostate v5.2026, 2026-01-23)",
     "NCCN Guidelines for Patients: Advanced-Stage Prostate Cancer, 2026 (based on NCCN Guidelines for Prostate Cancer v5.2026, "
     "2026-01-23). Biomarker testing p. 22; Guide 7 (mHSPC) p. 51; Guide 9 (mCRPC) p. 53",
     "https://www.nccn.org/patients/guidelines/content/pdf/prostate-advanced-patient.pdf"),
    ("NCCN Guidelines: Prostate Cancer (professional; login required, not read)",
     "NCCN Clinical Practice Guidelines in Oncology: Prostate Cancer (professional version; free login required; not read for this report)",
     "https://www.nccn.org/guidelines/guidelines-detail?category=1&id=1459"),
    ("ASCO Post 2026-05-25: 2026 NCCN key updates (secondary)",
     "Barbor M. 2026 NCCN Clinical Practice Guidelines in Oncology: key updates across tumor types. The ASCO Post, 2026-05-25 (secondary report)",
     "https://ascopost.com/issues/may-25-2026/2026-nccn-clinical-practice-guidelines-in-oncology-key-updates-across-tumor-types/"),
    ("NCCN Prostate V1.2027, 2026-10-12 (secondary report, not verified)",
     "Prostate Blog Monthly: NCCN Prostate Cancer V1.2027 (2026-10-12) changes (patient-advocacy blog; secondary, not verified against NCCN)",
     "https://prostateblogmonthly.substack.com/p/transdermal-estradiol-patches-enter"),
    ("FDA 2020-05-19 olaparib, HRR-mutated mCRPC (PROfound); gene list: Lynparza label",
     "FDA approves olaparib for HRR gene-mutated mCRPC, 2020-05-19 (PROfound). 14-gene list from the Lynparza prescribing information, "
     "section 2.1 (DailyMed, version 38, 2025-07-25)",
     "https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=741ff3e3-dc1a-45a6-84e5-2481b27131aa"),
    ("FDA 2023-05-31 olaparib + abiraterone, BRCA-mutated mCRPC (PROpel)",
     "FDA approves olaparib with abiraterone and prednisone (or prednisolone) for BRCA-mutated mCRPC, 2023-05-31 (PROpel)",
     "https://www.fda.gov/drugs/drug-approvals-and-databases/fda-approves-olaparib-abiraterone-and-prednisone-or-prednisolone-brca-mutated-metastatic-castration"),
    ("FDA 2023-08-11 niraparib/abiraterone, BRCA-mutated mCRPC (MAGNITUDE)",
     "FDA approves niraparib and abiraterone acetate plus prednisone for BRCA-mutated mCRPC, 2023-08-11 (MAGNITUDE)",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-approves-niraparib-and-abiraterone-acetate-plus-prednisone-brca-mutated-metastatic-castration"),
    ("FDA 2025-12-12 niraparib/abiraterone, BRCA2-mutated mCSPC (AMPLITUDE)",
     "FDA approves niraparib and abiraterone acetate plus prednisone for BRCA2-mutated metastatic castration-sensitive prostate cancer, "
     "2025-12-12 (AMPLITUDE)",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-approves-niraparib-and-abiraterone-acetate-plus-prednisone-brca2-mutated-metastatic-castration"),
    ("FDA 2020-05-15 rucaparib, BRCA-mutated mCRPC (TRITON2)",
     "FDA grants accelerated approval to rucaparib for BRCA-mutated mCRPC, 2020-05-15 (TRITON2)",
     "https://www.fda.gov/drugs/fda-grants-accelerated-approval-rucaparib-brca-mutated-metastatic-castration-resistant-prostate"),
    ("FDA 2023-06-20 talazoparib + enzalutamide, HRR-mutated mCRPC (TALAPRO-2); 12-gene list",
     "FDA approves talazoparib with enzalutamide for HRR gene-mutated mCRPC, 2023-06-20 (TALAPRO-2); 12-gene list in the notice",
     "https://www.fda.gov/drugs/drug-approvals-and-databases/fda-approves-talazoparib-enzalutamide-hrr-gene-mutated-metastatic-castration-resistant-prostate"),
    ("FDA 2017-05-23 pembrolizumab, MSI-H / dMMR solid tumours",
     "FDA grants accelerated approval to pembrolizumab for first tissue/site-agnostic indication (MSI-H / dMMR), 2017-05-23",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-grants-accelerated-approval-pembrolizumab-first-tissuesite-agnostic-indication"),
    ("FDA 2020-06-16 pembrolizumab, TMB-H (>= 10 mut/Mb) solid tumours",
     "FDA approves pembrolizumab for adults and children with TMB-H solid tumors (TMB >= 10 mut/Mb), 2020-06-16",
     "https://www.fda.gov/drugs/drug-approvals-and-databases/fda-approves-pembrolizumab-adults-and-children-tmb-h-solid-tumors"),
    ("FDA 2022-03 177Lu-PSMA-617, PSMA-positive mCRPC (VISION)",
     "FDA approves Pluvicto for metastatic castration-resistant prostate cancer, 2022-03 (VISION); expanded 2025-03 (PSMAfore)",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-approves-pluvicto-metastatic-castration-resistant-prostate-cancer"),
    ("FDA 2026-07-31 177Lu-PSMA-617 + ARPI, PSMA-positive mHSPC (PSMAddition)",
     "FDA approves lutetium Lu 177 vipivotide tetraxetan with androgen receptor pathway inhibitor therapy (metastatic androgen pathway "
     "modulation-naive or -sensitive prostate cancer), 2026-07-31 (PSMAddition)",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-approves-lutetium-lu-177-vipivotide-tetraxetan-androgen-receptor-pathway-inhibitor-therapy"),
    ("FDA 2026-06-12 capivasertib + abiraterone, PTEN-deficient mHSPC (CAPItello-281)",
     "FDA approves capivasertib with abiraterone and prednisone for PTEN-deficient metastatic androgen pathway modulation-naive or "
     "-sensitive prostate cancer, 2026-06-12 (CAPItello-281); companion test VENTANA PTEN (SP218) IHC",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-approves-capivasertib-abiraterone-and-prednisone-pten-deficient-androgen-pathway-modulation"),
    ("FDA 2018-11-26 larotrectinib, NTRK fusion solid tumours",
     "FDA approves larotrectinib for solid tumors with NTRK gene fusions, 2018-11-26",
     "https://www.fda.gov/drugs/fda-approves-larotrectinib-solid-tumors-ntrk-gene-fusions"),
    ("FDA 2022-09-21 selpercatinib, RET fusion solid tumours",
     "FDA approves selpercatinib for locally advanced or metastatic RET fusion-positive solid tumors, 2022-09-21",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-approves-selpercatinib-locally-advanced-or-metastatic-ret-fusion-positive-solid-tumors"),
    ("FDA 2022-06-22 dabrafenib + trametinib, BRAF V600E solid tumours",
     "FDA grants accelerated approval to dabrafenib in combination with trametinib for unresectable or metastatic solid tumors with BRAF "
     "V600E mutation, 2022-06-22",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-grants-accelerated-approval-dabrafenib-combination-trametinib-unresectable-or-metastatic-solid"),
    ("FDA 2024-04-05 trastuzumab deruxtecan, HER2 IHC 3+ solid tumours",
     "FDA grants accelerated approval to fam-trastuzumab deruxtecan-nxki for unresectable or metastatic HER2-positive (IHC 3+) solid tumors, 2024-04-05",
     "https://www.fda.gov/drugs/resources-information-approved-drugs/fda-grants-accelerated-approval-fam-trastuzumab-deruxtecan-nxki-unresectable-or-metastatic-her2"),
]
ST = {"yes": ("#2e7d4f", "#e8f3ec", "APPLIED"), "no": ("#b03a48", "#fbf3f3", "NOT APPLIED"), "na": ("#6b7380", "#f1f2f4", "NOT GENOMIC")}
out = []


def text(x, y, lines, size=14, weight="normal", fill="#1d2430", anchor="start"):
    for i, ln in enumerate(lines):
        bold = ln.startswith("**")
        ln = ln.strip("*"); ind = (len(ln) - len(ln.lstrip(" "))) * size * 0.45; ln = ln.lstrip(" ")  # SVG drops leading spaces
        out.append(f'<text x="{x + ind:.1f}" y="{y + i * size * 1.38:.1f}" font-family="{FONT}" font-size="{size}" '
                   f'font-weight="{"bold" if bold else weight}" fill="{fill}" text-anchor="{anchor}">{escape(ln)}</text>')


def rect(x, y, w, h, fill, stroke, sw=1.4):
    out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h:.0f}" rx="7" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')


C0, C1, C2 = (40, 300), (360, 640), (1020, 440)  # (x, width): biomarker, NCCN / FDA option, our TCGA criterion
SZ = 13.5
y = 30
text(40, y + 18, ["**NCCN Prostate Cancer: biomarker testing and biomarker-directed therapy, compared with the TCGA-PRAD criteria"], size=21)
text(40, y + 44, ["Criteria were set from NCCN v5.2026 [1] plus the FDA labels it follows; changes after v5.2026 are marked NEW. "
                  "[n] = reference (list at the bottom and in the report)."], size=13.5, fill="#4a5568")
y += 66


def head(t, sub=""):
    global y
    rect(40, y, W - 80, 34, "#2f3b4c", "#2f3b4c")
    text(54, y + 23, [f"**{t}"], size=15, fill="#ffffff")
    if sub:
        text(W - 54, y + 23, [sub], size=12.5, fill="#d6dbe3", anchor="end")
    y += 44


def row(bm, opt, st, crit, new=False):
    global y
    n = max(len(bm), len(opt), len(crit) + 1)
    h = 20 + n * SZ * 1.38
    rect(C0[0], y, C0[1], h, "#ffffff", "#5b6573")
    rect(C1[0], y, C1[1], h, "#fffbea" if new else "#ffffff", "#c9a227" if new else "#5b6573", 1.8 if new else 1.4)
    col, bg, lab = ST[st]
    rect(C2[0], y, C2[1], h, bg, col, 1.8)
    text(C0[0] + 12, y + 22, bm, size=SZ)
    text(C1[0] + 12, y + 22, opt, size=SZ)
    if new:
        out.append(f'<rect x="{C1[0] + C1[1] - 52}" y="{y + 7}" width="44" height="19" rx="4" fill="#c9a227"/>')
        text(C1[0] + C1[1] - 30, y + 21, ["NEW"], size=11.5, weight="bold", fill="#fff", anchor="middle")
    out.append(f'<rect x="{C2[0] + 10}" y="{y + 8}" width="{len(lab) * 8.2 + 14:.0f}" height="20" rx="4" fill="{col}"/>')
    text(C2[0] + 17, y + 22, [lab], size=11.5, weight="bold", fill="#fff")
    text(C2[0] + 12, y + 22 + SZ * 1.38 + 2, crit, size=SZ)
    for x0 in (C0[0] + C0[1], C1[0] + C1[1]):
        out.append(f'<line x1="{x0 + 3}" y1="{y + h / 2:.0f}" x2="{x0 + 17}" y2="{y + h / 2:.0f}" stroke="#5b6573" stroke-width="2" marker-end="url(#ah)"/>')
    y += h + 10


# column titles
for (x, w), t in zip((C0, C1, C2), ("Biomarker", "NCCN / FDA biomarker-directed option [ref]", "TCGA-PRAD criterion (this study)")):
    text(x + 4, y + 14, [f"**{t}"], size=14, fill="#2f3b4c")
y += 26
head("Testing", "all metastatic disease")
row(["**Germline genetic testing", "**Somatic tumour biomarker testing", "(tissue or blood)"],
    ["Germline testing suggested for higher-risk or advanced disease", "or family history [1]",
     "Tumour testing for somatic mutations to guide therapy [1]",
     "V1.2027: multigene tumour testing (DNA repair, MMR, TMB)", "for all metastatic disease [4]"], "yes",
    ["Somatic only: TCGA germline calls are controlled access", "Primary, untreated tumours (drugs are for metastatic disease)",
     "WES mutations (MC3) + GISTIC2 CNA, cBioPortal PanCanAtlas"], new=False)
head("Metastatic castration-sensitive (mCSPC / mHSPC)", "FDA 2026: \"androgen pathway modulation-naive or -sensitive\"")
row(["**BRCA2 mutation"], ["ADT + niraparib/abiraterone + prednisone [8]", "FDA 2025-12-12 (AMPLITUDE); NCCN after v5.2026:",
                            "high volume: useful in certain circumstances;", "low volume: category 2B [3]"], "yes",
    ["BRCA2 is in the BRCA1/2 and both HRR lists", "(deleterious mutation or deep deletion)"], new=True)
row(["**PTEN deficiency", "IHC: VENTANA PTEN (SP218)", "companion test"],
    ["Capivasertib + abiraterone + prednisone [15]", "FDA 2026-06-12 (CAPItello-281)",
     "V1.2027: \"very select patients\" (panel disagreement) [4]"], "no",
    ["PTEN not in the criteria (set from v5.2026)", "Genomic proxy (deep deletion or deleterious mutation):",
     "76 / 385 training patients (18 / 70 PFI events); no IHC in TCGA"], new=True)
row(["**PSMA-PET positive"], ["177Lu-PSMA-617 + ARPI [14]", "FDA 2026-07-31 (PSMAddition); NCCN position not checked"], "na",
    ["Imaging biomarker; no PSMA-PET in TCGA", "(FOLH1 mRNA reported only, not used)"], new=True)
head("Metastatic castration-resistant (mCRPC)", "NCCN v5.2026, patient guide Guide 9 [1]")
row(["**BRCA1/2 mutation", "no prior second hormone therapy"],
    ["Niraparib/abiraterone + prednisone [7]", "Olaparib + abiraterone + prednisone [6]",
     "V1.2027: niraparib/abi no longer listed after prior ARPI [4]"], "yes", ["BRCA1, BRCA2: deleterious mutation or GISTIC2 -2"])
row(["**BRCA1/2 mutation", "prior hormone therapy"], ["Rucaparib [9]", "V1.2027: remains, no longer \"preferred\" [4]"], "yes", ["BRCA1, BRCA2 (as above)"])
row(["**HRR mutation (BRCA or other)", "no prior second hormone therapy"],
    ["Talazoparib + enzalutamide [10]", "FDA list (12): ATM ATR BRCA1 BRCA2 CDK12 CHEK2", "FANCA MLH1 MRE11A NBN PALB2 RAD51C", "V1.2027: no longer listed after prior ARPI [4]"], "yes",
    ["Same 12 genes (MRE11A = MRE11)", "deleterious mutation or GISTIC2 -2"])
row(["**HRR mutation (BRCA or other)", "prior hormone therapy +/- chemo"],
    ["Olaparib [5]", "Label list (14): ATM BRCA1 BRCA2 BARD1 BRIP1 CDK12 CHEK1", "CHEK2 FANCL PALB2 RAD51B RAD51C RAD51D RAD54L"], "yes",
    ["Same 14 genes", "deleterious mutation or GISTIC2 -2"])
row(["**MSI-H / dMMR or TMB-H", "prior hormone therapy +/- chemo"],
    ["Pembrolizumab [11, 12]", "MSI-H / dMMR (2017); TMB >= 10 mut/Mb (2020)"], "yes",
    ["MSIsensor > 10 or MANTIS > 0.6; TMB >= 10 (WES)", "dMMR proxy: deleterious MLH1/MSH2/MSH6/PMS2", "(no MMR IHC in TCGA)"])
row(["**PSMA-PET positive", "prior ARPI"], ["177Lu-PSMA-617 [13]", "(prior ARPI +/- taxane)"], "na", ["Imaging biomarker; not used"])
head("FDA tumour-agnostic approvals", "not in the NCCN prostate guideline; excluded as well (wider definition)")
row(["**NTRK / RET fusion", "**BRAF V600E", "**HER2 IHC 3+"],
    ["Larotrectinib [16]; selpercatinib [17]", "Dabrafenib + trametinib [18]", "Trastuzumab deruxtecan [19]"], "yes",
    ["NTRK1/2/3, RET partners in data_sv.txt", "BRAF p.V600E in data_mutations.txt", "ERBB2 GISTIC2 +2 as proxy for IHC 3+"])
# legend + definition
y += 6
for i, k in enumerate(("yes", "no", "na")):
    col, bg, lab = ST[k]
    x = 40 + i * 330
    out.append(f'<rect x="{x}" y="{y}" width="{len(lab) * 8.2 + 14:.0f}" height="20" rx="4" fill="{col}"/>')
    text(x + 7, y + 14, [lab], size=11.5, weight="bold", fill="#fff")
    text(x + len(lab) * 8.2 + 22, y + 14, [{"yes": "used to exclude in TCGA", "no": "not in the TCGA criteria", "na": "cannot be called from TCGA"}[k]], size=12.5)
out.append(f'<rect x="1030" y="{y}" width="44" height="19" rx="4" fill="#c9a227"/>')
text(1052, y + 14, ["NEW"], size=11.5, weight="bold", fill="#fff", anchor="middle")
text(1082, y + 14, ["added after NCCN v5.2026"], size=12.5)
y += 34
text(40, y, ["Deleterious (TCGA, all genes): truncating (nonsense, frameshift, splice site, nonstop, start loss), or missense / in-frame that is a hotspot",
             "or ClinVar pathogenic / likely pathogenic, or GISTIC2 deep deletion (-2); mono-allelic counts, as in the FDA labels."], size=12.5, fill="#3a4350")
y += 48
text(40, y, ["**References"], size=15); y += 20
for i, (s, _, _) in enumerate(REFS, 1):
    text(40 + (i - 1) % 2 * 720, y + (i - 1) // 2 * 19, [f"[{i}] {s}"], size=11.5, fill="#3a4350")
y += (len(REFS) + 1) // 2 * 19 + 14
H = int(y)
svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
       '<defs><marker id="ah" markerWidth="10" markerHeight="10" refX="8" refY="5" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#5b6573"/></marker></defs>'
       f'<rect width="{W}" height="{H}" fill="#ffffff"/>' + "".join(out) + "</svg>")
if __name__ == "__main__":  # ml15 imports this module only for REFS; render only when run directly
    open(f"{FG}/fc3_nccn_flowchart.svg", "w").write(svg)
    subprocess.run(["magick", "-density", "144", f"{FG}/fc3_nccn_flowchart.svg", f"{FG}/fc3_nccn_flowchart.png"], check=True)
    print(f"{FG}/fc3_nccn_flowchart.png", W, H)
```

### `scripts/ml0_build_data.R`

*51 lines.*


```r
#!/usr/bin/env Rscript
# Phase 0 of the non-major-risk signature study: one harmonised object with expression + outcome + non-major flag per cohort.
#   Discovery: TCGA (PanCanAtlas RSEM log2; endpoint PFI, BCR kept for sensitivity). Non-major = ac1 (NCCN_any FALSE & agnostic FALSE).
#   Validation (BCR): CPCGENE (ac3, WGS mutations), MSKCC 2010 (ac3, aCGH deep deletions), DKFZ early-onset (ac3, WGS mutations;
#   cBioPortal RPKM -> log2(x + 1); ICGC_PCA samples only have RNA), Stockholm and CamCaP (ac4, CN + own-mRNA rule, act_conc).
#   All tumours are kept with a nonmajor flag so the actionable patients can be used in the specificity analysis (Phase 5).
# Gene universe: genes measured in all six cohorts, minus the 22 HRR/MMR genes used in the definition, minus genes not expressed in
#   TCGA (median log2 RSEM < 3). Each cohort's matrix is z-scored per gene within the cohort's non-major tumours at use time (ml1+).
# Covariates: grade group (1-5), pT (T3+ vs T2), PSA (log2).
suppressPackageStartupMessages({ library(data.table) })
PB <- "/mnt/raid5/martinliu/PRAD/data/proc/bulk"; AC <- "/mnt/raid5/martinliu/PRAD/results/actionability"
CB <- "/mnt/raid5/martinliu/PRAD/data/raw/cbioportal/prostate_dkfz_2018"; OUT <- "/mnt/raid5/martinliu/PRAD/data/proc/ml"; dir.create(OUT, showWarnings = FALSE)
excl <- c("BRCA1", "BRCA2", "ATM", "BARD1", "BRIP1", "CDK12", "CHEK1", "CHEK2", "FANCL", "PALB2", "RAD51B", "RAD51C", "RAD51D", "RAD54L",
          "ATR", "FANCA", "MRE11", "MRE11A", "NBN", "MLH1", "MSH2", "MSH6", "PMS2")
pT3 <- function(x) fifelse(is.na(x), NA_integer_, as.integer(grepl("T3|T4", x)))
std <- function(cl, time, event) cl[, .(sample, time = get(time), event = get(event), gg = grade_group, pT3 = pT3(pT), lpsa = log2(psa + 1))]
ac3 <- fread(file.path(AC, "ac3_sample_calls.tsv")); ac4 <- fread(file.path(AC, "ac4_stockholm_camcap_calls.tsv"))
D <- list()
## TCGA
o <- readRDS(file.path(PB, "TCGA.rds")); cl <- as.data.table(o$clin)
a1 <- fread(file.path(AC, "ac1_tcga_actionability.tsv"))[, .(sample = substr(sample, 1, 12), nonmajor = !NCCN_any & !agnostic)]
c1 <- merge(std(cl, "pfi_time_m", "pfi_event"), a1, by = "sample"); c1 <- merge(c1, cl[, .(sample, bcr_time = bcr_time_m, bcr_ev = bcr_event)], by = "sample")
D$TCGA <- list(X = o$expr[, c1$sample], clin = c1)
## array / RNA-seq validation cohorts from bk*
for (k in c("CPCGENE", "MSKCC", "Stockholm", "CamCaP")) {
    o <- readRDS(file.path(PB, paste0(k, ".rds"))); cl <- as.data.table(o$clin)
    a <- if (k %in% c("Stockholm", "CamCaP")) ac4[cohort == k, .(sample, nonmajor = !act_conc)] else ac3[cohort == k, .(sample, nonmajor = !act)]
    cc <- merge(std(cl, "bcr_time_m", "bcr_event"), a, by = "sample")[!is.na(time) & !is.na(event) & time > 0]
    D[[k]] <- list(X = o$expr[, cc$sample], clin = cc)
}
## DKFZ
p <- fread(file.path(CB, "data_clinical_patient.txt"), skip = 4); s <- fread(file.path(CB, "data_clinical_sample.txt"), skip = 4)
r <- fread(file.path(CB, "data_mrna_seq_rpkm.txt")); r <- r[!is.na(Hugo_Symbol) & Hugo_Symbol != ""]
m <- as.matrix(r[, -(1:2)]); m <- log2(m + 1); rownames(m) <- r$Hugo_Symbol
m <- m[order(-rowMeans(m)), ]; m <- m[!duplicated(rownames(m)), ]
gl <- s[, .(sample = SAMPLE_ID, patient = PATIENT_ID, gs = sapply(strsplit(GLEASON_SCORE, "\\+"), function(v) sum(as.integer(v))),
            gp = sapply(strsplit(GLEASON_SCORE, "\\+"), function(v) as.integer(v[1])))]
gl[, gg := fifelse(gs <= 6, 1L, fifelse(gs == 7 & gp == 3, 2L, fifelse(gs == 7, 3L, fifelse(gs == 8, 4L, 5L))))]
cd <- merge(gl, p[, .(patient = PATIENT_ID, time = TIME_FROM_SURGERY_TO_BCR_LASTFU, event = BCR_STATUS, pT3 = pT3(STAGE), lpsa = log2(PREOPERATIVE_PSA + 1))], by = "patient")
cd <- merge(cd, ac3[cohort == "DKFZ", .(sample, nonmajor = !act)], by = "sample")[sample %in% colnames(m) & !is.na(time) & !is.na(event) & time > 0]
cd <- cd[!duplicated(patient)]
D$DKFZ <- list(X = m[, cd$sample], clin = cd[, .(sample, time, event, gg, pT3, lpsa, nonmajor)])
## gene universe
gu <- Reduce(intersect, lapply(D, function(d) rownames(d$X))); gu <- setdiff(gu, excl)
gu <- gu[which(apply(D$TCGA$X[gu, ], 1, median, na.rm = TRUE) >= 3)]
for (k in names(D)) D[[k]]$X <- D[[k]]$X[gu, ]
saveRDS(list(D = D, genes = gu), file.path(OUT, "ml0_data.rds"))
cat(sprintf("gene universe: %d\n", length(gu)))
print(rbindlist(lapply(names(D), function(k) D[[k]]$clin[, .(cohort = k, tumours = .N, nonmajor = sum(nonmajor), nm_events = sum(event[nonmajor] == 1),
    nm_median_fu_m = round(median(time[nonmajor]), 1), gg_avail = sum(!is.na(gg[nonmajor])), pT_avail = sum(!is.na(pT3[nonmajor])), psa_avail = sum(!is.na(lpsa[nonmajor])))])))
```
