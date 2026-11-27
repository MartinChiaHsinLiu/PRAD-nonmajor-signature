#!/usr/bin/env Rscript
# Step 1. Expression + clinical data of each cohort -> data/proc/cohorts/<cohort>.rds = list(expr = gene x sample, clin = data.table).
#   TCGA-PRAD   expression for the gene universe filter: PanCanAtlas RSEM (cBioPortal prad_tcga_pan_can_atlas_2018), log2(x + 1), primary
#               tumours (the signature itself uses GDC STAR TPM, read in later steps); clinical: Gleason, pT and age from the GDC BCR
#               Biotab files; PFI from the TCGA Clinical Data Resource (cBioPortal PanCanAtlas PFS); pre-operative PSA from cBioPortal
#               prad_tcga_pub.
#   CamCaP      GSE70770 (sub-series GSE70768), Illumina HT-12 v4 (GPL10558) series-matrix values (log2, as distributed), probes -> symbols
#               with illuminaHumanv4.db, highest-mean probe per symbol; all tumour samples of GPL10558 (sample type = tumour).
#   Stockholm   GSE70770 (sub-series GSE70769), same platform and processing; samples titled STKHLM.
#   DKFZ        cBioPortal prostate_dkfz_2018 (clinical read in step 7; expression RPKM -> TPM in later steps).
#   CPC-GENE, MSKCC: only their measured gene symbols are used (gene universe of step 7): ICGC PRAD-CA exp_array (RefSeq -> symbol,
#               org.Hs.eg.db) and cBioPortal prad_mskcc mRNA (Entrez -> symbol). Their outcomes are not used.
# Endpoints: TCGA PFI (training); Stockholm, CamCaP BCR = time to BCR if BCR else total follow-up (months).
source("R/00_setup.R")
suppressPackageStartupMessages({ library(org.Hs.eg.db); library(AnnotationDbi); library(illuminaHumanv4.db); library(GEOquery) })
OUT <- file.path(PROC, "cohorts"); dir.create(OUT, showWarnings = FALSE)
save_cohort <- function(name, expr, clin) {
    clin <- clin[match(colnames(expr), sample)]; stopifnot(identical(clin$sample, colnames(expr)))
    saveRDS(list(expr = expr, clin = clin), file.path(OUT, paste0(name, ".rds")))
    msg("%-10s genes %d, samples %d, BCR known %d", name, nrow(expr), ncol(expr), sum(!is.na(clin$bcr_event))) }

## TCGA-PRAD
x <- fread(file.path(CB, "prad_tcga_pan_can_atlas_2018", "data_mrna_seq_v2_rsem.txt"))
m <- as.matrix(x[, -(1:2)]); m <- log2(pmax(m, 0) + 1); m <- collapse_max_mean(m, x$Hugo_Symbol)
m <- m[, substr(colnames(m), 14, 15) == "01"]; colnames(m) <- substr(colnames(m), 1, 12); m <- m[, !duplicated(colnames(m))]
bio <- function(f) fread(file.path(RAW, "tcga", "gdc_biotab", f), sep = "\t", colClasses = "character", quote = "", na.strings = NA_STR)[-(1:2)]
bt <- bio("nationwidechildrens.org_clinical_patient_prad.txt"); fu <- bio("nationwidechildrens.org_clinical_follow_up_v1.0_prad.txt")
fu_l <- fu[, .(last_fu = max(num(last_contact_days_to), num(death_days_to), na.rm = TRUE),
               bcr_fu = suppressWarnings(min(num(days_to_biochemical_recurrence_first), na.rm = TRUE)),
               bcr_any = any(new_tumor_event_type %in% "Biochemical evidence of disease")), by = bcr_patient_barcode]
cl <- merge(bt[, .(sample = bcr_patient_barcode, age = num(age_at_initial_pathologic_diagnosis), gleason_p = num(gleason_pattern_primary),
                  gleason_s = num(gleason_pattern_secondary), pT = pT_simplify(pathologic_T), bcr_ind = biochemical_recurrence_indicator,
                  bcr_d = num(days_to_biochemical_recurrence_first), last_d = pmax(num(last_contact_days_to), num(death_days_to), na.rm = TRUE))],
            fu_l, by.x = "sample", by.y = "bcr_patient_barcode", all.x = TRUE)
cl[, bcr_event := as.integer(bcr_ind == "YES" | bcr_any %in% TRUE)][is.na(bcr_ind) & !(bcr_any %in% TRUE), bcr_event := NA]
cl[, bcr_days := fifelse(bcr_event == 1, pmin(bcr_d, fifelse(is.finite(bcr_fu), bcr_fu, NA_real_), na.rm = TRUE),
                         pmax(last_d, fifelse(is.finite(last_fu), last_fu, NA_real_), na.rm = TRUE))]
cl[, `:=`(bcr_time_m = bcr_days / 30.44, gleason_sum = gleason_p + gleason_s, grade_group = gg(gleason_p, gleason_s))]
cl[!(bcr_time_m > 0), c("bcr_time_m", "bcr_event") := NA]
pc <- cbio_clin("prad_tcga_pan_can_atlas_2018", "patient")
cl[pc, `:=`(pfi_time_m = i.PFS_MONTHS, pfi_event = as.integer(i.PFS_STATUS == "1:PROGRESSION")), on = c(sample = "PATIENT_ID")]
tp <- cbio_clin("prad_tcga_pub", "patient"); cl[tp, psa := as.numeric(i.PREOPERATIVE_PSA), on = c(sample = "PATIENT_ID")]
cl[, cohort := "TCGA"]
save_cohort("TCGA", m, cl[, .(sample, cohort, age, gleason_sum, grade_group, pT, psa, bcr_time_m, bcr_event, pfi_time_m, pfi_event)])

## GSE70770 HT-12 (CamCaP + Stockholm): series matrix values and sample characteristics
mf <- file.path(RAW, "geo", "GSE70770", "GSE70770-GPL10558_series_matrix.txt.gz")
x <- fread(cmd = sprintf("zcat %s | grep -v '^!'", shQuote(mf)))
hm <- as.matrix(x[, -1]); rownames(hm) <- x$ID_REF
hm <- collapse_max_mean(hm, unname(mapIds(illuminaHumanv4.db, rownames(hm), "SYMBOL", "PROBEID")))
e <- getGEO(filename = mf, getGPL = FALSE)
ph <- as.data.table(pData(e), keep.rownames = "gsm")[, lapply(.SD, as.character)][, platform := annotation(e)]
for (j in names(ph)) set(ph, which(ph[[j]] %in% NA_STR), j, NA)
fwrite(ph, file.path(OUT, "GSE70770_GPL10558_pheno.tsv"), sep = "\t")
bcr <- function(v) fifelse(v == "Y", 1L, fifelse(v == "N", 0L, NA_integer_))
gl <- function(d) { s <- strsplit(d$`tumour gleason:ch1`, "[=+]"); d[, `:=`(gp = num(vapply(s, `[`, "", 2)), gsd = num(vapply(s, `[`, "", 3)))] }
## CamCaP
g <- gl(ph[platform == "GPL10558" & tolower(`sample type:ch1`) %in% c("tumour", "tumor")])
cl <- g[, .(sample = gsm, cohort = "CamCaP", age = num(`age at diag:ch1`), gleason_sum = gp + gsd, grade_group = gg(gp, gsd),
            pT = pT_simplify(sub(" .*", "", `pathology stage:ch1`)), psa = num(`psa at diag:ch1`), bcr_event = bcr(`biochemical relapse (bcr):ch1`),
            t_bcr = num(`time to bcr (months):ch1`), t_fu = num(`total follow up (months):ch1`))]
cl[, bcr_time_m := fifelse(bcr_event == 1, t_bcr, t_fu)][!(bcr_time_m > 0), c("bcr_time_m", "bcr_event") := NA]
save_cohort("CamCaP", hm[, cl$sample], cl[, .(sample, cohort, age, gleason_sum, grade_group, pT, psa, bcr_time_m, bcr_event)])
## Stockholm
g <- gl(ph[platform == "GPL10558" & grepl("STKHLM", title)])
cl <- g[, .(sample = gsm, patient = sub(".*_", "", title), cohort = "Stockholm", gleason_sum = gp + gsd, grade_group = gg(gp, gsd),
            pT = pT_simplify(sub("M.*", "", `pathology stage:ch1`)), psa = num(`psa at diag:ch1`),
            margin = bcr(`positive surgical margins (psm):ch1`), bcr_event = bcr(`biochemical relapse (bcr):ch1`),
            t_bcr = num(`time to bcr (months):ch1`), t_fu = num(`total follow up (months):ch1`))]
cl[, bcr_time_m := fifelse(bcr_event == 1, t_bcr, t_fu)][!(bcr_time_m > 0), c("bcr_time_m", "bcr_event") := NA]
save_cohort("Stockholm", hm[, cl$sample], cl[, .(sample, patient, cohort, gleason_sum, grade_group, pT, psa, margin, bcr_time_m, bcr_event)])

## gene symbols measured in CPC-GENE and MSKCC (gene universe only)
e <- fread(cmd = sprintf("zcat %s | cut -f8 | tail -n +2 | sort -u", shQuote(file.path(RAW, "icgc", "exp_array.PRAD-CA.tsv.gz"))), header = FALSE)
first <- function(v) vapply(v, function(z) if (length(z) == 0) NA_character_ else as.character(z[1]), "", USE.NAMES = FALSE)  # mapIds may return a list
s1 <- first(mapIds(org.Hs.eg.db, sub("\\..*", "", e[[1]]), "SYMBOL", "REFSEQ"))
e <- fread(file.path(CB, "prad_mskcc", "data_mrna_agilent_microarray.txt"), select = 1)
s2 <- first(mapIds(org.Hs.eg.db, as.character(e[[1]]), "SYMBOL", "ENTREZID"))
gl2 <- list(CPCGENE = sort(unique(s1[!is.na(s1) & s1 != ""])), MSKCC = sort(unique(s2[!is.na(s2) & s2 != "" & s2 != "---"])))
saveRDS(gl2, file.path(OUT, "gene_lists_CPCGENE_MSKCC.rds")); msg("CPC-GENE genes %d, MSKCC genes %d", length(gl2$CPCGENE), length(gl2$MSKCC))
