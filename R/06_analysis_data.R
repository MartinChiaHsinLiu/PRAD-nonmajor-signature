#!/usr/bin/env Rscript
# Step 6. One analysis object: per cohort the expression matrix (gene universe) and clinical table with the non-major flag.
#   TCGA: endpoint PFI; non-major from step 4. Stockholm, CamCaP: BCR; non-major = no deep deletion confirmed by mRNA (step 5, act_conc).
#   DKFZ: BCR (TIME_FROM_SURGERY_TO_BCR_LASTFU, BCR_STATUS), Gleason from the sample table, pT3 from STAGE, PSA pre-operative; one sample
#   per patient; non-major from step 5.
# Gene universe: genes measured in TCGA (PanCanAtlas RSEM), Stockholm, CamCaP, DKFZ, CPC-GENE and MSKCC, minus the 22 NCCN HRR / MMR genes
#   (and MRE11A), minus genes with median log2 RSEM < 3 in TCGA.
# Covariates: Grade Group (1-5), pT3 (pT3/T4 = 1, pT2 = 0), log2(PSA + 1).
# Output: data/proc/analysis_data.rds = list(D = list(<cohort> = list(X, clin)), genes).
source("R/00_setup.R")
PB <- file.path(PROC, "cohorts")
excl <- c(NCCN22, "MRE11A")
std <- function(cl, time, event) cl[, .(sample, time = get(time), event = get(event), gg = grade_group, pT3 = pT3(pT), lpsa = log2(psa + 1))]
vcall <- fread(file.path(PROC, "nonmajor_validation_calls.tsv"))
D <- list()
o <- readRDS(file.path(PB, "TCGA.rds")); cl <- as.data.table(o$clin)
a1 <- fread(file.path(TAB, "nonmajor_tcga_calls.tsv"))[, .(sample = substr(sample, 1, 12), nonmajor)]
c1 <- merge(std(cl, "pfi_time_m", "pfi_event"), a1, by = "sample"); c1 <- merge(c1, cl[, .(sample, bcr_time = bcr_time_m, bcr_ev = bcr_event)], by = "sample")
D$TCGA <- list(X = o$expr[, c1$sample], clin = c1)
for (k in c("Stockholm", "CamCaP")) {
    o <- readRDS(file.path(PB, paste0(k, ".rds"))); cl <- as.data.table(o$clin)
    cc <- merge(std(cl, "bcr_time_m", "bcr_event"), vcall[cohort == k, .(sample, nonmajor = !act_conc)], by = "sample")[!is.na(time) & !is.na(event) & time > 0]
    D[[k]] <- list(X = o$expr[, cc$sample], clin = cc) }
## DKFZ
p <- fread(file.path(CB, "prostate_dkfz_2018", "data_clinical_patient.txt"), skip = 4); s <- fread(file.path(CB, "prostate_dkfz_2018", "data_clinical_sample.txt"), skip = 4)
r <- fread(file.path(CB, "prostate_dkfz_2018", "data_mrna_seq_rpkm.txt")); r <- r[!is.na(Hugo_Symbol) & Hugo_Symbol != ""]
m <- as.matrix(r[, -(1:2)]); m <- log2(m + 1); rownames(m) <- r$Hugo_Symbol; m <- m[order(-rowMeans(m)), ]; m <- m[!duplicated(rownames(m)), ]
gl <- s[, .(sample = SAMPLE_ID, patient = PATIENT_ID, gs = sapply(strsplit(GLEASON_SCORE, "\\+"), function(v) sum(as.integer(v))),
            gp = sapply(strsplit(GLEASON_SCORE, "\\+"), function(v) as.integer(v[1])))]
gl[, gg := fifelse(gs <= 6, 1L, fifelse(gs == 7 & gp == 3, 2L, fifelse(gs == 7, 3L, fifelse(gs == 8, 4L, 5L))))]
cd <- merge(gl, p[, .(patient = PATIENT_ID, time = TIME_FROM_SURGERY_TO_BCR_LASTFU, event = BCR_STATUS, pT3 = pT3(STAGE), lpsa = log2(PREOPERATIVE_PSA + 1))], by = "patient")
cd <- merge(cd, vcall[cohort == "DKFZ", .(sample, nonmajor = !act)], by = "sample")[sample %in% colnames(m) & !is.na(time) & !is.na(event) & time > 0]
cd <- cd[!duplicated(patient)]
D$DKFZ <- list(X = m[, cd$sample], clin = cd[, .(sample, time, event, gg, pT3, lpsa, nonmajor)])
## gene universe
g2 <- readRDS(file.path(PB, "gene_lists_CPCGENE_MSKCC.rds"))
gu <- Reduce(intersect, c(lapply(D, function(d) rownames(d$X)), g2)); gu <- setdiff(gu, excl)
gu <- gu[which(apply(D$TCGA$X[gu, ], 1, median, na.rm = TRUE) >= 3)]
for (k in names(D)) D[[k]]$X <- D[[k]]$X[gu, ]
saveRDS(list(D = D, genes = gu), file.path(PROC, "analysis_data.rds"))
msg("gene universe: %d", length(gu))
print(rbindlist(lapply(names(D), function(k) D[[k]]$clin[, .(cohort = k, tumours = .N, nonmajor = sum(nonmajor), nm_events = sum(event[nonmajor] == 1))])))
