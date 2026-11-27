#!/usr/bin/env Rscript
# Step 18a. Counts for the TCGA-PRAD training-set flow chart, recomputed from the files the analysis used (step 4 classification, step 6
# merge, TPM restriction of step 8). Output: results/tables/flow_counts_tcga.tsv (item, n); drawn by python/flowchart_tcga.py.
source("R/00_setup.R")
cs <- fread(file.path(CB, "prad_tcga_pan_can_atlas_2018", "data_clinical_sample.txt"), skip = 4)
t <- fread(file.path(TAB, "nonmajor_tcga_calls.tsv")); a <- fread(file.path(TAB, "nonmajor_tcga_alterations.tsv"))
t[, HRR := HRR_olaparib | HRR_talazoparib]
nc <- t[NCCN_any == TRUE, sample]
how <- a[sample %in% nc, .(mut = any(grepl("^mut", type)), del = any(type == "deep_del")), by = sample]
nm <- t[NCCN_any == FALSE & agnostic == FALSE, substr(sample, 1, 12)]
cl <- as.data.table(readRDS(file.path(PROC, "cohorts", "TCGA.rds"))$clin)[sample %in% nm]
s <- names(fread(file.path(RAW, "tcga", "xena", "TCGA-PRAD.star_tpm.tsv.gz"), nrows = 1))[-1]
tr <- readRDS(file.path(PROC, "analysis_data.rds"))$D$TCGA$clin[nonmajor == TRUE]
tp <- tr[sample %in% unique(substr(s[grepl("-01A$", s)], 1, 12))]
v <- c(cbio_samples = nrow(cs), cbio_patients = uniqueN(cs$PATIENT_ID), mut_cna = nrow(t), no_mut_cna = nrow(cs) - nrow(t),
       nccn_any = length(nc), hrr = sum(t$HRR), hrr_olaparib = sum(t$HRR_olaparib), hrr_talazoparib = sum(t$HRR_talazoparib), brca = sum(t$BRCA),
       pembro = sum(t$pembro), msi_h = sum(t$MSI_H), mmr = sum(t$MMR_gene), tmb_h = sum(t$TMB_H), hrr_and_pembro = sum(t$HRR & t$pembro),
       by_del_only = how[del & !mut, .N], by_mut_only = how[mut & !del, .N], by_mut_and_del = how[mut & del, .N], by_tmb_only = length(setdiff(nc, how$sample)),
       no_nccn = sum(!t$NCCN_any), agnostic = t[NCCN_any == FALSE, sum(agnostic)], agn_erbb2 = t[NCCN_any == FALSE, sum(ERBB2_amp)],
       agn_fusion = t[NCCN_any == FALSE, sum(NTRK_RET_fusion)], agn_braf = t[NCCN_any == FALSE, sum(BRAF_V600E)],
       nonmajor = length(nm), with_rsem_pfi = nrow(cl[!is.na(pfi_event)]), pfi_events = cl[!is.na(pfi_event), sum(pfi_event)],
       no_01A_tpm = nrow(tr) - nrow(tp), train = nrow(tp), train_events = sum(tp$event))
v["no_rsem"] <- v[["nonmajor"]] - v[["with_rsem_pfi"]]
stopifnot(v[["by_del_only"]] + v[["by_mut_only"]] + v[["by_mut_and_del"]] + v[["by_tmb_only"]] == v[["nccn_any"]])
fwrite(data.table(item = names(v), n = as.integer(v)), file.path(TAB, "flow_counts_tcga.tsv"), sep = "\t"); print(v)
