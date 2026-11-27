#!/usr/bin/env Rscript
# Step 8. Scores of the non-major tumours: locked 5-gene signature, GPS and CCP, each on the same values (no z-scores):
#   TCGA      log2(TPM + 1), GDC STAR (all genes), endpoint PFI
#   DKFZ      log2(TPM + 1) from RPKM (all genes), BCR
#   Stockholm, CamCaP  Illumina HT-12 log2 values as distributed (gene universe of step 6), BCR
# Output: data/proc/scores.tsv (cohort, sample, time, event, Signature, GPS, CCP; follow-up not truncated here).
source("R/00_setup.R")
D <- readRDS(file.path(PROC, "analysis_data.rds"))$D
X <- read_tcga_tpm(); cl <- D$TCGA$clin[nonmajor == TRUE & sample %in% colnames(X)]
msg("TCGA non-major with TPM: %d tumours, %d PFI events; GPS / CCP genes missing: %s", nrow(cl), sum(cl$event),
    paste(setdiff(c(CCP, "BGN", "COL1A1", "SFRP4", "FLNC", "GSN", "TPM2", "GSTM2", "FAM13C", "KLK2", "AZGP1", "TPX2"), rownames(X)), collapse = ","))
out <- list(TCGA = cbind(cl[, .(cohort = "TCGA", sample, time, event)], as.data.table(lapply(scores(X[, cl$sample]), as.vector))))
D$DKFZ$X <- read_dkfz_tpm()[, D$DKFZ$clin$sample]
for (k in VC) { c2 <- D[[k]]$clin[nonmajor == TRUE]; Xk <- D[[k]]$X[, c2$sample]
    stopifnot(all(c(G, "TPX2", "BGN") %in% rownames(Xk)))
    out[[k]] <- cbind(c2[, .(cohort = k, sample, time, event)], as.data.table(lapply(scores(Xk), as.vector)))
    msg("%-9s %d non-major tumours, %d BCR events, CCP genes %d / %d", k, nrow(c2), sum(c2$event), length(intersect(CCP, rownames(Xk))), length(CCP)) }
fwrite(rbindlist(out), file.path(PROC, "scores.tsv"), sep = "\t")
