#!/usr/bin/env Rscript
# Step 7. Training procedure of the 5-gene signature (TCGA-PRAD non-major tumours with GDC STAR TPM, n 385, endpoint PFI, no truncation).
#   Expression: log2(TPM + 1); genes = gene universe (step 6) with sd > 0 and mean TPM > 10 across the training tumours (linear scale).
#   Screen: univariate Cox score test, top 500 genes.
#   Stability selection: 500 subsamples of 50% (stratified by event), the top-500 screen repeated inside each subsample, LASSO-Cox at the
#   full-data lambda.min (10-fold CV); selection frequency per gene. Genes: frequency >= 0.5 (at most 20); if fewer than 5, the 5 most
#   frequent.
#   Weights: ridge Cox (alpha 0, 10-fold CV, lambda.min) on the selected genes, on the log2(TPM + 1) scale (no gene centring or scaling).
#   Score in any cohort = sum(weight x log2 expression).
# IMPORTANT: the subsamples were drawn in parallel (parallel::mclapply, 20 workers) with R's default Mersenne-Twister generator, for which
# mclapply re-seeds every worker from the process ID and time. The original run (2026-11-11) can therefore not be repeated draw for draw:
# all selection frequencies were below 0.5, the 5 most frequent genes were taken, and genes ranked 4-6 lie close together, so a re-run
# can return a different 4th / 5th gene. The signature used in the paper is the one locked on 2026-11-11 before any validation data were
# scored: signature/locked_signature_genes.tsv. All later steps read that file. This script writes its result to
# results/tables/signature_retrained.tsv and never overwrites the locked file.
source("R/00_setup.R")
suppressPackageStartupMessages({ library(survival); library(glmnet); library(parallel) })
set.seed(20261111)
M0 <- readRDS(file.path(PROC, "analysis_data.rds")); D <- M0$D
X <- read_tcga_tpm()
cl <- D$TCGA$clin[nonmajor == TRUE & sample %in% colnames(X)]
gu <- intersect(M0$genes, rownames(X)); A0 <- t(X[gu, cl$sample]); y <- Surv(cl$time, cl$event)
msg("TCGA TPM: %d non-major tumours (%d PFI events), %d genes in the universe", nrow(cl), sum(cl$event), length(gu))
## vectorised Cox score test for every column of Z at beta = 0 (Breslow ties)
score_z <- function(Z, time, event) {
    o <- order(-time); Z <- Z[o, , drop = FALSE]; t <- time[o]; e <- event[o]
    cs1 <- apply(Z, 2, cumsum); cs2 <- apply(Z^2, 2, cumsum); nr <- seq_along(t)
    idx <- ave(nr, t, FUN = max)
    ev <- which(e == 1); k <- idx[ev]
    m1 <- cs1[k, , drop = FALSE] / k; m2 <- cs2[k, , drop = FALSE] / k
    U <- colSums(Z[ev, , drop = FALSE] - m1); I <- colSums(m2 - m1^2)
    U / sqrt(I) }
A0 <- A0[, apply(A0, 2, sd) > 0]
A0 <- A0[, colMeans(2^A0 - 1) > 10]; msg("genes with mean TPM > 10: %d", ncol(A0))
top <- names(sort(abs(score_z(A0, cl$time, cl$event)), decreasing = TRUE))[1:500]
cvf <- cv.glmnet(A0[, top], y, family = "cox", alpha = 1, nfolds = 10); lam <- cvf$lambda.min
sel <- mclapply(1:500, function(b) { i <- unlist(lapply(0:1, function(ev) { w <- which(cl$event == ev); sample(w, floor(length(w) / 2)) }))
    tb <- names(sort(abs(score_z(A0[i, ], cl$time[i], cl$event[i])), decreasing = TRUE))[1:500]
    bb <- coef(glmnet(A0[i, tb], y[i], family = "cox", alpha = 1, lambda = lam))[, 1]; names(bb)[bb != 0] }, mc.cores = NCORES, mc.set.seed = TRUE)
fq <- sort(table(unlist(sel)) / 500, decreasing = TRUE); fq <- data.table(gene = names(fq), freq = as.numeric(fq))
genes <- fq[freq >= 0.5, gene]; if (length(genes) > 20) genes <- fq$gene[1:20]; if (length(genes) < 5) genes <- fq$gene[1:5]
w <- coef(cv.glmnet(A0[, genes, drop = FALSE], y, family = "cox", alpha = 0, nfolds = 10), s = "lambda.min")[, 1]
sig <- merge(data.table(gene = names(w), weight = as.numeric(w)), fq, by = "gene")[order(-freq)]
sig[, tcga_median_log2tpm := apply(A0[, gene, drop = FALSE], 2, median)]
fwrite(sig, file.path(TAB, "signature_retrained.tsv"), sep = "\t"); fwrite(fq[1:30], file.path(TAB, "signature_retrained_top30_frequency.tsv"), sep = "\t")
print(sig, digits = 3); msg("locked signature (used in all later steps): %s", paste(sprintf("%s %+.3f", SIG$gene, SIG$weight), collapse = ", "))
