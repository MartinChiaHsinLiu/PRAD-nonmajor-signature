# 04. Building and locking the 5-gene signature

Corresponds to v12 **Section 2** ("5 基因 signature 的建立") and **Supplementary S3** ("Signatures" / training procedure), and to
the honesty check in **S14.1** (nested cross-validation, documented in file 11 of this folder together with the other `ex*`
scripts).

## The locked procedure (as implemented in `ml7`, the version whose weights match the report)

1. Gene universe = genes measured in TCGA, Stockholm, CamCaP and DKFZ (the common universe of `ml0`), **excluding the 22
   HRR/MMR genes used in the non-major definition** (so the signature cannot simply re-derive the exclusion rule), restricted to
   genes with **mean TPM > 10** in the 385 TCGA non-major training tumours (7,240 genes pass this filter per v12 S3).
2. Univariate Cox score test against PFI on all remaining genes -> **top 500** by p-value.
3. **Stability selection**: 500 LASSO-Cox fits on 50% random sub-samples (stratified by event) at the full-data `lambda.min`;
   genes kept if selected in >= 50% of the 500 sub-samples (at most 20, at least 5 genes; if fewer than 5 reach 50%, the 5 most
   frequent are taken — this is what happened here).
4. **Ridge Cox** (`alpha = 0`, 10-fold CV `lambda.min`) on the selected genes gives the final weights, fit on the **raw
   log2(TPM + 1) scale (no z-scoring)** — a deliberate 2026-11-11 rule change from the earlier z-score pipeline (`ml2`, kept
   below for the project history) so that the same fixed weights can be applied directly to array log2-intensity cohorts
   without any per-cohort rescaling.
5. The result is **locked before any validation cohort is scored** (`ml7` writes the object *before* Stockholm/CamCaP/DKFZ are
   touched) — the file date is 2026-11-11 (see `README.md`'s "Keep old reports" convention: later reports never retrain this).

## The locked 5 genes and weights (v12 Section 2 table, identical to `signature/locked_signature_genes.tsv` of the public repo)

| Gene | Weight | Selection frequency (of 500) | TCGA median log2(TPM+1) |
|---|---|---|---|
| FEN1 | +0.533 | 0.41 | 4.86 |
| RPS6KA4 | +0.527 | 0.37 | 5.21 |
| PTER | -0.400 | 0.47 | 4.05 |
| GHDC | -0.377 | 0.39 | 5.97 |
| SLC16A9 | -0.314 | 0.41 | 3.63 |

Score = sum(weight x log2(expression + 1)); high/low risk = above/at-or-below each cohort's own median (no fixed cutoff).

## Earlier iterations kept for the project history

- `ml1_nested_cv.R` ("Phase 1a"): the algorithm *comparison* (LASSO-Cox vs elastic-net vs ridge vs RSF vs XGBoost-Cox) by nested
  CV that justified choosing the LASSO-stability-selection + ridge-weights combination used by `ml2`/`ml7`.
- `ml2_final_signature_lock.R` ("Phase 1b+2"): the **first** lock, on **within-cohort z-scored** expression, 5 original
  validation cohorts (CPC-GENE, MSKCC, DKFZ, Stockholm, CamCaP). Superseded by `ml7` once the project moved to raw-scale scoring
  and 3 validation cohorts, but this is the pipeline `ml3`-`ml6` validate (see file 05) and the one the public repo's
  `R/07_train_signature.R` documents as "the training procedure" (same stability-selection logic, same non-reproducible-RNG
  caveat for the parallel LASSO sub-sampling, noted in that script's own header and in the top-level README).
- `ml9_zsig_tpm10.R`: a sensitivity re-run of the z-score pipeline (`ml2`) with the `mean TPM > 10` filter added, kept as an
  alternative definition exercised by `ml8`'s cohort-median-cut comparison; **not** the version used for the reported numbers.


---

## Source code

### `scripts/ml1_nested_cv.R`

*62 lines.*


```r
#!/usr/bin/env Rscript
# Phase 1a: algorithm comparison by nested cross-validation in TCGA non-major tumours (n 395, PFI events 74). Validation cohorts unused.
# Outer: 5-fold x 10 repeats, stratified by event. Inside each training fold only:
#   gene z-scores (training mean / SD, applied to the test fold), univariate Cox score test on all genes -> top 500,
#   then each algorithm fitted on the training fold and scored on the test fold (Harrell C, PFI):
#     LASSO-Cox, elastic-net Cox (alpha 0.5), ridge Cox (alpha 0, no selection; reference) - glmnet, lambda by inner 5-fold CV (lambda.min)
#     RSF (ranger, log-rank split, 1000 trees, min node 10) on top 500
#     XGBoost Cox (depth 2, eta 0.03, subsample 0.8, colsample 0.5; rounds by inner 5-fold CV)
#     gene-pair LASSO: all pairs among top 40 genes, feature = I(gene_a > gene_b) within sample (platform-free), LASSO-Cox
#   Clinical reference: Cox on grade group + pT3 (missing pT imputed to training mode).
# CoxBoost was planned but could not be installed (package install blocked); XGBoost Cox is the boosting arm instead.
suppressPackageStartupMessages({ library(data.table); library(survival); library(glmnet); library(ranger); library(xgboost); library(parallel) })
OUT <- "/mnt/raid5/martinliu/PRAD/results/ml"; dir.create(OUT, showWarnings = FALSE); set.seed(20261110)
d <- readRDS("/mnt/raid5/martinliu/PRAD/data/proc/ml/ml0_data.rds")$D$TCGA
cl <- d$clin[nonmajor == TRUE]; X <- t(d$X[, cl$sample]); y <- Surv(cl$time, cl$event)
cat(sprintf("TCGA non-major: %d tumours, %d PFI events, %d genes\n", nrow(X), sum(cl$event), ncol(X)))
## vectorised Cox score test for every column of Z at beta = 0 (Breslow ties)
score_z <- function(Z, time, event) {
    o <- order(-time); Z <- Z[o, , drop = FALSE]; t <- time[o]; e <- event[o]
    cs1 <- apply(Z, 2, cumsum); cs2 <- apply(Z^2, 2, cumsum); nr <- seq_along(t)
    idx <- ave(nr, t, FUN = max)                          # rows 1..idx = risk set (time >= t) in descending order, ties included
    ev <- which(e == 1); k <- idx[ev]
    m1 <- cs1[k, , drop = FALSE] / k; m2 <- cs2[k, , drop = FALSE] / k
    U <- colSums(Z[ev, , drop = FALSE] - m1); I <- colSums(m2 - m1^2)
    U / sqrt(I) }
cidx <- function(time, event, risk) concordance(Surv(time, event) ~ risk, reverse = TRUE)$concordance
fit_all <- function(tr, te) {
    mu <- colMeans(X[tr, ]); sdv <- apply(X[tr, ], 2, sd); keep <- sdv > 0
    Ztr <- scale(X[tr, keep], mu[keep], sdv[keep]); Zte <- scale(X[te, keep], mu[keep], sdv[keep])
    ytr <- y[tr]; s <- score_z(Ztr, cl$time[tr], cl$event[tr]); top <- names(sort(abs(s), decreasing = TRUE))[1:500]
    A <- Ztr[, top]; B <- Zte[, top]; r <- list(); nsel <- list()
    for (al in c(LASSO = 1, ENet = 0.5, Ridge = 0)) {
        f <- cv.glmnet(A, ytr, family = "cox", alpha = al, nfolds = 5)
        nm <- names(which(c(LASSO = 1, ENet = 0.5, Ridge = 0) == al))
        r[[nm]] <- as.numeric(predict(f, B, s = "lambda.min")); nsel[[nm]] <- sum(coef(f, s = "lambda.min") != 0) }
    rf <- ranger(x = A, y = ytr, num.trees = 1000, splitrule = "logrank", min.node.size = 10, num.threads = 1, seed = 1)
    ch <- predict(rf, B, num.threads = 1)$chf; r$RSF <- rowSums(ch); nsel$RSF <- 500
    dtr <- xgb.DMatrix(A, label = ifelse(cl$event[tr] == 1, cl$time[tr], -cl$time[tr]))
    pr <- list(objective = "survival:cox", eval_metric = "cox-nloglik", max_depth = 2, eta = 0.03, subsample = 0.8, colsample_bytree = 0.5, nthread = 1)
    cvx <- xgb.cv(pr, dtr, nrounds = 600, nfold = 5, early_stopping_rounds = 30, verbose = 0)
    nb <- if (!is.null(cvx$best_iteration)) cvx$best_iteration else which.min(cvx$evaluation_log$test_cox_nloglik_mean)
    bx <- xgb.train(pr, dtr, nrounds = max(nb, 10), verbose = 0); r$XGB <- predict(bx, xgb.DMatrix(B)); nsel$XGB <- 500
    g40 <- top[1:40]; pp <- combn(g40, 2)
    pf <- function(M) { P <- sapply(seq_len(ncol(pp)), function(j) as.integer(M[, pp[1, j]] > M[, pp[2, j]])); colnames(P) <- paste(pp[1, ], pp[2, ], sep = ">"); P }
    Ptr <- pf(X[tr, ]); Pte <- pf(X[te, ]); v <- apply(Ptr, 2, var) > 0
    fp <- cv.glmnet(Ptr[, v], ytr, family = "cox", alpha = 1, nfolds = 5)
    r$GenePair <- as.numeric(predict(fp, Pte[, v], s = "lambda.min")); nsel$GenePair <- sum(coef(fp, s = "lambda.min") != 0)
    ct <- cl[tr]; ce <- cl[te]; mo <- as.integer(names(which.max(table(ct$pT3))))
    ct[is.na(pT3), pT3 := mo]; ce[is.na(pT3), pT3 := mo]
    fc <- coxph(Surv(time, event) ~ factor(pmin(gg, 5)) + pT3, ct); r$Clinical <- predict(fc, ce, type = "lp")
    rbindlist(lapply(names(r), function(k) data.table(model = k, C = cidx(cl$time[te], cl$event[te], r[[k]]), n_features = as.numeric(nsel[[k]]))))
}
folds <- rbindlist(lapply(1:10, function(rep) { f <- integer(nrow(cl))
    for (ev in 0:1) { i <- which(cl$event == ev); f[i] <- sample(rep_len(1:5, length(i))) }
    data.table(rep = rep, fold = 1:5)[, .(te = list(which(f == fold))), by = .(rep, fold)] }))
res <- rbindlist(mclapply(seq_len(nrow(folds)), function(i) { te <- folds$te[[i]]; tr <- setdiff(seq_len(nrow(cl)), te)
    cbind(folds[i, .(rep, fold)], fit_all(tr, te)) }, mc.cores = 20, mc.set.seed = TRUE))
fwrite(res, file.path(OUT, "ml1_nested_cv_folds.tsv"), sep = "\t")
sm <- res[, .(C_mean = mean(C), C_sd_over_repeats = sd(.SD[, mean(C), by = rep]$V1), C_q10 = quantile(C, 0.1), C_q90 = quantile(C, 0.9),
              n_features_median = median(n_features)), by = model][order(-C_mean)]
fwrite(sm, file.path(OUT, "ml1_nested_cv_summary.tsv"), sep = "\t"); print(sm, digits = 3)
```

### `scripts/ml2_final_signature_lock.R`

*37 lines.*


```r
#!/usr/bin/env Rscript
# Phase 1b + Phase 2: final signature on all TCGA non-major tumours and LOCK (before any validation outcome is looked at).
# Pre-specified rules (from Step 7 plan; algorithm chosen in ml1 by nested-CV C-index):
#   gene z-scores within TCGA non-major; univariate Cox score test -> top 500 (as in ml1);
#   stability selection: 500 subsamples of 50% (stratified by event), LASSO-Cox at the full-data lambda.min, selection frequency per gene;
#   signature genes = frequency >= 0.5, at most the 20 most frequent, at least the 5 most frequent;
#   weights = ridge Cox (alpha 0, lambda by 10-fold CV, lambda.min) on the selected genes;
#   risk score in any cohort = sum(weight x gene z), z computed within that cohort's non-major tumours; the score is then
#   standardised within the cohort; high risk = standardised score > 0 (cohort median-centred, i.e. TCGA median rule applied per cohort).
suppressPackageStartupMessages({ library(data.table); library(survival); library(glmnet); library(parallel) })
OUT <- "/mnt/raid5/martinliu/PRAD/results/ml"; set.seed(20261111)
d <- readRDS("/mnt/raid5/martinliu/PRAD/data/proc/ml/ml0_data.rds")$D$TCGA
cl <- d$clin[nonmajor == TRUE]; Z <- scale(t(d$X[, cl$sample])); Z <- Z[, colSums(is.na(Z)) == 0]; y <- Surv(cl$time, cl$event)
src <- readLines("/mnt/raid5/martinliu/PRAD/scripts/ml1_nested_cv.R"); i0 <- grep("^score_z", src)
eval(parse(text = src[i0:(i0 + 8)]))
s <- score_z(Z, cl$time, cl$event); top <- names(sort(abs(s), decreasing = TRUE))[1:500]; A <- Z[, top]
cvf <- cv.glmnet(A, y, family = "cox", alpha = 1, nfolds = 10); lam <- cvf$lambda.min
cat(sprintf("full-data LASSO: lambda.min %.4f, %d genes\n", lam, sum(coef(cvf, s = "lambda.min") != 0)))
## stability selection (the top-500 screen is repeated inside each subsample so the screen is not taken from the full data)
sel <- mclapply(1:500, function(b) { i <- unlist(lapply(0:1, function(ev) { w <- which(cl$event == ev); sample(w, floor(length(w) / 2)) }))
    sb <- score_z(Z[i, ], cl$time[i], cl$event[i]); tb <- names(sort(abs(sb), decreasing = TRUE))[1:500]
    f <- glmnet(Z[i, tb], y[i], family = "cox", alpha = 1, lambda = lam); b <- coef(f)[, 1]; names(b)[b != 0] }, mc.cores = 20, mc.set.seed = TRUE)
fq <- sort(table(unlist(sel)) / 500, decreasing = TRUE); fq <- data.table(gene = names(fq), freq = as.numeric(fq))
genes <- fq[freq >= 0.5, gene]; if (length(genes) > 20) genes <- fq$gene[1:20]; if (length(genes) < 5) genes <- fq$gene[1:5]
rf <- cv.glmnet(Z[, genes, drop = FALSE], y, family = "cox", alpha = 0, nfolds = 10)
w <- coef(rf, s = "lambda.min")[, 1]
uni <- rbindlist(lapply(genes, function(g) { m <- summary(coxph(y ~ Z[, g]))$coefficients; data.table(gene = g, uni_HR = exp(m[1, 1]), uni_p = m[1, 5]) }))
sig <- merge(data.table(gene = names(w), weight = as.numeric(w)), fq, by = "gene")[uni, on = "gene"][order(-freq)]
sc <- as.vector(scale(Z[, genes] %*% w[genes]))
ap <- concordance(y ~ sc, reverse = TRUE)$concordance
lock <- list(locked_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), training = "TCGA non-major (n 395, PFI)", genes = sig,
             rule = "score = sum(weight * z), z within cohort non-major tumours; score standardised within cohort; high risk = score > 0",
             apparent_C_TCGA = ap, ridge_lambda = rf$lambda.min, lasso_lambda = lam)
saveRDS(lock, file.path(OUT, "ml2_LOCKED_signature.rds")); fwrite(sig, file.path(OUT, "ml2_LOCKED_signature_genes.tsv"), sep = "\t")
fwrite(fq[1:min(.N, 100)], file.path(OUT, "ml2_stability_frequency_top100.tsv"), sep = "\t")
cat(sprintf("LOCKED %s: %d genes; apparent TCGA C-index %.3f (optimistic, training data)\n", lock$locked_at, length(genes), ap)); print(sig, digits = 3)
```

### `scripts/ml7_tpm_signature.R`

*64 lines.*


```r
#!/usr/bin/env Rscript
# TPM version of the signature (user request 2026-11-11: no gene z-scores; train on TPM and apply the weights directly).
#   Training: TCGA non-major (n 395, PFI), expression = log2(TPM + 1) from GDC STAR (UCSC Xena gdc hub, gencode v36), primary tumours.
#   Same pre-specified pipeline as ml2 on the raw log2 TPM values: score-test top 500, stability selection (500 x 50% subsamples,
#   LASSO-Cox at full-data lambda.min), genes with freq >= 0.5 (at most 20, at least 5), ridge Cox weights (unstandardised scale).
#   Gene universe = ml0 universe (genes measured in all six cohorts) present in the TPM matrix, then mean TPM > TPM_MIN in TCGA non-major
#   (default 10, user rule; env TPM_MIN=0 reproduces the first, unfiltered run whose outputs carry no suffix).
#   Locked (saved) BEFORE any validation cohort is scored.
#   Validation: raw score = sum(weight x expression) applied directly to each cohort's own values (DKFZ log2(RPKM + 1);
#   CPCGENE, MSKCC, Stockholm, CamCaP log2 microarray intensities), no gene centring or scaling.
#   Reported: HR per raw score unit, HR per SD of the raw score, C-index, high vs low by the TCGA training median (fixed cutoff)
#   and, as a sensitivity, by the cohort median.
suppressPackageStartupMessages({ library(data.table); library(survival); library(glmnet); library(parallel); library(metafor) })
OUT <- "/mnt/raid5/martinliu/PRAD/results/ml"; set.seed(20261111)
M0 <- readRDS("/mnt/raid5/martinliu/PRAD/data/proc/ml/ml0_data.rds"); D <- M0$D
TP <- "/mnt/raid5/martinliu/PRAD/data/raw/tcga/xena_tpm"
## TCGA log2(TPM + 1), gene symbols (duplicated symbols: keep the highest-mean entry), primary tumour per patient
pm <- fread(file.path(TP, "gencode.v36.annotation.gtf.gene.probemap"))
tp <- fread(file.path(TP, "TCGA-PRAD.star_tpm.tsv.gz")); X <- as.matrix(tp[, -1]); rownames(X) <- pm$gene[match(tp$Ensembl_ID, pm$id)]
X <- X[!is.na(rownames(X)), grepl("-01A$", colnames(X))]; X <- X[order(-rowMeans(X)), ]; X <- X[!duplicated(rownames(X)), ]
colnames(X) <- substr(colnames(X), 1, 12); X <- X[, !duplicated(colnames(X))]
cl <- D$TCGA$clin[nonmajor == TRUE & sample %in% colnames(X)]
gu <- intersect(M0$genes, rownames(X)); A0 <- t(X[gu, cl$sample]); y <- Surv(cl$time, cl$event)
cat(sprintf("TCGA TPM: %d non-major tumours with TPM (%d events), %d genes in universe\n", nrow(cl), sum(cl$event), length(gu)))
src <- readLines("/mnt/raid5/martinliu/PRAD/scripts/ml1_nested_cv.R"); i0 <- grep("^score_z", src); eval(parse(text = src[i0:(i0 + 8)]))
A0 <- A0[, apply(A0, 2, sd) > 0]
## expression filter before ML (user rule 2026-11-11): mean TPM > 10 across the TCGA non-major training tumours (linear TPM scale)
TPM_MIN <- as.numeric(Sys.getenv("TPM_MIN", "10")); TAG <- if (TPM_MIN > 0) sprintf("_tpm%g", TPM_MIN) else ""
A0 <- A0[, colMeans(2^A0 - 1) > TPM_MIN]; cat(sprintf("genes with mean TPM > %g: %d\n", TPM_MIN, ncol(A0)))
top <- names(sort(abs(score_z(A0, cl$time, cl$event)), decreasing = TRUE))[1:500]
cvf <- cv.glmnet(A0[, top], y, family = "cox", alpha = 1, nfolds = 10); lam <- cvf$lambda.min
sel <- mclapply(1:500, function(b) { i <- unlist(lapply(0:1, function(ev) { w <- which(cl$event == ev); sample(w, floor(length(w) / 2)) }))
    tb <- names(sort(abs(score_z(A0[i, ], cl$time[i], cl$event[i])), decreasing = TRUE))[1:500]
    bb <- coef(glmnet(A0[i, tb], y[i], family = "cox", alpha = 1, lambda = lam))[, 1]; names(bb)[bb != 0] }, mc.cores = 20, mc.set.seed = TRUE)
fq <- sort(table(unlist(sel)) / 500, decreasing = TRUE); fq <- data.table(gene = names(fq), freq = as.numeric(fq))
genes <- fq[freq >= 0.5, gene]; if (length(genes) > 20) genes <- fq$gene[1:20]; if (length(genes) < 5) genes <- fq$gene[1:5]
w <- coef(cv.glmnet(A0[, genes, drop = FALSE], y, family = "cox", alpha = 0, nfolds = 10), s = "lambda.min")[, 1]
sc_tr <- as.vector(A0[, genes, drop = FALSE] %*% w[genes]); cut_tr <- median(sc_tr)
sig <- merge(data.table(gene = names(w), weight = as.numeric(w)), fq, by = "gene")[order(-freq)]
sig[, tcga_median_log2tpm := apply(A0[, gene, drop = FALSE], 2, median)]
lock <- list(locked_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), training = "TCGA non-major, log2(TPM+1), PFI", genes = sig,
             rule = "raw score = sum(weight * log2 expression); high risk = raw score > TCGA training median", tcga_median_cut = cut_tr,
             apparent_C_TCGA = concordance(y ~ sc_tr, reverse = TRUE)$concordance)
saveRDS(lock, file.path(OUT, paste0("ml7_LOCKED_tpm_signature", TAG, ".rds"))); fwrite(sig, file.path(OUT, paste0("ml7_LOCKED_tpm_signature_genes", TAG, ".tsv")), sep = "\t")
cat(sprintf("LOCKED %s: %d genes, TCGA median cut %.3f, apparent C %.3f\n", lock$locked_at, length(genes), cut_tr, lock$apparent_C_TCGA)); print(sig, digits = 3)
## validation (after lock)
vc <- c("CPCGENE", "MSKCC", "Stockholm", "CamCaP", "DKFZ")
res <- rbindlist(lapply(vc, function(k) { c2 <- D[[k]]$clin[nonmajor == TRUE]; Xv <- D[[k]]$X[genes, c2$sample, drop = FALSE]
    s <- as.vector(colSums(Xv * w[genes])); yy <- Surv(c2$time, c2$event)
    a <- summary(coxph(yy ~ s))$coefficients; b <- summary(coxph(yy ~ I(s / sd(s))))$coefficients
    hi <- as.integer(s > cut_tr); h1 <- if (length(unique(hi)) > 1) summary(coxph(yy ~ hi))$coefficients else matrix(NA, 1, 5)
    hm <- as.integer(s > median(s)); h2 <- summary(coxph(yy ~ hm))$coefficients
    data.table(cohort = k, n = nrow(c2), events = sum(c2$event), score_median = median(s), HR_per_unit = exp(a[1, 1]), p = a[1, 5],
               logHR_SD = b[1, 1], se_SD = b[1, 3], HR_per_SD = exp(b[1, 1]), C = concordance(yy ~ s, reverse = TRUE)$concordance,
               C_se = sqrt(concordance(yy ~ s, reverse = TRUE)$var),
               pct_high_TCGAcut = mean(hi), HR_hi_TCGAcut = exp(h1[1, 1]), p_hi_TCGAcut = h1[1, 5], HR_hi_cohortmed = exp(h2[1, 1]), p_hi_cohortmed = h2[1, 5],
               gene_medians = paste(sprintf("%s %.1f", genes, apply(Xv, 1, median)), collapse = "; ")) }))
fwrite(res, file.path(OUT, paste0("ml7_tpm_validation_per_cohort", TAG, ".tsv")), sep = "\t")
m <- rma(yi = res$logHR_SD, sei = res$se_SD, method = "REML"); wc <- 1 / res$C_se^2
pool <- data.table(n = sum(res$n), events = sum(res$events), HR_per_SD = exp(m$b[1]), lo = exp(m$ci.lb), hi = exp(m$ci.ub), p = m$pval, I2 = m$I2,
                   C_pooled = sum(wc * res$C) / sum(wc), C_se = sqrt(1 / sum(wc)))
fwrite(pool, file.path(OUT, paste0("ml7_tpm_validation_pooled", TAG, ".tsv")), sep = "\t")
options(width = 250); print(res[, -"gene_medians"], digits = 3); print(res[, .(cohort, gene_medians)]); print(pool, digits = 3)
```

### `scripts/ml9_zsig_tpm10.R`

*59 lines.*


```r
#!/usr/bin/env Rscript
# z-version signature redone with the user's expression filter (2026-11-11): before any ML, keep only genes with mean TPM > 10 in the
# TCGA non-major training tumours (GDC STAR TPM, as in ml7). Everything else is the ml2 pipeline unchanged: TCGA PanCanAtlas RSEM log2,
# gene z within TCGA non-major (n 395, PFI), score-test top 500, stability selection (500 x 50%, LASSO-Cox at full-data lambda.min),
# freq >= 0.5 (at most 20, at least 5), ridge Cox weights. Locked before validation.
# Validation as ml3 (gene z within each cohort's non-major tumours, score standardised within cohort) with high vs low split at each
# cohort's own median (user rule), next to GPS, CAF12 and CCP computed the same way.
suppressPackageStartupMessages({ library(data.table); library(survival); library(glmnet); library(parallel); library(metafor) })
OUT <- "/mnt/raid5/martinliu/PRAD/results/ml"; set.seed(20261111)
M0 <- readRDS("/mnt/raid5/martinliu/PRAD/data/proc/ml/ml0_data.rds"); D <- M0$D
## mean TPM > 10 gene list
TP <- "/mnt/raid5/martinliu/PRAD/data/raw/tcga/xena_tpm"; pm <- fread(file.path(TP, "gencode.v36.annotation.gtf.gene.probemap"))
tp <- fread(file.path(TP, "TCGA-PRAD.star_tpm.tsv.gz")); X <- as.matrix(tp[, -1]); rownames(X) <- pm$gene[match(tp$Ensembl_ID, pm$id)]
X <- X[!is.na(rownames(X)), grepl("-01A$", colnames(X))]; X <- X[order(-rowMeans(X)), ]; X <- X[!duplicated(rownames(X)), ]
colnames(X) <- substr(colnames(X), 1, 12); X <- X[, !duplicated(colnames(X))]
nm_tpm <- intersect(D$TCGA$clin[nonmajor == TRUE, sample], colnames(X))
g10 <- intersect(M0$genes, rownames(X)); g10 <- g10[rowMeans(2^X[g10, nm_tpm] - 1) > 10]
fwrite(data.table(gene = g10), file.path(OUT, "ml9_genes_meanTPM10.tsv"))
## training (ml2 pipeline on the filtered universe)
cl <- D$TCGA$clin[nonmajor == TRUE]; Z <- scale(t(D$TCGA$X[g10, cl$sample])); Z <- Z[, colSums(is.na(Z)) == 0]; y <- Surv(cl$time, cl$event)
cat(sprintf("TCGA non-major %d (%d events); genes with mean TPM > 10: %d\n", nrow(cl), sum(cl$event), ncol(Z)))
src <- readLines("/mnt/raid5/martinliu/PRAD/scripts/ml1_nested_cv.R"); i0 <- grep("^score_z", src); eval(parse(text = src[i0:(i0 + 8)]))
top <- names(sort(abs(score_z(Z, cl$time, cl$event)), decreasing = TRUE))[1:500]
lam <- cv.glmnet(Z[, top], y, family = "cox", alpha = 1, nfolds = 10)$lambda.min
sel <- mclapply(1:500, function(b) { i <- unlist(lapply(0:1, function(ev) { w <- which(cl$event == ev); sample(w, floor(length(w) / 2)) }))
    tb <- names(sort(abs(score_z(Z[i, ], cl$time[i], cl$event[i])), decreasing = TRUE))[1:500]
    bb <- coef(glmnet(Z[i, tb], y[i], family = "cox", alpha = 1, lambda = lam))[, 1]; names(bb)[bb != 0] }, mc.cores = 20, mc.set.seed = TRUE)
fq <- sort(table(unlist(sel)) / 500, decreasing = TRUE); fq <- data.table(gene = names(fq), freq = as.numeric(fq))
genes <- fq[freq >= 0.5, gene]; if (length(genes) > 20) genes <- fq$gene[1:20]; if (length(genes) < 5) genes <- fq$gene[1:5]
w <- coef(cv.glmnet(Z[, genes, drop = FALSE], y, family = "cox", alpha = 0, nfolds = 10), s = "lambda.min")[, 1][genes]
sig <- merge(data.table(gene = names(w), weight = as.numeric(w)), fq, by = "gene")[order(-freq)]
sc <- as.vector(scale(Z[, genes] %*% w))
lock <- list(locked_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), training = "TCGA non-major (n 395, PFI), RSEM z, genes mean TPM > 10",
             genes = sig, rule = "score = sum(weight * z), z within cohort non-major; high risk = score > cohort median",
             apparent_C_TCGA = concordance(y ~ sc, reverse = TRUE)$concordance)
saveRDS(lock, file.path(OUT, "ml9_LOCKED_zsig_tpm10.rds")); fwrite(sig, file.path(OUT, "ml9_LOCKED_zsig_tpm10_genes.tsv"), sep = "\t")
fwrite(fq[1:min(.N, 100)], file.path(OUT, "ml9_stability_frequency_top100.tsv"), sep = "\t")
cat(sprintf("LOCKED %s: %d genes, apparent TCGA C %.3f\n", lock$locked_at, length(genes), lock$apparent_C_TCGA)); print(sig, digits = 3)
## validation (after lock)
src3 <- readLines("/mnt/raid5/martinliu/PRAD/scripts/ml3_validation.R")
eval(parse(text = src3[grep("^ccp <-", src3):(grep("^scores <-", src3) + 1)][!grepl("^(tz|wd) <-|^dec <-", src3[grep("^ccp <-", src3):(grep("^scores <-", src3) + 1)])]))
w_old <- setNames(readRDS(file.path(OUT, "ml2_LOCKED_signature.rds"))$genes$weight, readRDS(file.path(OUT, "ml2_LOCKED_signature.rds"))$genes$gene)
sc_all <- function(Z) list(Sig_TPM10 = colSums(Z[names(w), ] * w), Sig_locked = colSums(Z[names(w_old), ] * w_old), GPS = gps(Z), CAF12 = zm(Z, caf), CCP = zm(Z, ccp))
vc <- c("CPCGENE", "MSKCC", "Stockholm", "CamCaP", "DKFZ")
per <- rbindlist(lapply(vc, function(k) { x <- zc(k); S <- sc_all(x$Z); yy <- Surv(x$cl$time, x$cl$event)
    rbindlist(lapply(names(S), function(nm) { s <- as.vector(scale(S[[nm]])); hi <- as.integer(s > median(s))
        a <- summary(coxph(yy ~ s))$coefficients; b <- summary(coxph(yy ~ hi))$coefficients; cc <- concordance(yy ~ s, reverse = TRUE)
        data.table(cohort = k, score = nm, n = nrow(x$cl), events = sum(x$cl$event), logHR = a[1, 1], se = a[1, 3], p = a[1, 5],
                   lhl = b[1, 1], sehl = b[1, 3], p_hl = b[1, 5], C = cc$concordance, C_se = sqrt(cc$var)) })) }))
pool <- rbindlist(lapply(unique(per$score), function(nm) { x <- per[score == nm]; m1 <- rma(yi = x$logHR, sei = x$se, method = "REML")
    m2 <- rma(yi = x$lhl, sei = x$sehl, method = "REML"); wc <- 1 / x$C_se^2
    data.table(score = nm, HR_SD = exp(m1$b[1]), lo = exp(m1$ci.lb), hi = exp(m1$ci.ub), p = m1$pval, I2 = m1$I2,
               HR_hilo = exp(m2$b[1]), hl_lo = exp(m2$ci.lb), hl_hi = exp(m2$ci.ub), p_hl = m2$pval, I2_hl = m2$I2, n_sig_hl = sum(x$p_hl < 0.05),
               C = sum(wc * x$C) / sum(wc), C_se = sqrt(1 / sum(wc))) }))[order(-C)]
fwrite(per, file.path(OUT, "ml9_validation_per_cohort.tsv"), sep = "\t"); fwrite(pool, file.path(OUT, "ml9_validation_pooled.tsv"), sep = "\t")
options(width = 220)
print(dcast(per[, .(score, cohort, v = sprintf("%.2f/%.2f(%.2g)/%.3f", exp(logHR), exp(lhl), p_hl, C))], cohort ~ score, value.var = "v"))
print(pool, digits = 3)
```
