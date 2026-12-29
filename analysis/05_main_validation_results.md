# 05. Main results: training-cohort and validation-cohort performance vs GPS and CCP

Corresponds to v12 **Sections 3-4** ("Training cohort" / "Validation cohorts: comparison with other methods"), **Supplementary
S1** (signature applied to all TCGA-PRAD), **S4** (training-set detail table) and **S5** (validation detail + pooled table),
and the statistical conventions in **S3** ("統計").

## Score definitions used throughout (v12 S3, "表現量資料" / "Signatures" — all three scores on *identical* input values, no z-scoring)

- RNA-seq: log2(TPM + 1). TCGA = GDC STAR TPM (UCSC Xena). DKFZ = cBioPortal RPKM converted per-sample to TPM
  (`TPM = RPKM / sum(RPKM) x 1e6`).
- Microarray (Stockholm, CamCaP; Illumina HT-12): the originally published log2 values, probes collapsed to gene symbols only.
- **5-gene signature**: the `ml7` lock (Section 04 of this folder).
- **GPS** (Oncotype DX Genomic Prostate Score; Klein et al., *Eur Urol* 2014): published module weights; SRD5A2 is absent from
  the shared gene universe, so the androgen module is computed without it.
- **CCP** (Prolaris; Cuzick et al., *Lancet Oncol* 2011): unweighted mean of the 28/31 published cell-cycle genes present.
- Decipher is *not* compared (model and weights, a random forest, were never published).

## Statistics (v12 S3)

High/low = each cohort's own median split. Cox models use the risk **group** (not the continuous score) as the covariate;
Harrell's C-index is computed on the continuous score. Adjustment covariates: Grade Group (1-5 as a factor, GG >= 5 pooled) +
pT3 (pT3/T4 vs pT2); CamCaP has pT recorded for only 1/90 patients, so CamCaP models adjust for GG only. Follow-up is truncated
at 60 months everywhere (events after 60 months are censored at 60 months) from report v3 onward. Validation pooling: random-
effects (REML) meta-analysis of the group log-HR, plus a cohort-stratified Cox model and a cohort-stratified log-rank test;
C-indices are pooled by inverse-variance weighting; the C-index difference between two scores uses 1,000 per-cohort paired
bootstrap resamples.

## Scripts, in the order they were run across report versions

- `ml3_validation.R` / `ml4_specificity.R` / `ml5_size_sensitivity.R` / `ml6_signature_comparison.R`: the first validation round
  on the `ml2` z-score lock and 5 cohorts (IPCW time-dependent AUC, specificity vs the actionable/major tumours, signature-size
  sensitivity, head-to-head C-index vs CCP/GPS/CAF12/Decipher-genes). Superseded for the final numbers but documents robustness
  checks (specificity, size choice) that belong in the paper's Methods/robustness discussion.
- `ml8_cohort_median_cut.R`: introduces the "median of *that* cohort, not a fixed cutoff" rule used from here on.
- `ml10_rawscale_main.R`: the switch to **raw-scale, no z-score** scoring (user rule, 2026-11-12) — the scoring convention used
  in every later report.
- `ml11_tcga_tpm_performance.R`: training-set (TCGA) performance on the `ml7` lock, same metrics as `ml10`.
- `ml12_km_logrank.R`: Kaplan-Meier curves + log-rank tests at each cohort's median, for the signature, GPS and CCP.
- `ml13_build_report.py`: first self-contained HTML report (v1) assembling `ml10`-`ml12`.
- `ml14_binary_cox_v2.R`: **report v2** — restricts validation to Stockholm/CamCaP/DKFZ (user decision) and switches every Cox
  model from the continuous score to the high/low **group** as X; this is the script (re-run with `TRUNC_M=60`) that produces
  the Kaplan-Meier figures cited directly in v12 (S15: "KM（signature、GPS、CCP）scripts/ml14_binary_cox_v2.R（TRUNC_M=60）").
- `ml15_build_report_v2.py`: report builder for v2-v6 (adds 60-month truncation, then the PSA section, then the cell-origin
  section — see files 06-07 of this folder — behind `TRUNC_M` / `V4` / `V5` / `V6` environment switches).
- `ml21_main_results.R`: **report v8** consolidation — recomputes every main-result statistic (signature, GPS, CCP **and each of
  the 5 genes individually**) for TCGA/Stockholm/CamCaP/DKFZ with full forest-plot coefficients, and **Supplementary S1** (signature
  applied to all TCGA-PRAD tumours, non-major + major). This is the script v12 cites as the source of its main-result numbers
  (S15: "主要結果 scripts/ml21_main_results.R（統計、各基因 KM、forest plot、S1）").
- `ml22_build_report_v8.py`: report builder for v8 (first version with "main results first, details in supplementary" layout,
  used unchanged through v12).

## Key numbers reproduced here (v12 Sections 3-4, S4-S5)

| Cohort | Score | n/events | HR high vs low (95% CI) | log-rank p | Adjusted HR | C-index |
|---|---|---|---|---|---|---|
| TCGA (training) | 5-gene | 385/65 | 4.28 (2.37-7.74) | 1.5e-7 | 2.84, p 0.001 | 0.780 |
| TCGA (training) | GPS | 385/65 | 1.79 (1.08-2.96) | 0.022 | 0.86, p 0.582 | 0.637 |
| TCGA (training) | CCP | 385/65 | 2.20 (1.31-3.70) | 0.002 | 1.19, p 0.541 | 0.634 |
| Validation pooled (REML) | 5-gene | 250/64 | 2.45 (1.46-4.11) | 4.7e-4 (stratified) | 1.84, p 0.036 | 0.667 |
| Validation pooled (REML) | GPS | 250/64 | 2.63 (1.48-4.69) | 9.9e-5 (stratified) | 1.39, p 0.29 | 0.741 |
| Validation pooled (REML) | CCP | 250/64 | 2.04 (1.23-3.39) | 0.005 (stratified) | 1.67, p 0.18 | 0.672 |


---

## Source code

### `scripts/ml3_validation.R`

*60 lines.*


```r
#!/usr/bin/env Rscript
# Phase 3 + 4: validation of the LOCKED signature (ml2) in the five primary cohorts (non-major tumours, BCR), and comparison with
# published / in-house scores computed the same way (within-cohort gene z of non-major tumours, score standardised within cohort):
#   CCP (Cuzick 2011 cell-cycle genes, unweighted mean z), GPS (Klein 2014 published module weights; SRD5A2 absent from the
#   universe, so the androgen module uses the remaining genes), CAF12 (this project, mean z), Decipher genes (14 of the 22 in the
#   universe; weights refit by ridge Cox in TCGA non-major, since the published weights are not public), clinical (GG + pT3).
# Per cohort: HR per SD (Cox), HR high vs low (score > 0), Harrell C, IPCW time-dependent AUC (cumulative / dynamic) at 36 and 60
#   months, multivariable HR adjusted for GG (+ pT3 where available), C of clinical Cox vs clinical + score (in-cohort fits).
# Pooling: random-effects (REML, DL fallback) of log HR per SD and of the adjusted log HR; C-index pooled by inverse variance
#   (SE from survival::concordance). Validation cohorts were not touched before ml2 wrote the lock file.
suppressPackageStartupMessages({ library(data.table); library(survival); library(metafor); library(glmnet) })
OUT <- "/mnt/raid5/martinliu/PRAD/results/ml"
SIG <- Sys.getenv("SIG", "ml9_LOCKED_zsig_tpm10.rds"); TAG <- if (grepl("^ml9", SIG)) "_tpm10" else ""  # main analysis = ml9 (2026-11-11); SIG=ml2_LOCKED_signature.rds for the original lock
lock <- readRDS(file.path(OUT, SIG)); D <- readRDS("/mnt/raid5/martinliu/PRAD/data/proc/ml/ml0_data.rds")$D
w <- setNames(lock$genes$weight, lock$genes$gene)
ccp <- c("FOXM1", "CDC20", "CDKN3", "CDK1", "KIF11", "NUSAP1", "CENPF", "ASPM", "BUB1B", "RRM2", "DLGAP5", "BIRC5", "KIF20A", "PLK1", "TOP2A",
         "TK1", "PBK", "ASF1B", "PTTG1", "CDCA3", "MCM10", "PRC1", "DTL", "CEP55", "RAD51", "CENPM", "CDCA8", "SKA1")
caf <- c("POSTN", "COL11A1", "CTHRC1", "MMP11", "FAP", "COMP", "SULF1", "INHBA", "THBS2", "COL10A1", "ASPN", "COL1A1")
dec <- c("LASP1", "IQGAP3", "NFIB", "S1PR4", "THBS2", "PCDH7", "MYBPC1", "EPPK1", "PBX1", "NUSAP1", "ZWILCH", "UBE2C", "CAMK2N1", "TNFRSF19")
zc <- function(k) { cl <- D[[k]]$clin[nonmajor == TRUE]; Z <- t(scale(t(D[[k]]$X[, cl$sample]))); list(cl = cl, Z = Z) }
zm <- function(Z, g) colMeans(Z[intersect(g, rownames(Z)), , drop = FALSE])
gps <- function(Z) { f <- function(g, b) colSums(Z[g, , drop = FALSE] * b)
    st <- f(c("BGN", "COL1A1", "SFRP4"), c(0.527, 0.457, 0.156)); ce <- f(c("FLNC", "GSN", "TPM2", "GSTM2"), c(0.163, 0.504, 0.421, 0.394))
    an <- f(c("FAM13C", "KLK2", "AZGP1"), c(0.634, 1.079, 0.997)); pr <- Z["TPX2", ]
    0.735 * st - 0.368 * ce - 0.352 * an + 0.095 * pr }
scores <- function(Z) list(Signature = colSums(Z[names(w), , drop = FALSE] * w), CCP = zm(Z, ccp), GPS = gps(Z), CAF12 = zm(Z, caf))  # Decipher genes dropped 2026-11-11 (no public model)
## IPCW cumulative/dynamic AUC at time t (Uno-type weights from the censoring KM)
tdauc <- function(time, event, m, t) {
    G <- survfit(Surv(time, 1 - event) ~ 1); Gt <- function(s) { v <- summary(G, times = pmin(s, max(G$time)), extend = TRUE)$surv; pmax(v, 0.05) }
    cas <- which(time <= t & event == 1); ctl <- which(time > t); if (length(cas) < 3 || length(ctl) < 3) return(NA_real_)
    wc <- 1 / Gt(time[cas] - 1e-8); num <- sum(wc * sapply(m[cas], function(v) mean((v > m[ctl]) + 0.5 * (v == m[ctl])))); num / sum(wc) }
one <- function(k) { x <- zc(k); cl <- x$cl; S <- scores(x$Z); y <- Surv(cl$time, cl$event)
    cl[, gg5 := factor(pmin(gg, 5))]; has_pT <- sum(!is.na(cl$pT3)) > 0.8 * nrow(cl)
    cf <- if (has_pT) "gg5 + pT3" else "gg5"
    rbindlist(lapply(names(S), function(nm) { s <- as.vector(scale(S[[nm]])); d <- cbind(cl, s = s, hi = as.integer(s > median(s)))  # cohort-median split (user rule 2026-11-11)
        a <- summary(coxph(Surv(time, event) ~ s, d))$coefficients; b <- summary(coxph(Surv(time, event) ~ hi, d))$coefficients
        cc <- concordance(y ~ s, reverse = TRUE)
        dc <- d[complete.cases(d[, c("time", "event", "gg5", if (has_pT) "pT3"), with = FALSE])]
        m0 <- coxph(as.formula(paste("Surv(time, event) ~", cf)), dc); m1 <- coxph(as.formula(paste("Surv(time, event) ~", cf, "+ s")), dc)
        am <- summary(m1)$coefficients["s", ]
        data.table(cohort = k, score = nm, n = nrow(d), events = sum(d$event), logHR = a[1, 1], se = a[1, 3], p = a[1, 5],
                   HR_hi_lo = exp(b[1, 1]), p_hi_lo = b[1, 5], C = cc$concordance, C_se = sqrt(cc$var),
                   AUC36 = tdauc(d$time, d$event, s, 36), AUC60 = tdauc(d$time, d$event, s, 60),
                   adj = cf, n_adj = nrow(dc), adj_logHR = am[["coef"]], adj_se = am[["se(coef)"]], adj_p = am[["Pr(>|z|)"]],
                   C_clin = concordance(m0)$concordance, C_clin_plus = concordance(m1)$concordance, LRT_p = anova(m0, m1)$`Pr(>|Chi|)`[2]) })) }
vc <- c("CPCGENE", "MSKCC", "Stockholm", "CamCaP", "DKFZ")
res <- rbindlist(lapply(vc, one)); fwrite(res, file.path(OUT, paste0("ml3_validation_per_cohort", TAG, ".tsv")), sep = "\t")
rm_ <- function(yi, sei) tryCatch(rma(yi = yi, sei = sei, method = "REML"), error = function(e) rma(yi = yi, sei = sei, method = "DL"))
pool <- res[, { m1 <- rm_(logHR, se); m2 <- rm_(adj_logHR, adj_se); wc <- 1 / C_se^2
    .(k = .N, n = sum(n), events = sum(events), HR_per_SD = exp(m1$b[1]), lo = exp(m1$ci.lb), hi = exp(m1$ci.ub), p = m1$pval, I2 = m1$I2,
      adj_HR = exp(m2$b[1]), adj_lo = exp(m2$ci.lb), adj_hi = exp(m2$ci.ub), adj_p = m2$pval,
      C_pooled = sum(wc * C) / sum(wc), C_pooled_se = sqrt(1 / sum(wc)), AUC60_mean = mean(AUC60, na.rm = TRUE),
      dC_clin_mean = mean(C_clin_plus - C_clin)) }, by = score][order(-C_pooled)]
fwrite(pool, file.path(OUT, paste0("ml3_validation_pooled", TAG, ".tsv")), sep = "\t")
options(width = 250)
cat("== per cohort (locked signature) ==\n"); print(res[score == "Signature", .(cohort, n, events, HR_SD = round(exp(logHR), 2), p = signif(p, 2),
    HR_hi_lo = round(HR_hi_lo, 2), p_hi_lo = signif(p_hi_lo, 2), C = round(C, 3), AUC60 = round(AUC60, 3), adj, adj_HR = round(exp(adj_logHR), 2),
    adj_p = signif(adj_p, 2), C_clin = round(C_clin, 3), C_clin_plus = round(C_clin_plus, 3))])
cat("\n== pooled, all scores ==\n"); print(pool, digits = 3)
```

### `scripts/ml4_specificity.R`

*31 lines.*


```r
#!/usr/bin/env Rscript
# Phase 5a: is the locked signature specific to non-major tumours? Score ALL tumours of each cohort (gene z within the whole cohort,
# score standardised within the cohort), then Cox per group (non-major vs actionable) and score x actionable interaction.
#   TCGA: actionable tumours were not used for training, so the actionable arm is independent; the non-major arm is training data.
#   Validation cohorts: actionable arms are small (deep deletions or mutations only), pooled with cohort strata.
# GPS is run the same way as a reference score.
suppressPackageStartupMessages({ library(data.table); library(survival) })
OUT <- "/mnt/raid5/martinliu/PRAD/results/ml"
SIG <- Sys.getenv("SIG", "ml9_LOCKED_zsig_tpm10.rds"); TAG <- if (grepl("^ml9", SIG)) "_tpm10" else ""  # main analysis = ml9 (2026-11-11); SIG=ml2_LOCKED_signature.rds for the original lock
lock <- readRDS(file.path(OUT, SIG)); D <- readRDS("/mnt/raid5/martinliu/PRAD/data/proc/ml/ml0_data.rds")$D
w <- setNames(lock$genes$weight, lock$genes$gene)
gps <- function(Z) { f <- function(g, b) colSums(Z[g, , drop = FALSE] * b)
    0.735 * f(c("BGN", "COL1A1", "SFRP4"), c(0.527, 0.457, 0.156)) - 0.368 * f(c("FLNC", "GSN", "TPM2", "GSTM2"), c(0.163, 0.504, 0.421, 0.394)) -
    0.352 * f(c("FAM13C", "KLK2", "AZGP1"), c(0.634, 1.079, 0.997)) + 0.095 * Z["TPX2", ] }
al <- rbindlist(lapply(names(D), function(k) { cl <- D[[k]]$clin; Z <- t(scale(t(D[[k]]$X[, cl$sample])))
    cbind(cl[, .(cohort = k, sample, time, event, nonmajor)], Signature = as.vector(scale(colSums(Z[names(w), ] * w))), GPS = as.vector(scale(gps(Z)))) }))
fwrite(al, file.path(OUT, paste0("ml4_all_tumour_scores", TAG, ".tsv")), sep = "\t")
cx <- function(d, sc, strata = FALSE) { f <- if (strata) as.formula(paste("Surv(time, event) ~", sc, "+ strata(cohort)")) else as.formula(paste("Surv(time, event) ~", sc))
    if (sum(d$event) < 3) return(data.table(n = nrow(d), events = sum(d$event), HR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
    m <- summary(coxph(f, d))$coefficients; data.table(n = nrow(d), events = sum(d$event), HR = exp(m[1, 1]), lo = exp(m[1, 1] - 1.96 * m[1, 3]), hi = exp(m[1, 1] + 1.96 * m[1, 3]), p = m[1, 5]) }
ix <- function(d, sc, strata) { f <- as.formula(paste("Surv(time, event) ~", sc, "* act", if (strata) "+ strata(cohort)" else ""))
    m <- summary(coxph(f, d[, act := as.integer(!nonmajor)]))$coefficients; m[paste0(sc, ":act"), 5] }
out <- rbindlist(lapply(c("Signature", "GPS"), function(sc) rbind(
    cbind(score = sc, set = "TCGA non-major (training)", cx(al[cohort == "TCGA" & nonmajor == TRUE], sc)),
    cbind(score = sc, set = "TCGA actionable (independent)", cx(al[cohort == "TCGA" & nonmajor == FALSE], sc)),
    cbind(score = sc, set = "validation non-major (stratified)", cx(al[cohort != "TCGA" & nonmajor == TRUE], sc, TRUE)),
    cbind(score = sc, set = "validation actionable (stratified)", cx(al[cohort != "TCGA" & nonmajor == FALSE], sc, TRUE)),
    data.table(score = sc, set = "interaction p (TCGA | validation)", n = NA, events = NA, HR = NA, lo = NA, hi = NA,
               p = NA, note = sprintf("%.3g | %.3g", ix(al[cohort == "TCGA"], sc, FALSE), ix(al[cohort != "TCGA"], sc, TRUE))), fill = TRUE)))
fwrite(out, file.path(OUT, paste0("ml4_specificity", TAG, ".tsv")), sep = "\t"); options(width = 200); print(out, digits = 3)
```

### `scripts/ml5_size_sensitivity.R`

*43 lines.*


```r
#!/usr/bin/env Rscript
# Post-lock sensitivity: does a larger signature (k genes) perform better?  k = 3, 5, 8, 10, 15, 20, 30, 50, 100.
#   (A) INTERNAL, legitimate for choosing k: TCGA nested CV (5-fold x 5 repeats). Inside each training fold: top-500 score-test
#       screen, stability selection (100 subsamples of 50%, LASSO at the fold's lambda.min), genes ranked by frequency;
#       for each k, ridge Cox weights on the top-k genes, C-index on the held-out fold.
#   (B) EXTERNAL, exploratory only: full-TCGA stability ranking (ml2, top 100), ridge weights on top-k, scored in the five
#       validation cohorts as in ml3. Choosing k from (B) would tune on the validation data, so (B) is never used to pick k.
suppressPackageStartupMessages({ library(data.table); library(survival); library(glmnet); library(parallel); library(metafor) })
OUT <- "/mnt/raid5/martinliu/PRAD/results/ml"; set.seed(20261111)
D <- readRDS("/mnt/raid5/martinliu/PRAD/data/proc/ml/ml0_data.rds")$D
src <- readLines("/mnt/raid5/martinliu/PRAD/scripts/ml1_nested_cv.R"); i0 <- grep("^score_z", src); eval(parse(text = src[i0:(i0 + 8)]))
K <- c(3, 5, 8, 10, 15, 20, 30, 50, 100)
cl <- D$TCGA$clin[nonmajor == TRUE]; Z <- scale(t(D$TCGA$X[, cl$sample])); Z <- Z[, colSums(is.na(Z)) == 0]; y <- Surv(cl$time, cl$event)
ridge_w <- function(A, yy) coef(cv.glmnet(A, yy, family = "cox", alpha = 0, nfolds = 10), s = "lambda.min")[, 1]
## (A) nested CV
folds <- rbindlist(lapply(1:5, function(r) { f <- integer(nrow(cl))
    for (ev in 0:1) { w <- which(cl$event == ev); f[w] <- sample(rep(1:5, length.out = length(w))) }; data.table(rep = r, i = seq_along(f), fold = f) }))
jobs <- unique(folds[, .(rep, fold)])
cvres <- rbindlist(mclapply(seq_len(nrow(jobs)), function(j) { tr <- folds[rep == jobs$rep[j] & fold != jobs$fold[j], i]; te <- setdiff(seq_len(nrow(cl)), tr)
    Zt <- Z[tr, ]; tt <- cl$time[tr]; et <- cl$event[tr]; yt <- y[tr]
    top <- names(sort(abs(score_z(Zt, tt, et)), decreasing = TRUE))[1:500]
    lam <- cv.glmnet(Zt[, top], yt, family = "cox", alpha = 1, nfolds = 5)$lambda.min
    sel <- unlist(lapply(1:100, function(b) { i <- unlist(lapply(0:1, function(ev) { w <- which(et == ev); sample(w, floor(length(w) / 2)) }))
        tb <- names(sort(abs(score_z(Zt[i, ], tt[i], et[i])), decreasing = TRUE))[1:500]
        bb <- coef(glmnet(Zt[i, tb], yt[i], family = "cox", alpha = 1, lambda = lam))[, 1]; names(bb)[bb != 0] }))
    rk <- names(sort(table(sel), decreasing = TRUE)); rk <- c(rk, setdiff(top, rk))
    rbindlist(lapply(K, function(k) { g <- rk[1:k]; w <- ridge_w(Zt[, g, drop = FALSE], yt); s <- Z[te, g, drop = FALSE] %*% w[g]
        data.table(rep = jobs$rep[j], fold = jobs$fold[j], k = k, C = concordance(y[te] ~ s[, 1], reverse = TRUE)$concordance) })) },
    mc.cores = 25, mc.set.seed = TRUE))
cvsum <- cvres[, .(C_cv = mean(C), C_cv_sd_rep = sd(.SD[, mean(C), by = rep]$V1)), by = k]
## (B) external, exploratory
fq <- fread(file.path(OUT, "ml2_stability_frequency_top100.tsv"))
vc <- c("CPCGENE", "MSKCC", "Stockholm", "CamCaP", "DKFZ")
ext <- rbindlist(lapply(K, function(k) { g <- fq$gene[1:k]; w <- ridge_w(Z[, g, drop = FALSE], y)
    r <- rbindlist(lapply(vc, function(v) { c2 <- D[[v]]$clin[nonmajor == TRUE]; Zv <- t(scale(t(D[[v]]$X[g, c2$sample, drop = FALSE])))
        s <- as.vector(scale(colSums(Zv * w[g]))); m <- summary(coxph(Surv(c2$time, c2$event) ~ s))$coefficients
        cc <- concordance(Surv(c2$time, c2$event) ~ s, reverse = TRUE); data.table(cohort = v, logHR = m[1, 1], se = m[1, 3], C = cc$concordance, C_se = sqrt(cc$var)) }))
    ma <- rma(yi = r$logHR, sei = r$se, method = "REML"); wc <- 1 / r$C_se^2
    data.table(k = k, val_HR_SD = exp(ma$b[1]), val_p = ma$pval, val_I2 = ma$I2, val_C = sum(wc * r$C) / sum(wc),
               val_C_min = min(r$C), val_C_max = max(r$C)) }))
res <- merge(cvsum, ext, by = "k"); fwrite(res, file.path(OUT, "ml5_size_sensitivity.tsv"), sep = "\t")
options(width = 200); print(res, digits = 3)
```

### `scripts/ml6_signature_comparison.R`

*39 lines.*


```r
#!/usr/bin/env Rscript
# Head-to-head comparison of the locked 5-gene signature with CCP, GPS, CAF12 and Decipher genes in the five validation cohorts
# (non-major tumours, BCR). Scores are built exactly as in ml3 (score definitions evaluated from that script).
#   Paired dC: Harrell C of signature minus comparator, 1000 bootstrap resamples per cohort (same resample for both scores);
#     pooled by inverse variance (fixed effect) with a z test.
#   Head-to-head Cox: both standardised scores in one model per cohort; log HRs pooled by REML.
# Figure: per-cohort and pooled C-index with 95% CI for each score.
suppressPackageStartupMessages({ library(data.table); library(survival); library(metafor); library(glmnet); library(ggplot2) })
set.seed(20261111); OUT <- "/mnt/raid5/martinliu/PRAD/results/ml"; FIG <- "/mnt/raid5/martinliu/PRAD/figures/ml"
src <- readLines("/mnt/raid5/martinliu/PRAD/scripts/ml3_validation.R")
eval(parse(text = src[grep("^SIG <-", src):(grep("^scores <-", src) + 1)]))
vc <- c("CPCGENE", "MSKCC", "Stockholm", "CamCaP", "DKFZ"); cmp <- c("GPS", "CCP")  # Decipher dropped 2026-11-11 (no public model); CAF12 dropped 2026-11-12 (in-house, unpublished)
hc <- function(t, e, s) concordance(Surv(t, e) ~ s, reverse = TRUE)$concordance
per <- rbindlist(lapply(vc, function(k) { x <- zc(k); cl <- x$cl; S <- lapply(scores(x$Z), function(v) as.vector(scale(v)))
    B <- replicate(1000, sample(nrow(cl), replace = TRUE))
    rbindlist(lapply(cmp, function(cn) {
        d0 <- hc(cl$time, cl$event, S$Signature) - hc(cl$time, cl$event, S[[cn]])
        db <- apply(B, 2, function(i) hc(cl$time[i], cl$event[i], S$Signature[i]) - hc(cl$time[i], cl$event[i], S[[cn]][i]))
        m <- summary(coxph(Surv(cl$time, cl$event) ~ S$Signature + S[[cn]]))$coefficients
        data.table(cohort = k, comparator = cn, dC = d0, dC_se = sd(db), sig_logHR = m[1, 1], sig_se = m[1, 3], cmp_logHR = m[2, 1], cmp_se = m[2, 3],
                   r = cor(S$Signature, S[[cn]])) })) }))
pool <- rbindlist(lapply(split(per, per$comparator), function(x) { w <- 1 / x$dC_se^2; d <- sum(w * x$dC) / sum(w); se <- sqrt(1 / sum(w))
    a <- rma(yi = x$sig_logHR, sei = x$sig_se, method = "REML"); b <- rma(yi = x$cmp_logHR, sei = x$cmp_se, method = "REML")
    data.table(comparator = x$comparator[1], dC = d, lo = d - 1.96 * se, hi = d + 1.96 * se, p = 2 * pnorm(-abs(d / se)), r_mean = mean(x$r),
               sig_HR_joint = exp(a$b[1]), sig_p_joint = a$pval, cmp_HR_joint = exp(b$b[1]), cmp_p_joint = b$pval) }))
fwrite(per, file.path(OUT, paste0("ml6_comparison_per_cohort", TAG, ".tsv")), sep = "\t"); fwrite(pool, file.path(OUT, paste0("ml6_comparison_pooled", TAG, ".tsv")), sep = "\t")
options(width = 220); print(pool, digits = 3)
## figure: C-index per cohort + pooled
r3 <- fread(file.path(OUT, paste0("ml3_validation_per_cohort", TAG, ".tsv"))); p3 <- fread(file.path(OUT, paste0("ml3_validation_pooled", TAG, ".tsv")))
lab <- c(Signature = "5-gene signature", GPS = "GPS", CCP = "CCP")
fd <- rbind(r3[, .(cohort = sprintf("%s (n %d / %d)", cohort, n, events), score, C, lo = C - 1.96 * C_se, hi = C + 1.96 * C_se)],
            p3[, .(cohort = "Pooled (n 419 / 108)", score, C = C_pooled, lo = C_pooled - 1.96 * C_pooled_se, hi = C_pooled + 1.96 * C_pooled_se)])
fd <- fd[score %in% names(lab)]; fd[, cohort := factor(cohort, levels = rev(unique(cohort)))][, score := factor(lab[score], levels = lab)]
g <- ggplot(fd, aes(C, cohort, colour = score)) + geom_vline(xintercept = 0.5, linetype = 2, colour = "grey60") +
    geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.7), size = 0.3) +
    scale_colour_manual(values = c("#D55E00", "#0072B2", "#999999")) +
    labs(x = "Harrell C-index (BCR), 95% CI", y = NULL, colour = NULL) + theme_bw(11) + theme(legend.position = "top")
ggsave(file.path(FIG, paste0("ml6_cindex_forest", TAG, ".png")), g, width = 7.5, height = 6, dpi = 200)
```

### `scripts/ml8_cohort_median_cut.R`

*25 lines.*


```r
#!/usr/bin/env Rscript
# High vs low risk with each cohort's own median as the cutoff (user rule 2026-11-11: no fixed cutoff), for every score:
#   main signature (SIG lock read via ml3; default ml9 TPM10 z-version since 2026-11-11, results above were run with the ml2 lock),
#   TPM version with mean TPM > 10 filter (ml7 _tpm10, weights on raw expression), GPS, CAF12, CCP.
# Validation cohorts, non-major tumours, BCR. Per cohort Cox HR (high vs low, high = score > cohort median); log HRs pooled by REML,
# and a cohort-stratified Cox on all 419 patients.
suppressPackageStartupMessages({ library(data.table); library(survival); library(metafor); library(glmnet) })
OUT <- "/mnt/raid5/martinliu/PRAD/results/ml"
src <- readLines("/mnt/raid5/martinliu/PRAD/scripts/ml3_validation.R")
eval(parse(text = src[grep("^SIG <-", src):(grep("^scores <-", src) + 1)]))
lt <- readRDS(file.path(OUT, "ml7_LOCKED_tpm_signature_tpm10.rds")); wt <- setNames(lt$genes$weight, lt$genes$gene)
vc <- c("CPCGENE", "MSKCC", "Stockholm", "CamCaP", "DKFZ"); keep <- c("Signature", "TPM10", "GPS", "CAF12", "CCP")
al <- rbindlist(lapply(vc, function(k) { x <- zc(k); S <- scores(x$Z); S$TPM10 <- colSums(D[[k]]$X[names(wt), x$cl$sample, drop = FALSE] * wt)
    rbindlist(lapply(keep, function(nm) x$cl[, .(cohort = k, score = nm, time, event, hi = as.integer(S[[nm]] > median(S[[nm]])))])) }))
per <- al[, { m <- summary(coxph(Surv(time, event) ~ hi))$coefficients; .(n = .N, events = sum(event), logHR = m[1, 1], se = m[1, 3], p = m[1, 5]) },
          by = .(score, cohort)]
pool <- rbindlist(lapply(keep, function(nm) { x <- per[score == nm]; m <- rma(yi = x$logHR, sei = x$se, method = "REML")
    st <- summary(coxph(Surv(time, event) ~ hi + strata(cohort), al[score == nm]))$coefficients
    data.table(score = nm, HR = exp(m$b[1]), lo = exp(m$ci.lb), hi = exp(m$ci.ub), p = m$pval, I2 = m$I2, n_sig = sum(x$p < 0.05),
               HR_strat = exp(st[1, 1]), p_strat = st[1, 5]) }))
fwrite(per, file.path(OUT, "ml8_cohort_median_per_cohort.tsv"), sep = "\t"); fwrite(pool, file.path(OUT, "ml8_cohort_median_pooled.tsv"), sep = "\t")
options(width = 200)
print(dcast(per[, .(score, cohort, v = sprintf("%.2f (%.2g)", exp(logHR), p))], cohort ~ score, value.var = "v")[, c("cohort", keep), with = FALSE])
print(pool, digits = 3)
```

### `scripts/ml10_rawscale_main.R`

*80 lines.*


```r
#!/usr/bin/env Rscript
# MAIN analysis on the original expression scale (user rule 2026-11-12: no z-scores anywhere).
#   RNA-seq: log2(TPM + 1). TCGA (training) = GDC STAR TPM; DKFZ = cBioPortal RPKM converted to TPM per sample
#     (TPM = RPKM / sum(RPKM) x 1e6, over all genes), then log2(TPM + 1).
#   Microarrays (CPCGENE HuGene 1.0 ST, MSKCC exon array, Stockholm and CamCaP Illumina HT-12): the log2 expression values as
#     distributed (no further transformation; probes collapsed to gene symbols as in bk1/bk5/bk7).
#   Signature = ml7 TPM10 lock (trained on TCGA log2 TPM after the mean TPM > 10 filter; weights on the raw log2 scale).
#   GPS (Klein 2014 published weights, SRD5A2 absent) and CCP (28 of 31 genes, unweighted mean) on exactly the same values,
#     each with its own published genes. Decipher is not compared (no public weights).
#   Per cohort (non-major tumours, BCR): HR per SD of the score (the score itself is only rescaled for the HR unit), HR high vs low
#     (cohort median), Harrell C, HR adjusted for GG (+ pT3), C of clinical vs clinical + score; paired bootstrap dC vs GPS / CCP and
#     both scores in one Cox model. Pooling: REML for log HRs, inverse variance for C and dC.
suppressPackageStartupMessages({ library(data.table); library(survival); library(metafor); library(ggplot2) })
set.seed(20261112); OUT <- "/mnt/raid5/martinliu/PRAD/results/ml"; FIG <- "/mnt/raid5/martinliu/PRAD/figures/ml"
D <- readRDS("/mnt/raid5/martinliu/PRAD/data/proc/ml/ml0_data.rds")$D
lk <- readRDS(file.path(OUT, "ml7_LOCKED_tpm_signature_tpm10.rds")); w <- setNames(lk$genes$weight, lk$genes$gene)
## DKFZ: RPKM -> TPM -> log2(TPM + 1)
r <- fread("/mnt/raid5/martinliu/PRAD/data/raw/cbioportal/prostate_dkfz_2018/data_mrna_seq_rpkm.txt"); r <- r[!is.na(Hugo_Symbol) & Hugo_Symbol != ""]
m <- as.matrix(r[, -(1:2)]); m[is.na(m)] <- 0; m <- t(t(m) / colSums(m)) * 1e6; m <- log2(m + 1); rownames(m) <- r$Hugo_Symbol
m <- m[order(-rowMeans(m)), ]; m <- m[!duplicated(rownames(m)), ]
D$DKFZ$X <- m[, D$DKFZ$clin$sample]
ccp <- c("FOXM1", "CDC20", "CDKN3", "CDK1", "KIF11", "NUSAP1", "CENPF", "ASPM", "BUB1B", "RRM2", "DLGAP5", "BIRC5", "KIF20A", "PLK1", "TOP2A",
         "TK1", "PBK", "ASF1B", "PTTG1", "CDCA3", "MCM10", "PRC1", "DTL", "CEP55", "RAD51", "CENPM", "CDCA8", "SKA1")
gps <- function(X) { f <- function(g, b) colSums(X[g, , drop = FALSE] * b)
    0.735 * f(c("BGN", "COL1A1", "SFRP4"), c(0.527, 0.457, 0.156)) - 0.368 * f(c("FLNC", "GSN", "TPM2", "GSTM2"), c(0.163, 0.504, 0.421, 0.394)) -
    0.352 * f(c("FAM13C", "KLK2", "AZGP1"), c(0.634, 1.079, 0.997)) + 0.095 * X["TPX2", ] }
scores <- function(X) list(Signature = colSums(X[names(w), , drop = FALSE] * w), GPS = gps(X), CCP = colMeans(X[intersect(ccp, rownames(X)), , drop = FALSE]))
vc <- c("CPCGENE", "MSKCC", "Stockholm", "CamCaP", "DKFZ"); hc <- function(t, e, s) concordance(Surv(t, e) ~ s, reverse = TRUE)$concordance
per <- list(); pair <- list(); allsc <- list()
for (k in vc) { cl <- D[[k]]$clin[nonmajor == TRUE]; X <- D[[k]]$X[, cl$sample]
    stopifnot(all(c(names(w), "TPX2", "BGN") %in% rownames(X)))
    S <- lapply(scores(X), function(v) as.vector(v)); cl[, gg5 := factor(pmin(gg, 5))]
    has_pT <- sum(!is.na(cl$pT3)) > 0.8 * nrow(cl); cf <- if (has_pT) "gg5 + pT3" else "gg5"; yy <- Surv(cl$time, cl$event)
    allsc[[k]] <- cbind(cl[, .(cohort = k, sample, time, event)], as.data.table(S))
    per[[k]] <- rbindlist(lapply(names(S), function(nm) { s <- S[[nm]] / sd(S[[nm]]); d <- cbind(cl, s = s, hi = as.integer(s > median(s)))
        a <- summary(coxph(Surv(time, event) ~ s, d))$coefficients; b <- summary(coxph(Surv(time, event) ~ hi, d))$coefficients
        cc <- concordance(yy ~ s, reverse = TRUE)
        dc <- d[complete.cases(d[, c("gg5", if (has_pT) "pT3"), with = FALSE])]
        m0 <- coxph(as.formula(paste("Surv(time, event) ~", cf)), dc); m1 <- coxph(as.formula(paste("Surv(time, event) ~", cf, "+ s")), dc)
        am <- summary(m1)$coefficients["s", ]
        data.table(cohort = k, score = nm, n = nrow(d), events = sum(d$event), score_median = median(S[[nm]]), logHR = a[1, 1], se = a[1, 3], p = a[1, 5],
                   lhl = b[1, 1], sehl = b[1, 3], p_hl = b[1, 5], C = cc$concordance, C_se = sqrt(cc$var), adj = cf,
                   adj_logHR = am[["coef"]], adj_se = am[["se(coef)"]], adj_p = am[["Pr(>|z|)"]],
                   C_clin = concordance(m0)$concordance, C_clin_plus = concordance(m1)$concordance) }))
    B <- replicate(1000, sample(nrow(cl), replace = TRUE))
    pair[[k]] <- rbindlist(lapply(c("GPS", "CCP"), function(cn) {
        d0 <- hc(cl$time, cl$event, S$Signature) - hc(cl$time, cl$event, S[[cn]])
        db <- apply(B, 2, function(i) hc(cl$time[i], cl$event[i], S$Signature[i]) - hc(cl$time[i], cl$event[i], S[[cn]][i]))
        jm <- summary(coxph(yy ~ I(S$Signature / sd(S$Signature)) + I(S[[cn]] / sd(S[[cn]]))))$coefficients
        data.table(cohort = k, comparator = cn, dC = d0, dC_se = sd(db), r = cor(S$Signature, S[[cn]]),
                   sig_logHR = jm[1, 1], sig_se = jm[1, 3], cmp_logHR = jm[2, 1], cmp_se = jm[2, 3]) })) }
per <- rbindlist(per); pair <- rbindlist(pair)
fwrite(rbindlist(allsc), file.path(OUT, "ml10_scores.tsv"), sep = "\t"); fwrite(per, file.path(OUT, "ml10_per_cohort.tsv"), sep = "\t")
fwrite(pair, file.path(OUT, "ml10_pairwise_per_cohort.tsv"), sep = "\t")
pool <- rbindlist(lapply(c("Signature", "GPS", "CCP"), function(nm) { x <- per[score == nm]; wc <- 1 / x$C_se^2
    m1 <- rma(yi = x$logHR, sei = x$se, method = "REML"); m2 <- rma(yi = x$lhl, sei = x$sehl, method = "REML"); m3 <- rma(yi = x$adj_logHR, sei = x$adj_se, method = "REML")
    data.table(score = nm, n = sum(x$n), events = sum(x$events), HR_SD = exp(m1$b[1]), lo = exp(m1$ci.lb), hi = exp(m1$ci.ub), p = m1$pval, I2 = m1$I2,
               n_sig = sum(x$p < 0.05), HR_hilo = exp(m2$b[1]), hl_lo = exp(m2$ci.lb), hl_hi = exp(m2$ci.ub), p_hl = m2$pval, n_sig_hl = sum(x$p_hl < 0.05),
               adj_HR = exp(m3$b[1]), adj_lo = exp(m3$ci.lb), adj_hi = exp(m3$ci.ub), adj_p = m3$pval,
               C = sum(wc * x$C) / sum(wc), C_se = sqrt(1 / sum(wc)), dC_clin_mean = mean(x$C_clin_plus - x$C_clin)) }))
ppool <- rbindlist(lapply(c("GPS", "CCP"), function(cn) { x <- pair[comparator == cn]; wv <- 1 / x$dC_se^2; d <- sum(wv * x$dC) / sum(wv); se <- sqrt(1 / sum(wv))
    a <- rma(yi = x$sig_logHR, sei = x$sig_se, method = "REML"); b <- rma(yi = x$cmp_logHR, sei = x$cmp_se, method = "REML")
    data.table(comparator = cn, dC = d, lo = d - 1.96 * se, hi = d + 1.96 * se, p = 2 * pnorm(-abs(d / se)), r_mean = mean(x$r),
               sig_HR_joint = exp(a$b[1]), sig_p_joint = a$pval, cmp_HR_joint = exp(b$b[1]), cmp_p_joint = b$pval) }))
fwrite(pool, file.path(OUT, "ml10_pooled.tsv"), sep = "\t"); fwrite(ppool, file.path(OUT, "ml10_pairwise_pooled.tsv"), sep = "\t")
options(width = 230)
print(per[, .(cohort, score, med = round(score_median, 2), HR_SD = round(exp(logHR), 2), p = signif(p, 2), HR_hl = round(exp(lhl), 2), p_hl = signif(p_hl, 2),
              C = round(C, 3), adjHR = round(exp(adj_logHR), 2), adj_p = signif(adj_p, 2), dC = round(C_clin_plus - C_clin, 3))])
print(pool, digits = 3); print(ppool, digits = 3)
## figure
lab <- c(Signature = "5-gene signature", GPS = "GPS", CCP = "CCP")
fd <- rbind(per[, .(cohort = sprintf("%s (n %d / %d)", cohort, n, events), score, C, lo = C - 1.96 * C_se, hi = C + 1.96 * C_se)],
            pool[, .(cohort = sprintf("Pooled (n %d / %d)", n, events), score, C, lo = C - 1.96 * C_se, hi = C + 1.96 * C_se)])
fd[, cohort := factor(cohort, levels = rev(unique(cohort)))][, score := factor(lab[score], levels = lab)]
g <- ggplot(fd, aes(C, cohort, colour = score)) + geom_vline(xintercept = 0.5, linetype = 2, colour = "grey60") +
    geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), size = 0.3) +
    scale_colour_manual(values = c("#D55E00", "#0072B2", "#999999")) +
    labs(x = "Harrell C-index (BCR), 95% CI", y = NULL, colour = NULL) + theme_bw(11) + theme(legend.position = "top")
ggsave(file.path(FIG, "ml10_cindex_forest.png"), g, width = 7.5, height = 5.5, dpi = 200)
```

### `scripts/ml11_tcga_tpm_performance.R`

*29 lines.*


```r
#!/usr/bin/env Rscript
# Report item 1 (user request 2026-11-12): performance of each signature in TCGA, all on the same values = log2(TPM + 1)
# (GDC STAR TPM, primary tumours), TCGA non-major tumours with TPM, endpoint PFI. Signature = ml7 TPM10 lock (TCGA is its training
# set, so its numbers here are apparent performance); GPS and CCP use their own published genes / weights (scoring as in ml10).
# Metrics as in ml10: HR per SD of the score, HR high vs low (TCGA median), Harrell C, HR adjusted for GG + pT3, C clinical vs
# clinical + score.
suppressPackageStartupMessages({ library(data.table); library(survival) })
OUT <- "/mnt/raid5/martinliu/PRAD/results/ml"; TP <- "/mnt/raid5/martinliu/PRAD/data/raw/tcga/xena_tpm"
D <- readRDS("/mnt/raid5/martinliu/PRAD/data/proc/ml/ml0_data.rds")$D
src <- readLines("/mnt/raid5/martinliu/PRAD/scripts/ml10_rawscale_main.R")
eval(parse(text = src[grep("^lk <-", src)])); eval(parse(text = src[grep("^ccp <-", src):grep("^scores <-", src)]))
pm <- fread(file.path(TP, "gencode.v36.annotation.gtf.gene.probemap"))
tp <- fread(file.path(TP, "TCGA-PRAD.star_tpm.tsv.gz")); X <- as.matrix(tp[, -1]); rownames(X) <- pm$gene[match(tp$Ensembl_ID, pm$id)]
X <- X[!is.na(rownames(X)), grepl("-01A$", colnames(X))]; X <- X[order(-rowMeans(X)), ]; X <- X[!duplicated(rownames(X)), ]
colnames(X) <- substr(colnames(X), 1, 12); X <- X[, !duplicated(colnames(X))]
cl <- D$TCGA$clin[nonmajor == TRUE & sample %in% colnames(X)]; X <- X[, cl$sample]
cat(sprintf("TCGA non-major with TPM: %d tumours, %d PFI events; missing GPS/CCP genes: %s\n", nrow(cl), sum(cl$event),
            paste(setdiff(c(ccp, "BGN", "COL1A1", "SFRP4", "FLNC", "GSN", "TPM2", "GSTM2", "FAM13C", "KLK2", "AZGP1", "TPX2"), rownames(X)), collapse = ",")))
S <- scores(X); cl[, gg5 := factor(pmin(gg, 5))]; yy <- Surv(cl$time, cl$event)
res <- rbindlist(lapply(names(S), function(nm) { s <- as.vector(S[[nm]]) / sd(S[[nm]]); d <- cbind(cl, s = s, hi = as.integer(s > median(s)))
    a <- summary(coxph(Surv(time, event) ~ s, d))$coefficients; b <- summary(coxph(Surv(time, event) ~ hi, d))$coefficients
    cc <- concordance(yy ~ s, reverse = TRUE); dc <- d[complete.cases(d[, .(gg5, pT3)])]
    m0 <- coxph(Surv(time, event) ~ gg5 + pT3, dc); m1 <- coxph(Surv(time, event) ~ gg5 + pT3 + s, dc); am <- summary(m1)$coefficients["s", ]
    data.table(score = nm, n = nrow(d), events = sum(d$event), HR_SD = exp(a[1, 1]), lo = exp(a[1, 1] - 1.96 * a[1, 3]), hi = exp(a[1, 1] + 1.96 * a[1, 3]),
               p = a[1, 5], HR_hilo = exp(b[1, 1]), p_hilo = b[1, 5], C = cc$concordance, C_se = sqrt(cc$var), n_adj = nrow(dc),
               adj_HR = exp(am[["coef"]]), adj_p = am[["Pr(>|z|)"]], C_clin = concordance(m0)$concordance, C_clin_plus = concordance(m1)$concordance) }))
res[, note := fifelse(score == "Signature", "training set (apparent)", "published weights, independent")]
fwrite(res, file.path(OUT, "ml11_tcga_tpm_performance.tsv"), sep = "\t"); options(width = 220); print(res, digits = 3)
```

### `scripts/ml12_km_logrank.R`

*34 lines.*


```r
#!/usr/bin/env Rscript
# Kaplan-Meier curves and log-rank tests, high vs low split at each cohort's median, for the 5-gene signature (ml7 TPM10 lock),
# GPS and CCP, on the same values as Reports 1-2 (no z-scores): TCGA training set = log2(TPM + 1), endpoint PFI (ml11 scoring);
# validation = ml10 scores (DKFZ log2 TPM, arrays log2 expression values), endpoint BCR. Pooled validation: patients grouped by
# their own cohort median, KM drawn on the pooled groups, log-rank stratified by cohort.
# Output: figures/ml/km/<cohort>_<score>.png and results/ml/ml12_logrank.tsv.
suppressPackageStartupMessages({ library(data.table); library(survival); library(survminer) })
OUT <- "/mnt/raid5/martinliu/PRAD/results/ml"; FIG <- "/mnt/raid5/martinliu/PRAD/figures/ml/km"; dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
## TCGA scores (same code as ml11)
src <- readLines("/mnt/raid5/martinliu/PRAD/scripts/ml11_tcga_tpm_performance.R")
eval(parse(text = src[grep("^OUT <- ", src):grep("^S <- scores", src)]))
tc <- cbind(cl[, .(cohort = "TCGA", sample, time, event)], as.data.table(lapply(S, as.vector)))
va <- fread(file.path(OUT, "ml10_scores.tsv"))
al <- rbind(tc, va); fwrite(al, file.path(OUT, "ml12_scores_all.tsv"), sep = "\t")
sc <- c("Signature", "GPS", "CCP"); lab <- c(Signature = "5-gene signature", GPS = "GPS", CCP = "CCP")
cohorts <- c("TCGA", "CPCGENE", "MSKCC", "Stockholm", "CamCaP", "DKFZ", "Pooled")
cname <- c(TCGA = "TCGA-PRAD (training)", CPCGENE = "CPC-GENE", MSKCC = "MSKCC", Stockholm = "Stockholm", CamCaP = "CamCaP", DKFZ = "DKFZ",
           Pooled = "Pooled validation")
km <- function(d, k, nm) {
    d <- copy(d); d[, grp := factor(ifelse(get(nm) > ave(get(nm), cohort, FUN = median), "High", "Low"), levels = c("Low", "High"))]
    sd <- if (k == "Pooled") survdiff(Surv(time, event) ~ grp + strata(cohort), d) else survdiff(Surv(time, event) ~ grp, d)
    p <- pchisq(sd$chisq, 1, lower.tail = FALSE); f <- surv_fit(Surv(time, event) ~ grp, data = d)
    ep <- if (k == "TCGA") "PFI-free probability" else "BCR-free probability"
    g <- ggsurvplot(f, data = d, palette = c("#2166AC", "#D6604D"), legend.labs = c("Low", "High"), legend.title = "",
                    risk.table = TRUE, risk.table.height = 0.27, risk.table.fontsize = 3.2, censor.size = 2.5, xlab = "Months", ylab = ep,
                    title = sprintf("%s  |  %s", lab[nm], cname[k]), ggtheme = theme_bw(11), tables.theme = theme_cleantable(),
                    pval = sprintf("log-rank p = %s%s", formatC(p, format = "g", digits = 2), if (k == "Pooled") " (stratified)" else ""),
                    pval.size = 3.6, pval.coord = c(0, 0.08))
    png(file.path(FIG, sprintf("%s_%s.png", k, nm)), width = 1500, height = 1350, res = 230); print(g); dev.off()
    data.table(cohort = k, score = nm, n = nrow(d), events = sum(d$event), n_high = sum(d$grp == "High"), ev_high = sum(d$event[d$grp == "High"]),
               n_low = sum(d$grp == "Low"), ev_low = sum(d$event[d$grp == "Low"]), chisq = sd$chisq, logrank_p = p) }
res <- rbindlist(lapply(cohorts, function(k) { d <- if (k == "Pooled") va else al[cohort == k]; rbindlist(lapply(sc, function(nm) km(d, k, nm))) }))
fwrite(res, file.path(OUT, "ml12_logrank.tsv"), sep = "\t"); options(width = 200); print(res, digits = 3)
```

### `scripts/ml13_build_report.py`

*216 lines.*


```python
#!/usr/bin/env python3
"""Self-contained HTML report: 5-gene signature vs GPS and CCP, TCGA-PRAD training set and validation cohorts.
Tables are read from results/ml (ml7 lock, ml11 TCGA, ml10 validation, ml12 log-rank); KM figures from figures/ml/km are embedded
as base64. Output: non-major-risk-PRAD/report_signature_training_validation.html."""
import base64, csv, html, os

ROOT = "/mnt/raid5/martinliu/PRAD"
RES, KM = f"{ROOT}/results/ml", f"{ROOT}/figures/ml/km"
OUT = f"{ROOT}/non-major-risk-PRAD/report_signature_training_validation.html"
SC = ["Signature", "GPS", "CCP"]
LAB = {"Signature": "5-gene signature", "GPS": "GPS", "CCP": "CCP"}
VC = ["CPCGENE", "MSKCC", "Stockholm", "CamCaP", "DKFZ"]
CN = {"TCGA": "TCGA-PRAD", "CPCGENE": "CPC-GENE", "MSKCC": "MSKCC", "Stockholm": "Stockholm", "CamCaP": "CamCaP", "DKFZ": "DKFZ",
      "Pooled": "Pooled validation"}
PLAT = {"CPCGENE": "Affymetrix HuGene 1.0 ST", "MSKCC": "Affymetrix Human Exon 1.0 ST", "Stockholm": "Illumina HT-12",
        "CamCaP": "Illumina HT-12", "DKFZ": "RNA-seq (TPM)"}


def rd(name):
    with open(f"{RES}/{name}") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def p(x):
    x = float(x)
    if x < 1e-3:
        m, e = f"{x:.1e}".split("e")
        return f"{m}×10<sup>{int(e)}</sup>"
    return f"{x:.3f}" if x < 0.1 else f"{x:.2f}"


def f2(x):
    return f"{float(x):.2f}"


def img(k, s):
    with open(f"{KM}/{k}_{s}.png", "rb") as f:
        b = base64.b64encode(f.read()).decode()
    return f'<figure><img src="data:image/png;base64,{b}" alt="Kaplan-Meier, {LAB[s]}, {CN[k]}"></figure>'


def table(head, rows):
    h = "".join(f'<th{" class=n" if i else ""}>{c}</th>' for i, c in enumerate(head))
    b = "".join("<tr>" + "".join(f'<td{" class=n" if i else ""}>{c}</td>' for i, c in enumerate(r)) + "</tr>" for r in rows)
    return f'<div class="tw"><table><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table></div>'


sig = rd("ml7_LOCKED_tpm_signature_genes_tpm10.tsv")
tc = {r["score"]: r for r in rd("ml11_tcga_tpm_performance.tsv")}
vp = {(r["cohort"], r["score"]): r for r in rd("ml10_per_cohort.tsv")}
pool = {r["score"]: r for r in rd("ml10_pooled.tsv")}
pair = {r["comparator"]: r for r in rd("ml10_pairwise_pooled.tsv")}
lr = {(r["cohort"], r["score"]): r for r in rd("ml12_logrank.tsv")}
import math

def ci(lhr, se):
    lhr, se = float(lhr), float(se)
    return f"{math.exp(lhr):.2f} ({math.exp(lhr - 1.96 * se):.2f}–{math.exp(lhr + 1.96 * se):.2f})"

def ev(k, s):
    r = lr[(k, s)]
    return f'{r["ev_high"]}/{r["n_high"]} vs {r["ev_low"]}/{r["n_low"]}'

# ---- tables
gene_rows = [[html.escape(g["gene"]), f'{float(g["weight"]):+.3f}', f'{float(g["freq"]):.2f}', f'{float(g["tcga_median_log2tpm"]):.2f}']
             for g in sorted(sig, key=lambda g: -abs(float(g["weight"])))]
t_gene = table(["Gene", "Weight", "Selection frequency", "TCGA median log2(TPM+1)"], gene_rows)

tr_rows = []
for s in SC:
    r = tc[s]
    tr_rows.append([LAB[s] + (" <span class=tag>training</span>" if s == "Signature" else ""),
                    f'{f2(r["HR_SD"])} ({f2(r["lo"])}–{f2(r["hi"])})', p(r["p"]), ev("TCGA", s), p(lr[("TCGA", s)]["logrank_p"]),
                    f'{float(r["C"]):.3f}', f'{f2(r["adj_HR"])} (p {p(r["adj_p"])})', f'{float(r["C_clin"]):.3f} → {float(r["C_clin_plus"]):.3f}'])
t_train = table(["Score", "HR per SD (95% CI)", "p", "Events high vs low", "Log-rank p", "C-index", "HR adjusted for GG + pT3",
                 "C: clinical → clinical + score"], tr_rows)

pool_rows = []
for s in SC:
    r = pool[s]
    pool_rows.append([LAB[s], f'{f2(r["HR_SD"])} ({f2(r["lo"])}–{f2(r["hi"])})', p(r["p"]), f'{float(r["I2"]):.0f}%',
                      f'{f2(r["HR_hilo"])} ({f2(r["hl_lo"])}–{f2(r["hl_hi"])})', ev("Pooled", s), p(lr[("Pooled", s)]["logrank_p"]),
                      f'{float(r["C"]):.3f} ({float(r["C"]) - 1.96 * float(r["C_se"]):.3f}–{float(r["C"]) + 1.96 * float(r["C_se"]):.3f})',
                      f'{f2(r["adj_HR"])} (p {p(r["adj_p"])})', f'{float(r["dC_clin_mean"]):+.3f}'])
t_pool = table(["Score", "HR per SD (95% CI)", "p", "I²", "HR high vs low (95% CI)", "Events high vs low", "Log-rank p (stratified)",
                "C-index (95% CI)", "HR adjusted for clinical", "Mean ΔC over clinical"], pool_rows)

pair_rows = [[f"5-gene signature vs {c}", f'{float(pair[c]["dC"]):+.3f} ({float(pair[c]["lo"]):+.3f} to {float(pair[c]["hi"]):+.3f})', p(pair[c]["p"]),
              f'{float(pair[c]["r_mean"]):.2f}', f'{f2(pair[c]["sig_HR_joint"])} (p {p(pair[c]["sig_p_joint"])})',
              f'{f2(pair[c]["cmp_HR_joint"])} (p {p(pair[c]["cmp_p_joint"])})'] for c in ["GPS", "CCP"]]
t_pair = table(["Comparison", "ΔC (95% CI)", "p", "Mean correlation r", "Signature HR in joint model", "Comparator HR in joint model"], pair_rows)

def cohort_block(k):
    rows = []
    for s in SC:
        r = vp[(k, s)]
        rows.append([LAB[s], ci(r["logHR"], r["se"]), p(r["p"]), ev(k, s), p(lr[(k, s)]["logrank_p"]), f'{float(r["C"]):.3f}',
                     f'{math.exp(float(r["adj_logHR"])):.2f} (p {p(r["adj_p"])})', f'{float(r["C_clin"]):.3f} → {float(r["C_clin_plus"]):.3f}'])
    r0 = vp[(k, "Signature")]
    adj = "GG + pT3" if "pT3" in r0["adj"] else "GG only (no pT)"
    t = table(["Score", "HR per SD (95% CI)", "p", "Events high vs low", "Log-rank p", "C-index", f"HR adjusted for {adj}",
               "C: clinical → clinical + score"], rows)
    figs = "".join(img(k, s) for s in SC)
    return (f'<section id="{k}"><h3>{CN[k]} <span class="sub2">{PLAT[k]} · n {r0["n"]} · {r0["events"]} BCR events</span></h3>'
            f'{t}<div class="km">{figs}</div></section>')

blocks = "".join(cohort_block(k) for k in VC)
sig_tc, gps_tc, ccp_tc = tc["Signature"], tc["GPS"], tc["CCP"]
ps, pg, pc = pool["Signature"], pool["GPS"], pool["CCP"]

CSS = """
:root{--bg:#fbfaf7;--fg:#1f2328;--muted:#5f6670;--line:#e3e0d8;--card:#ffffff;--accent:#2f6f8f;--accent-soft:#e6f0f4;--warn:#9a5b13;--warn-soft:#fbf1e3}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){--bg:#15181c;--fg:#e6e6e3;--muted:#a0a6ad;--line:#2c3137;--card:#1c2025;--accent:#7fb7d1;--accent-soft:#1f2f38;--warn:#e0a85c;--warn-soft:#33281a}}
:root[data-theme="dark"]{--bg:#15181c;--fg:#e6e6e3;--muted:#a0a6ad;--line:#2c3137;--card:#1c2025;--accent:#7fb7d1;--accent-soft:#1f2f38;--warn:#e0a85c;--warn-soft:#33281a}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--fg);font:15px/1.65 -apple-system,"Segoe UI","Noto Sans TC","PingFang TC",sans-serif}
main{max-width:1100px;margin:0 auto;padding:32px 16px 64px}
h1{font-size:1.6rem;margin:0 0 4px}
h2{font-size:1.25rem;margin:44px 0 8px;padding-top:16px;border-top:1px solid var(--line)}
h3{font-size:1.05rem;margin:28px 0 6px}
.sub{color:var(--muted);margin:0 0 20px}.sub2{color:var(--muted);font-weight:400;font-size:.85rem;margin-left:6px}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:14px 16px;margin:12px 0}
.note{background:var(--warn-soft);border-left:3px solid var(--warn);padding:10px 14px;border-radius:6px;margin:12px 0}
.kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(190px,1fr));gap:10px;margin:14px 0}
.kpi{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:12px 14px}
.kpi b{display:block;font-size:1.45rem;color:var(--accent);font-variant-numeric:tabular-nums}.kpi span{color:var(--muted);font-size:.85rem}
.tw{overflow-x:auto}
table{border-collapse:collapse;width:100%;font-size:.88rem;margin:8px 0}
th,td{border-bottom:1px solid var(--line);padding:6px 8px;text-align:left;vertical-align:top}
th{color:var(--muted);font-weight:600}td.n,th.n{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}
.tag{font-size:.72rem;padding:1px 7px;border-radius:999px;background:var(--accent-soft);color:var(--accent);margin-left:4px}
.km{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:10px;margin:10px 0}
@media (max-width:760px){.km{grid-template-columns:1fr}}
figure{margin:0;background:#fff;border:1px solid var(--line);border-radius:8px;padding:4px}
figure img{width:100%;height:auto;display:block}
nav ol{padding-left:20px;margin:0}ul{padding-left:20px}
code{font-family:ui-monospace,Menlo,Consolas,monospace;font-size:.85em;background:var(--accent-soft);padding:1px 5px;border-radius:4px}
"""

doc = f"""<!doctype html>
<html lang="zh-Hant"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>5-Gene Signature Report</title><style>{CSS}</style></head>
<body><main>
<h1>5 基因預後 signature：training 與 validation 報告</h1>
<p class="sub">Non-major risk PRAD biomarker exploration · 2026-11-12 · 本研究 5 基因 signature 與 GPS、CCP 在相同資料上的比較（Kaplan-Meier + log-rank、Cox、C-index）</p>

<div class="kpis">
<div class="kpi"><b>{float(ps["C"]):.3f}</b><span>validation 合併 C（本研究）</span></div>
<div class="kpi"><b>{f2(ps["HR_SD"])}</b><span>validation 合併 HR / SD（p {p(ps["p"])}，I² {float(ps["I2"]):.0f}%）</span></div>
<div class="kpi"><b>{f2(ps["adj_HR"])}</b><span>校正臨床因子後 HR / SD（p {p(ps["adj_p"])}）</span></div>
<div class="kpi"><b>{p(lr[("Pooled", "Signature")]["logrank_p"])}</b><span>validation 中位數二分 log-rank p（分層）</span></div>
</div>

<nav class="card"><b>目錄</b><ol>
<li><a href="#methods">資料與方法</a></li>
<li><a href="#training">Training set：TCGA-PRAD</a></li>
<li><a href="#validation">Validation cohorts</a></li>
<li><a href="#summary">結果摘要與限制</a></li>
</ol></nav>

<h2 id="methods">1. 資料與方法</h2>
<h3>病人</h3>
<p>所有分析都只用 <b>non-major</b> 腫瘤：依 NCCN Prostate v5.2026，沒有任何指引可用的生物標記（HRR 基因變異、MSI-H/dMMR、TMB ≥ 10）以及腫瘤不分類型的標的（NTRK/RET 融合、BRAF V600E、ERBB2 擴增）的病人。</p>
<ul>
<li><b>Training：</b>TCGA-PRAD non-major 腫瘤中有 TPM 資料者 {sig_tc["n"]} 人、{sig_tc["events"]} 個 PFI 事件。</li>
<li><b>Validation：</b>5 個獨立 cohort 的 non-major 腫瘤，合計 {ps["n"]} 人、{ps["events"]} 個 BCR 事件。</li>
</ul>
<h3>表現量資料（三個分數完全相同，不做 z 值）</h3>
<ul>
<li>RNA-seq：log2(TPM+1)。TCGA 為 GDC STAR TPM；DKFZ 由 RPKM 依樣本換算 TPM（RPKM / ΣRPKM × 10⁶）。</li>
<li>晶片（CPC-GENE、MSKCC、Stockholm、CamCaP）：原本發布的 log2 表現值，只把探針合併為基因符號，不做其他轉換。</li>
</ul>
<h3>Signatures</h3>
<ul>
<li><b>本研究 5 基因 signature：</b>在 TCGA 先保留 mean TPM &gt; 10 的基因（7,240 個），單變項 Cox 初篩前 500 個，以 stability selection（500 次 50% 子抽樣的 LASSO-Cox）依入選頻率取前 5 個基因，再以 ridge Cox 定權重；在看任何 validation 結果之前鎖定。分數 = Σ 權重 × log2 表現值。</li>
<li><b>GPS</b>（Oncotype DX Genomic Prostate Score；Klein et al., Eur Urol 2014）：發表的模組與基因權重（資料中缺 SRD5A2，公式不含該基因）。</li>
<li><b>CCP</b>（Prolaris；Cuzick et al., Lancet Oncol 2011）：資料中有的 28 / 31 個細胞週期基因，等權重平均。</li>
<li>Decipher 未比較：只公開標記清單，未公開模型與權重（random forest），無法忠實重現。</li>
</ul>
{t_gene}
<h3>統計</h3>
<ul>
<li>高／低風險：以各 cohort 自己的中位數切分。Kaplan-Meier 與 log-rank test；合併 validation 以 cohort 分層 log-rank。</li>
<li>Cox：HR per SD（最終分數除以其 SD）、高 vs 低 HR、校正 Grade Group（+ pT3）後 HR；Harrell C-index；C 從臨床模型到臨床 + 分數的變化。</li>
<li>合併：log HR 以 REML 隨機效應合併；C 以反變異數加權；兩分數 C 差以每 cohort 1,000 次配對 bootstrap 估計 SE 後合併。</li>
</ul>

<h2 id="training">2. Training set：TCGA-PRAD（n {sig_tc["n"]}，{sig_tc["events"]} PFI 事件）</h2>
<div class="note">TCGA 是本研究 signature 的訓練資料，其數值為表觀值（偏樂觀），不能直接和 GPS、CCP 比強弱；GPS、CCP 使用發表的固定權重，對 TCGA 是獨立的。</div>
{t_train}
<div class="km">{"".join(img("TCGA", s) for s in SC)}</div>

<h2 id="validation">3. Validation cohorts（n {ps["n"]}，{ps["events"]} BCR 事件）</h2>
<h3>合併結果</h3>
{t_pool}
<div class="km">{"".join(img("Pooled", s) for s in SC)}</div>
<p class="sub">合併 KM：每位病人依自己 cohort 的中位數分組後合併繪圖；log-rank 以 cohort 分層。</p>
<h3>本研究 signature 與 GPS、CCP 的直接比較（相同病人、相同資料）</h3>
{t_pair}
<h2 style="border-top:none;margin-top:24px;padding-top:0;font-size:1.1rem">各 cohort</h2>
{blocks}

<h2 id="summary">4. 結果摘要與限制</h2>
<ul>
<li><b>Training（TCGA）：</b>本研究 signature 表觀 C {float(sig_tc["C"]):.3f}、log-rank p {p(lr[("TCGA", "Signature")]["logrank_p"])}；GPS C {float(gps_tc["C"]):.3f}（log-rank p {p(lr[("TCGA", "GPS")]["logrank_p"])}）、CCP C {float(ccp_tc["C"]):.3f}（log-rank p {p(lr[("TCGA", "CCP")]["logrank_p"])}），後兩者校正臨床因子後不顯著。</li>
<li><b>Validation：</b>本研究 signature 在 non-major 病人中有預後價值：合併 HR {f2(ps["HR_SD"])} / SD（p {p(ps["p"])}，I² {float(ps["I2"]):.0f}%），校正臨床因子後 HR {f2(ps["adj_HR"])}（p {p(ps["adj_p"])}），中位數二分的分層 log-rank p {p(lr[("Pooled", "Signature")]["logrank_p"])}。效果主要來自 Stockholm 與 DKFZ；CPC-GENE、MSKCC 不顯著。</li>
<li><b>與 GPS、CCP 比較：</b>在相同資料上，GPS 的合併 C（{float(pg["C"]):.3f}）高於本研究（{float(ps["C"]):.3f}），差異顯著（p {p(pair["GPS"]["p"])}），且同一模型中本研究分數不再獨立於 GPS；與 CCP（C {float(pc["C"]):.3f}）差異不顯著（p {p(pair["CCP"]["p"])}）。</li>
<li><b>限制：</b>validation 各 cohort 事件數少（14–37），單一 cohort 的二分 log-rank 檢定力有限；本研究權重是在 TPM 上學得，直接套用到晶片表現值時受平台尺度差異影響；TCGA 終點為 PFI，validation 為 BCR；GPS 缺 SRD5A2、CCP 缺 3 個基因。</li>
</ul>
<p class="sub">程式：<code>scripts/ml7_tpm_signature.R</code>（signature 建立與鎖定）、<code>ml10_rawscale_main.R</code>（validation）、<code>ml11_tcga_tpm_performance.R</code>（TCGA）、<code>ml12_km_logrank.R</code>（KM、log-rank）、<code>ml13_build_report.py</code>（本報告）。</p>
</main></body></html>
"""
with open(OUT, "w") as f:
    f.write(doc)
print(OUT, os.path.getsize(OUT))
```

### `scripts/ml14_binary_cox_v2.R`

*75 lines.*


```r
#!/usr/bin/env Rscript
# Report v2 (user request 2026-11-12): validation restricted to Stockholm, CamCaP and DKFZ; every Cox model uses the risk GROUP as X
# (high = 1 if score > cohort median, low = 0) instead of the continuous score. Same values as v1 (no z-scores): TCGA log2(TPM + 1),
# PFI; DKFZ log2 TPM, Stockholm / CamCaP Illumina log2 expression values, BCR. Scores from ml12_scores_all.tsv.
#   Per cohort and score: HR high vs low (95% CI, Wald p), log-rank p, HR high vs low adjusted for GG (+ pT3), Harrell C of the
#   continuous score, C of the clinical Cox model vs clinical + group.
#   Pooled (3 cohorts): REML of the group log HRs (unadjusted and adjusted), cohort-stratified Cox and log-rank, inverse-variance C.
#   Head-to-head: both groups (signature and GPS or CCP) in one Cox model per cohort, pooled by REML; C difference of the continuous
#   scores by paired bootstrap (1,000 per cohort), inverse-variance pooled.
#   KM of the pooled 3 cohorts -> figures/ml/km/Pooled3_<score>.png.
# Report v3 (env TRUNC_M=60): follow-up truncated at TRUNC_M months (administrative censoring: events after TRUNC_M become censored at
#   TRUNC_M), everything above recomputed; outputs suffixed _<TRUNC_M>m and all KM curves (TCGA, each cohort, pooled) drawn to
#   TRUNC_M months in figures/ml/km<TRUNC_M>/.
suppressPackageStartupMessages({ library(data.table); library(survival); library(survminer); library(metafor) })
set.seed(20261112); OUT <- "/mnt/raid5/martinliu/PRAD/results/ml"; FIG <- "/mnt/raid5/martinliu/PRAD/figures/ml/km"
TRUNC_M <- as.numeric(Sys.getenv("TRUNC_M", "0")); TAG <- if (TRUNC_M > 0) sprintf("_%gm", TRUNC_M) else ""
D <- readRDS("/mnt/raid5/martinliu/PRAD/data/proc/ml/ml0_data.rds")$D
al <- fread(file.path(OUT, "ml12_scores_all.tsv"))
vc <- c("Stockholm", "CamCaP", "DKFZ"); sc <- c("Signature", "GPS", "CCP")
cov <- rbindlist(lapply(c("TCGA", vc), function(k) D[[k]]$clin[, .(cohort = k, sample, gg, pT3)]))
al <- merge(al[cohort %in% c("TCGA", vc)], cov, by = c("cohort", "sample"))
if (TRUNC_M > 0) al[, `:=`(event = as.integer(event == 1 & time <= TRUNC_M), time = pmin(time, TRUNC_M))]
for (s in sc) al[, paste0(s, "_hi") := as.integer(get(s) > median(get(s))), by = cohort]
al[, gg5 := factor(pmin(gg, 5))]
hc <- function(d, s) concordance(Surv(time, event) ~ get(s), data = d, reverse = TRUE)
per <- rbindlist(lapply(c("TCGA", vc), function(k) { d <- al[cohort == k]; has_pT <- sum(!is.na(d$pT3)) > 0.8 * nrow(d)
    cf <- if (has_pT) "gg5 + pT3" else "gg5"
    rbindlist(lapply(sc, function(s) { x <- paste0(s, "_hi")
        a <- summary(coxph(as.formula(paste("Surv(time, event) ~", x)), d))$coefficients
        lr <- survdiff(as.formula(paste("Surv(time, event) ~", x)), d)
        dc <- d[complete.cases(d[, c("gg5", if (has_pT) "pT3"), with = FALSE])]
        m0 <- coxph(as.formula(paste("Surv(time, event) ~", cf)), dc); m1 <- coxph(as.formula(paste("Surv(time, event) ~", cf, "+", x)), dc)
        am <- summary(m1)$coefficients[x, ]; cc <- hc(d, s)
        data.table(cohort = k, score = s, n = nrow(d), events = sum(d$event), n_high = sum(d[[x]]), ev_high = sum(d$event[d[[x]] == 1]),
                   n_low = sum(1 - d[[x]]), ev_low = sum(d$event[d[[x]] == 0]), logHR = a[1, 1], se = a[1, 3], p = a[1, 5],
                   logrank_p = pchisq(lr$chisq, 1, lower.tail = FALSE), adj = cf, n_adj = nrow(dc), adj_logHR = am[["coef"]],
                   adj_se = am[["se(coef)"]], adj_p = am[["Pr(>|z|)"]], C = cc$concordance, C_se = sqrt(cc$var),
                   C_clin = concordance(m0)$concordance, C_clin_plus = concordance(m1)$concordance) })) }))
fwrite(per, file.path(OUT, paste0("ml14_v2_per_cohort", TAG, ".tsv")), sep = "\t")
v <- al[cohort %in% vc]
pool <- rbindlist(lapply(sc, function(s) { x <- per[cohort %in% vc & score == s]; xh <- paste0(s, "_hi")
    m1 <- rma(yi = x$logHR, sei = x$se, method = "REML"); m2 <- rma(yi = x$adj_logHR, sei = x$adj_se, method = "REML")
    st <- summary(coxph(as.formula(paste("Surv(time, event) ~", xh, "+ strata(cohort)")), v))$coefficients
    lr <- survdiff(as.formula(paste("Surv(time, event) ~", xh, "+ strata(cohort)")), v); wc <- 1 / x$C_se^2
    data.table(score = s, n = sum(x$n), events = sum(x$events), n_high = sum(x$n_high), ev_high = sum(x$ev_high), n_low = sum(x$n_low),
               ev_low = sum(x$ev_low), HR = exp(m1$b[1]), lo = exp(m1$ci.lb), hi = exp(m1$ci.ub), p = m1$pval, I2 = m1$I2,
               HR_strat = exp(st[1, 1]), lo_strat = exp(st[1, 1] - 1.96 * st[1, 3]), hi_strat = exp(st[1, 1] + 1.96 * st[1, 3]), p_strat = st[1, 5],
               logrank_p = pchisq(lr$chisq, 1, lower.tail = FALSE), adj_HR = exp(m2$b[1]), adj_lo = exp(m2$ci.lb), adj_hi = exp(m2$ci.ub),
               adj_p = m2$pval, C = sum(wc * x$C) / sum(wc), C_se = sqrt(1 / sum(wc)), dC_clin_mean = mean(x$C_clin_plus - x$C_clin)) }))
fwrite(pool, file.path(OUT, paste0("ml14_v2_pooled", TAG, ".tsv")), sep = "\t")
pair <- rbindlist(lapply(c("GPS", "CCP"), function(cn) { r <- rbindlist(lapply(vc, function(k) { d <- al[cohort == k]
        jm <- summary(coxph(as.formula(paste0("Surv(time, event) ~ Signature_hi + ", cn, "_hi")), d))$coefficients
        B <- replicate(1000, sample(nrow(d), replace = TRUE))
        db <- apply(B, 2, function(i) hc(d[i], "Signature")$concordance - hc(d[i], cn)$concordance)
        data.table(cohort = k, sig_l = jm[1, 1], sig_se = jm[1, 3], cmp_l = jm[2, 1], cmp_se = jm[2, 3],
                   dC = hc(d, "Signature")$concordance - hc(d, cn)$concordance, dC_se = sd(db)) }))
    a <- rma(yi = r$sig_l, sei = r$sig_se, method = "REML"); b <- rma(yi = r$cmp_l, sei = r$cmp_se, method = "REML")
    w <- 1 / r$dC_se^2; dd <- sum(w * r$dC) / sum(w); se <- sqrt(1 / sum(w))
    data.table(comparator = cn, sig_HR_joint = exp(a$b[1]), sig_p_joint = a$pval, cmp_HR_joint = exp(b$b[1]), cmp_p_joint = b$pval,
               dC = dd, dC_lo = dd - 1.96 * se, dC_hi = dd + 1.96 * se, dC_p = 2 * pnorm(-abs(dd / se))) }))
fwrite(pair, file.path(OUT, paste0("ml14_v2_pairwise", TAG, ".tsv")), sep = "\t")
options(width = 230)
print(per[, .(cohort, score, ev = sprintf("%d/%d vs %d/%d", ev_high, n_high, ev_low, n_low), HR = sprintf("%.2f (%.2f-%.2f)", exp(logHR), exp(logHR - 1.96 * se), exp(logHR + 1.96 * se)),
              p = signif(p, 2), lr = signif(logrank_p, 2), adjHR = round(exp(adj_logHR), 2), adj_p = signif(adj_p, 2), C = round(C, 3), cc = sprintf("%.3f>%.3f", C_clin, C_clin_plus))])
print(pool, digits = 3); print(pair, digits = 3)
## pooled KM (3 cohorts)
src <- readLines("/mnt/raid5/martinliu/PRAD/scripts/ml12_km_logrank.R")
src <- gsub('k == "Pooled"', 'k %in% c("Pooled", "Pooled3")', src, fixed = TRUE)
if (TRUNC_M > 0) src <- gsub("pval.size = 3.6,", sprintf("pval.size = 3.6, xlim = c(0, %g), break.time.by = 12,", TRUNC_M), src, fixed = TRUE)
eval(parse(text = src[grep("^sc <- c", src):(grep("^res <- rbindlist", src) - 1)]))
if (TRUNC_M > 0) { FIG <- sprintf("/mnt/raid5/martinliu/PRAD/figures/ml/km%g", TRUNC_M); dir.create(FIG, showWarnings = FALSE)
    for (k in c("TCGA", vc)) invisible(lapply(sc, function(nm) km(al[cohort == k, .(cohort, sample, time, event, Signature, GPS, CCP)], k, nm))) }
cname["Pooled3"] <- "Pooled validation (3 cohorts)"
invisible(lapply(sc, function(nm) km(v[, .(cohort, sample, time, event, Signature, GPS, CCP)], "Pooled3", nm)))
```

### `scripts/ml15_build_report_v2.py`

*361 lines.*


```python
#!/usr/bin/env python3
"""Report v2 (2026-11-12): validation = Stockholm, CamCaP, DKFZ only; all Cox HRs use the risk group (high 1 / low 0, cohort
median) as X (ml14). Self-contained HTML report: 5-gene signature vs GPS and CCP, TCGA-PRAD training set and validation cohorts.
Tables are read from results/ml (ml7 lock, ml11 TCGA, ml10 validation, ml12 log-rank); KM figures from figures/ml/km are embedded
as base64. Output: non-major-risk-PRAD/report_signature_training_validation_<v2|v3|v4>.html."""
import base64, csv, html, os

# v3 (env TRUNC_M=60): same report on follow-up truncated at TRUNC_M months (ml14 run with TRUNC_M), KM from figures/ml/km<TRUNC_M>
TRUNC = os.environ.get("TRUNC_M", "")
TAG, VER = (f"_{TRUNC}m", "第三版") if TRUNC else ("", "第二版")
# v4 (env V4=1, with TRUNC_M=60): v3 plus the PSA analysis (ml16) and an explicit description of the Cox adjustment covariates
# v5 (env V5=1, with TRUNC_M=60): v4 plus the cell origin of the 5 signature genes (ce1-ce4, section built by ml17)
# v6 (env V6=1, with TRUNC_M=60): v5 plus the clinical-translation section, blood / CTC (ld1, ld2, section built by ml19)
# v7 (env V7=1, with TRUNC_M=60): v6 plus the drug section for high-risk patients (oncoPredict, per-cohort screening; dr5, block built by dr6)
V7 = os.environ.get("V7", "") == "1" and bool(TRUNC)
V6 = (os.environ.get("V6", "") == "1" or V7) and bool(TRUNC)
V5 = (os.environ.get("V5", "") == "1" or V6) and bool(TRUNC)
V4 = (os.environ.get("V4", "") == "1" or V5) and bool(TRUNC)
if V4:
    VER = "第四版"
if V5:
    VER = "第五版"
if V6:
    VER = "第六版"
if V7:
    VER = "第七版"
VTAG = "v7" if V7 else "v6" if V6 else "v5" if V5 else ("v4" if V4 else ("v3" if TRUNC else "v2"))

ROOT = "/mnt/raid5/martinliu/PRAD"
RES, KM = f"{ROOT}/results/ml", f"{ROOT}/figures/ml/km{TRUNC}"
OUT = f"{ROOT}/non-major-risk-PRAD/report_signature_training_validation_" + ("v7" if V7 else "v6" if V6 else "v5" if os.environ.get("V5", "") == "1" and TRUNC else ("v4" if os.environ.get("V4", "") == "1" and TRUNC else ("v3" if TRUNC else "v2"))) + ".html"
SC = ["Signature", "GPS", "CCP"]
LAB = {"Signature": "5-gene signature", "GPS": "GPS", "CCP": "CCP"}
VC = ["Stockholm", "CamCaP", "DKFZ"]
CN = {"TCGA": "TCGA-PRAD", "CPCGENE": "CPC-GENE", "MSKCC": "MSKCC", "Stockholm": "Stockholm", "CamCaP": "CamCaP", "DKFZ": "DKFZ",
      "Pooled3": "Pooled validation (3 cohorts)"}
PLAT = {"CPCGENE": "Affymetrix HuGene 1.0 ST", "MSKCC": "Affymetrix Human Exon 1.0 ST", "Stockholm": "Illumina HT-12",
        "CamCaP": "Illumina HT-12", "DKFZ": "RNA-seq (TPM)"}


def rd(name):
    with open(f"{RES}/{name}") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def p(x):
    x = float(x)
    if x < 1e-3:
        m, e = f"{x:.1e}".split("e")
        return f"{m}×10<sup>{int(e)}</sup>"
    return f"{x:.3f}" if x < 0.1 else f"{x:.2f}"


def f2(x):
    return f"{float(x):.2f}"


def img(k, s):
    with open(f"{KM}/{k}_{s}.png", "rb") as f:
        b = base64.b64encode(f.read()).decode()
    return f'<figure><img src="data:image/png;base64,{b}" alt="Kaplan-Meier, {LAB[s]}, {CN[k]}"></figure>'


def table(head, rows):
    h = "".join(f'<th{" class=n" if i else ""}>{c}</th>' for i, c in enumerate(head))
    b = "".join("<tr>" + "".join(f'<td{" class=n" if i else ""}>{c}</td>' for i, c in enumerate(r)) + "</tr>" for r in rows)
    return f'<div class="tw"><table><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table></div>'


sig = rd("ml7_LOCKED_tpm_signature_genes_tpm10.tsv")
per = {(r["cohort"], r["score"]): r for r in rd(f"ml14_v2_per_cohort{TAG}.tsv")}
pool = {r["score"]: r for r in rd(f"ml14_v2_pooled{TAG}.tsv")}
pair = {r["comparator"]: r for r in rd(f"ml14_v2_pairwise{TAG}.tsv")}
import math

def ci(lhr, se):
    lhr, se = float(lhr), float(se)
    return f"{math.exp(lhr):.2f} ({math.exp(lhr - 1.96 * se):.2f}–{math.exp(lhr + 1.96 * se):.2f})"

def ev(r):
    return f'{r["ev_high"]}/{r["n_high"]} vs {r["ev_low"]}/{r["n_low"]}'

def row(r, s, extra=""):
    return [LAB[s] + extra, ev(r), ci(r["logHR"], r["se"]), p(r["p"]), p(r["logrank_p"]),
            f'{math.exp(float(r["adj_logHR"])):.2f} (p {p(r["adj_p"])})', f'{float(r["C"]):.3f}',
            f'{float(r["C_clin"]):.3f} → {float(r["C_clin_plus"]):.3f}']

HEAD = ["Score", "Events high vs low", "HR high vs low (95% CI)", "Cox p", "Log-rank p", "HR high vs low adjusted for {}", "C-index (continuous score)",
        "C: clinical → clinical + group"]

# ---- tables
gene_rows = [[html.escape(g["gene"]), f'{float(g["weight"]):+.3f}', f'{float(g["freq"]):.2f}', f'{float(g["tcga_median_log2tpm"]):.2f}']
             for g in sorted(sig, key=lambda g: -abs(float(g["weight"])))]
t_gene = table(["Gene", "Weight", "Selection frequency", "TCGA median log2(TPM+1)"], gene_rows)
h = list(HEAD); h[5] = h[5].format("GG + pT3")
t_train = table(h, [row(per[("TCGA", s)], s, " <span class=tag>training</span>" if s == "Signature" else "") for s in SC])

pool_rows = []
for s in SC:
    r = pool[s]
    pool_rows.append([LAB[s], f'{r["ev_high"]}/{r["n_high"]} vs {r["ev_low"]}/{r["n_low"]}', f'{f2(r["HR"])} ({f2(r["lo"])}–{f2(r["hi"])})', p(r["p"]),
                      f'{float(r["I2"]):.0f}%', f'{f2(r["HR_strat"])} ({f2(r["lo_strat"])}–{f2(r["hi_strat"])})', p(r["p_strat"]), p(r["logrank_p"]),
                      f'{f2(r["adj_HR"])} ({f2(r["adj_lo"])}–{f2(r["adj_hi"])}), p {p(r["adj_p"])}',
                      f'{float(r["C"]):.3f} ({float(r["C"]) - 1.96 * float(r["C_se"]):.3f}–{float(r["C"]) + 1.96 * float(r["C_se"]):.3f})',
                      f'{float(r["dC_clin_mean"]):+.3f}'])
t_pool = table(["Score", "Events high vs low", "HR high vs low, REML (95% CI)", "p", "I²", "HR, cohort-stratified Cox (95% CI)", "p",
                "Log-rank p (stratified)", "Adjusted HR, REML", "C-index (continuous score)", "Mean ΔC over clinical"], pool_rows)

pair_rows = [[f"5-gene signature vs {c}", f'{f2(pair[c]["sig_HR_joint"])} (p {p(pair[c]["sig_p_joint"])})',
              f'{f2(pair[c]["cmp_HR_joint"])} (p {p(pair[c]["cmp_p_joint"])})',
              f'{float(pair[c]["dC"]):+.3f} ({float(pair[c]["dC_lo"]):+.3f} to {float(pair[c]["dC_hi"]):+.3f})', p(pair[c]["dC_p"])] for c in ["GPS", "CCP"]]
t_pair = table(["Comparison", "Signature group HR in joint model", "Comparator group HR in joint model", "ΔC, continuous scores (95% CI)", "p"], pair_rows)

def cohort_block(k):
    r0 = per[(k, "Signature")]
    h = list(HEAD); h[5] = h[5].format("GG + pT3" if "pT3" in r0["adj"] else "GG only (no pT)")
    t = table(h, [row(per[(k, s)], s) for s in SC])
    figs = "".join(img(k, s) for s in SC)
    return (f'<section id="{k}"><h3>{CN[k]} <span class="sub2">{PLAT[k]} · n {r0["n"]} · {r0["events"]} BCR events</span></h3>'
            f'{t}<div class="km">{figs}</div></section>')

blocks = "".join(cohort_block(k) for k in VC)
sig_tc, gps_tc, ccp_tc = per[("TCGA", "Signature")], per[("TCGA", "GPS")], per[("TCGA", "CCP")]
ps, pg, pc = pool["Signature"], pool["GPS"], pool["CCP"]

# ---- v4: signature vs PSA (ml16)
PSA_SEC, V4NOTE, PSA_SUM, COX_DETAIL = "", "", "", ""
if V4:
    pp = {r["cohort"]: r for r in rd(f"ml16_psa_per_cohort{TAG}.tsv")}
    pq = rd(f"ml16_psa_pooled{TAG}.tsv")[0]
    q = lambda r, a, b, c: f'{float(r[a]):.1f} ({float(r[b]):.1f}–{float(r[c]):.1f})'
    ex = lambda x: f"{math.exp(float(x)):.2f}"
    rows_d = [[CN[k] + (" (PFI)" if k == "TCGA" else ""), f'{pp[k]["n"]}/{pp[k]["n_total"]}', f'{pp[k]["n_high"]} / {pp[k]["n_low"]}',
               q(pp[k], "psa_med_high", "psa_q1_high", "psa_q3_high"), q(pp[k], "psa_med_low", "psa_q1_low", "psa_q3_low"),
               f'{float(pp[k]["psa_cliff"]):+.2f}', p(pp[k]["psa_wilcox_p"]),
               f'{float(pp[k]["lpsa_mean_high"]):.2f} ± {float(pp[k]["lpsa_sd_high"]):.2f}', f'{float(pp[k]["lpsa_mean_low"]):.2f} ± {float(pp[k]["lpsa_sd_low"]):.2f}',
               p(pp[k]["lpsa_t_p"]), p(pp[k]["psa_gg_adj_p"]),
               f'{float(pp[k]["rho"]):+.2f} (p {p(pp[k]["rho_p"])})'] for k in ["TCGA"] + VC]
    rows_c = [[CN[k], f'{pp[k]["n"]} ({pp[k]["events"]})', f'{ci(pp[k]["logHR"], pp[k]["se"])}, p {p(pp[k]["p"])}',
               f'{ci(pp[k]["adj_logHR"], pp[k]["adj_se"])}, p {p(pp[k]["adj_p"])}', f'{ex(pp[k]["psa_logHR_alone"])} (p {p(pp[k]["psa_p_alone"])})',
               f'{ex(pp[k]["psa_logHR_adj"])} (p {p(pp[k]["psa_p_adj"])})', f'{float(pp[k]["C_psa"]):.3f} → {float(pp[k]["C_psa_group"]):.3f}'] for k in ["TCGA"] + VC]
    rows_c.append(["Pooled validation (REML)", f'{pq["n"]} ({pq["events"]})', f'{f2(pq["HR"])} ({f2(pq["lo"])}–{f2(pq["hi"])}), p {p(pq["p"])}',
                   f'{f2(pq["adj_HR"])} ({f2(pq["adj_lo"])}–{f2(pq["adj_hi"])}), p {p(pq["adj_p"])}', "–", "–", "–"])
    t_d = table(["Cohort", "有 PSA / 全部", "High / Low", "PSA high, ng/mL 中位數 (IQR)", "PSA low", "Cliff's δ", "Wilcoxon p", "log2(PSA) high 平均 ± SD", "log2(PSA) low 平均 ± SD", "t-test p（Welch，log2 PSA）", "校正 GG 後 p（rank regression）", "Spearman ρ（分數 vs log2 PSA）"], rows_d)
    t_c = table(["Cohort", "n（事件）", "HR high vs low (95% CI)", "HR high vs low，校正 log2 PSA", "PSA HR（每加倍），單獨", "PSA HR（每加倍），校正分組", "C：PSA → PSA + 分組"], rows_c)
    rr = lambda r, c: f'{float(r["rho" + c]):+.2f} (p {p(r["rho" + c + "_p"])})' + ("*" if float(r["rho" + c + "_p"]) < 0.05 else "")
    t_r = table(["Cohort", "n", "5-gene signature", "GPS", "CCP"], [[CN[k], pp[k]["n"], rr(pp[k], ""), rr(pp[k], "_GPS"), rr(pp[k], "_CCP")] for k in ["TCGA"] + VC])
    nsig = {c: sum(float(pp[k]["rho" + c + "_p"]) < 0.05 for k in ["TCGA"] + VC) for c in ("", "_GPS", "_CCP")}
    tc_ = pp["TCGA"]
    PSA_SEC = f"""
<h2 id="psa">4. Signature 是否只反映 PSA（第四版新增）</h2>
<p>問題：如果 high-risk 與 low-risk 的術前 PSA 不同，signature 可能只是 PSA 的替代，看 PSA 就夠了。檢查兩件事：(1) 分數與 PSA 是否相關、兩組 PSA 是否不同；(2) 在 Cox 中校正 PSA 後，分組是否仍有預後價值。只用有術前 PSA 的病人，追蹤同樣截斷在 {TRUNC} 個月；分組與第三版相同（cohort 中位數）。PSA 在 Cox 中以 log2(PSA + 1) 連續變項放入。</p>
<h3>兩組的 PSA</h3>
{t_d}
<p>TCGA 的術前 PSA 來自 cBioPortal prad_tcga_pub（Cell 2015），只有 {tc_["n"]}/{tc_["n_total"]} 人有值；這個子集與其他病人不同（high-risk 只佔 {int(tc_["n_high"]) / int(tc_["n"]) * 100:.0f}%，60 個月內只有 {tc_["events"]} 個 PFI 事件），因此 TCGA 只作參考。t-test 為 Welch 雙樣本 t 檢定（不假設兩組變異數相等），以 log2(PSA) 計算（PSA 分布右偏，取 log 後較接近常態；所有病人 PSA &gt; 0）；中位數、IQR 與 Wilcoxon 為未轉換的 PSA（ng/mL）。TCGA 中 high-risk 的 PSA 未校正時略高（Wilcoxon p {p(tc_["psa_wilcox_p"])}，log PSA t-test p {p(tc_["lpsa_t_p"])}），但校正 GG 後不顯著（p {p(tc_["psa_gg_adj_p"])}）；三個 validation cohort 兩組 PSA 都沒有差異。分數與 PSA 的相關都很弱（|ρ| ≤ {max(abs(float(pp[k]["rho"])) for k in pp):.2f}）。</p>
<h3>三個分數與 PSA 的相關</h3>
<p>同樣的病人，以連續分數與 log2(PSA + 1) 計算 Spearman ρ（* = p &lt; 0.05）。GPS 與 CCP 為競爭 signature，用相同的表現量資料、各自的基因與權重。</p>
{t_r}
<p>四個 cohort 中 p &lt; 0.05 的個數：本研究 signature {nsig[""]}（只有 DKFZ，ρ {float(pp["DKFZ"]["rho"]):+.2f}）、GPS {nsig["_GPS"]}、CCP {nsig["_CCP"]}。GPS 與 CCP 和 PSA 的正相關較常見也較強（GPS 在 DKFZ ρ {float(pp["DKFZ"]["rho_GPS"]):+.2f}），本研究 signature 與 PSA 的關聯最弱。</p>
<h3>校正 PSA 後的 Cox</h3>
{t_c}
<ul>
<li>校正 PSA 後，分組的 HR 在每個 cohort 都沒有變小；validation 合併 HR 從 {f2(pq["HR"])} 變為 {f2(pq["adj_HR"])}（p {p(pq["adj_p"])}，I² {float(pq["adj_I2"]):.0f}%）。</li>
<li>合併 HR {f2(pq["HR"])} 與第三版的 {f2(pool["Signature"]["HR"])} 不同，是因為這裡只用有 PSA 的病人（Stockholm 少 2 人、CamCaP 少 1 人）。</li>
<li>DKFZ 是例外：PSA 本身預後力很強（C {float(pp["DKFZ"]["C_psa"]):.3f}），加入分組後 C 沒有增加（{float(pp["DKFZ"]["C_psa_group"]):.3f}），這個 cohort 中 signature 的額外價值不明顯。</li>
<li>此分析只校正 PSA，沒有同時放 GG 與 pT3：各 validation cohort 只有 {min(int(pp[k]["events"]) for k in VC)}–{max(int(pp[k]["events"]) for k in VC)} 個事件，變項太多會使估計不穩定。</li>
</ul>
<div class="note"><b>結論：</b>signature 與 PSA 幾乎不相關（GPS、CCP 則在多個 cohort 與 PSA 正相關），兩組的 PSA 差異只出現在 TCGA 的子集，且校正 GG 後消失；校正 PSA 後 signature 分組的 HR 沒有變小。signature 不是 PSA 的替代。</div>
"""
    PSA_SUM = f'<li><b>與 PSA 的關係（第四版）：</b>分數與術前 PSA 幾乎不相關（GPS、CCP 在多個 cohort 與 PSA 正相關）；校正 log2 PSA 後 validation 合併分組 HR {f2(pq["adj_HR"])}（p {p(pq["adj_p"])}），沒有變小（DKFZ 例外，見第 4 節）。</li>'
    V4NOTE = ('<div class="note"><b>第四版的變更：</b>(1) 新增第 4 節「Signature 是否只反映 PSA」；(2) 在統計方法中寫明 Cox 校正的變項與編碼，並對照 validation cohort 原始論文的多變項模型。其餘數值與第三版相同。</div>')
    COX_DETAIL = """
<li><b>Cox 校正變項：</b>Surv ~ 分組 + Grade Group（GG 1–5 當類別變數，GG ≥ 5 合併）+ pT3（pT3/T4 = 1、pT2 = 0）。CamCaP 的 pT 幾乎全缺（90 人中 1 人有值），只校正 GG；其他 cohort 排除 GG 或 pT 缺值者。沒有放入 PSA（TCGA 只有 41% 有術前 PSA）與手術切緣（只有 Stockholm 有）；PSA 另於第 4 節分析。validation 合併的校正 HR 因此混合了 GG + pT3（Stockholm、DKFZ）與只有 GG（CamCaP）的模型。</li>
<li><b>與原始論文的多變項比較：</b>Stockholm、CamCaP（Ross-Adams et al., EBioMedicine 2015, doi:10.1016/j.ebiom.2015.07.017）在 Cambridge 與 Stockholm 合併資料中以 Cox 分析 Gleason（≥ 4+3 vs ≤ 3+4）、PSA（&gt; 10 vs &lt; 10 ng/mL）、包膜外侵犯、手術切緣陽性與 iCluster 分群；本報告沒有 PSA 與切緣，包膜外侵犯大致對應 pT3。DKFZ（Gerhauser et al., Cancer Cell 2018, doi:10.1016/j.ccell.2018.10.016）以 Gleason 四類（6、3+4、4+3、8–10）+ 分子分群，與只有 Gleason 的模型做 likelihood ratio test；本報告的校正與其接近，另加 pT3。</li>"""

V3NOTE = (f'<div class="note"><b>第三版的變更：</b>追蹤時間截斷在 {TRUNC} 個月（5 年）：{TRUNC} 個月後發生的事件視為在 {TRUNC} 個月設限，'
          f'所有 KM、log-rank、Cox 與 C-index 都在 0–{TRUNC} 個月內重算；其餘同第二版。</div>') if TRUNC else ""

CELL_SEC, V5NOTE, CELL_SUM = "", "", ""
LIQ_SEC, V6NOTE, LIQ_SUM, FLOW_FIG, NCCN_SEC, SUPP_SEC, SUPP_SUM = "", "", "", "", "", "", ""
DRUG_SEC, V7NOTE, DRUG_SUM = "", "", ""
if V7:
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import dr6_core_section as dr6
    DRUG_SEC = dr6.build(sid="drug", title="7. High-risk 病人的候選藥物（第七版新增）", prad=True) + (
        '<p>完整結果（各 cohort 分開的排序、2 個以上 cohort 顯著的熱圖、細胞株百分位方法）見 <code>non-major-risk-PRAD/report_drug_ranking_highrisk.html</code>。</p>')
    _r = dr6.ROWS
    V7NOTE = ('<div class="note"><b>第七版的變更：</b>新增第 7 節「High-risk 病人的候選藥物」：oncoPredict 預測藥物反應，每個 cohort 分開比較 high-risk 與 low-risk，'
              '列出至少 3 個 cohort 都顯示 high-risk 較敏感的藥物，依 4 個 cohort 的 Stouffer p 排序，並附熱圖。摘要改為第 8 節；NCCN 一節的病人版指引頁碼更正（生物標記檢測 p. 23、Guide 9 p. 54）。其餘內容與第六版相同。</div>')
    DRUG_SUM = (f'<li><b>High-risk 候選藥物（第七版）：</b>{len(_r)} 個藥物在至少 3 個 cohort 預測 high-risk 較敏感（Stouffer p 最小：'
                f'{_r[0]["display"]}、{_r[1]["display"]}、{_r[2]["display"]}）；已上市藥物 '
                + "、".join(x["display"] for x in _r if x["phase"] == "Launched") + '，其中只有 docetaxel 是攝護腺癌常規治療（NCCN）；以微管、細胞週期與 DNA 損傷類為主，可能反映增殖程度；Stockholm 幾乎沒有顯著藥物；均為細胞株模型預測（見第 7 節）。</li>')
if V6:
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import ml19_liquid_section
    LIQ_SEC = ml19_liquid_section.build()
    import ps2_build_supp as ps2
    SUPP_SEC = ('<h2 id="supp">補充結果（Supplementary）：PTEN 正常亞群中各 signature 的表現</h2>'
                '<p>FDA 於 2026-06-12 核准 capivasertib + abiraterone 用於 PTEN 缺失的轉移性荷爾蒙敏感攝護腺癌（見「NCCN 指引流程」一節），'
                '而本研究 non-major 定義依 NCCN v5.2026，沒有排除 PTEN loss。此處將有基因體 PTEN loss 的病人移除，以<b>已鎖定、未重新訓練</b>的 5 基因 signature、GPS、CCP，'
                '用與本報告相同的方法（60 個月截斷、各 cohort 中位數分組）評估，並與全體 non-major 的結果並列。</p>'
                + ps2.BODY.replace("<h3>", "<h4>").replace("</h3>", "</h4>").replace("<h2>", "<h3>").replace("</h2>", "</h3>"))
    _P = {r["score"]: r for r in ps2.RES["60m"]["pool"]}
    SUPP_SUM = (f'<li><b>PTEN 正常亞群（補充結果）：</b>移除基因體 PTEN loss 後（validation {_P["Signature"]["n"]} 人、{_P["Signature"]["events"]} 事件），'
                f'本研究 signature 合併 HR {float(_P["Signature"]["HR"]):.2f}（p {ps2.pv(_P["Signature"]["p"])}，I² {float(_P["Signature"]["I2"]):.0f}%），'
                f'GPS {float(_P["GPS"]["HR"]):.2f}（p {ps2.pv(_P["GPS"]["p"])}），CCP {float(_P["CCP"]["HR"]):.2f}（p {ps2.pv(_P["CCP"]["p"])}）；'
                f'校正臨床因子後三者皆不顯著（signature p {ps2.pv(_P["Signature"]["adj_p"])}）。</li>')
    import fc3_nccn_flowchart as fc3
    with open(f"{ROOT}/figures/actionability/fc3_nccn_flowchart.png", "rb") as f:
        nfig = base64.b64encode(f.read()).decode()
    refs = "".join(f'<li>{html.escape(t)}. <a href="{html.escape(u)}">{html.escape(u)}</a></li>' for _, t, u in fc3.REFS)
    if V7:  # page numbers corrected in v7 (printed page numbers of the patient guide)
        refs = refs.replace("Biomarker testing p. 22; Guide 7 (mHSPC) p. 51; Guide 9 (mCRPC) p. 53", "Biomarker testing p. 23; Guide 7 (mHSPC) p. 51; Guide 9 (mCRPC) p. 54 (printed page numbers)")
    NCCN_SEC = f"""<h2 id="nccn">NCCN 指引流程與本研究 TCGA 條件對照（第六版新增）</h2>
<p>下圖左欄為生物標記，中欄為 NCCN 指引或 FDA 核准的對應藥物（括號數字對應下方參考文獻），右欄為本研究在 TCGA-PRAD 判定該標記的方式：<b>APPLIED</b> = 已用來排除；<b>NOT APPLIED</b> = 未納入條件；<b>NOT GENOMIC</b> = 影像標記，TCGA 無法判定。黃框 <b>NEW</b> 為 NCCN v5.2026 之後才加入的項目。</p>
<ul>
<li><b>本研究條件依據的版本：</b>NCCN Prostate Cancer v5.2026（2026-01-23），經由公開的病人版指引 [1]（本地存檔 <code>data/raw/nccn/prostate-advanced-patient.pdf</code>：生物標記檢測 {"p. 23、mHSPC Guide 7 p. 51、mCRPC Guide 9 p. 54（PDF 上印的頁碼；第六版誤植為 p. 22 與 p. 53）" if V7 else "p. 22、mHSPC Guide 7 p. 51、mCRPC Guide 9 p. 53"}）。病人版沒有基因清單，因此 HRR 基因清單取自 FDA 文件：talazoparib 12 個基因取自 FDA 核准公告 [10]，olaparib 14 個基因取自 Lynparza 仿單第 2.1 節 [5]。</li>
<li><b>專業版指引 [2] 需登入，本報告未直接查閱。</b>v5.2026 之後的變更（mCSPC 的 BRCA2 niraparib/abiraterone、V1.2027 的 capivasertib 與 PARP 抑制劑調整）只來自二手報導 [3, 4]，請以專業版原文核對。</li>
<li><b>與條件不一致之處：</b>FDA 於 2026-06-12 核准 capivasertib + abiraterone 用於 PTEN 缺失（IHC）的 mHSPC [15]，據報導 NCCN V1.2027 已列入（限「very select patients」）[4]。本研究條件訂於此之前，<b>未排除 PTEN 缺失</b>。以基因體代理指標（PTEN deep deletion 或有害突變）估計，385 位訓練病人中有 76 位（70 個 PFI 事件中的 18 個）。TCGA 沒有 PTEN IHC。移除這些病人後各 signature 的表現見報告最後的「補充結果」。</li>
<li>BRCA2（mCSPC 新適應症）已包含在既有的 BRCA1/2 與 HRR 條件中；V1.2027 對 PARP 抑制劑在已用過 ARPI 病人的調整，不改變需要排除的基因集合（olaparib 14 個基因仍在）。PSMA 為影像標記，不列入。</li>
</ul>
<figure class="ihc" style="margin:10px 0"><img src="data:image/png;base64,{nfig}" alt="NCCN biomarker pathway vs TCGA criteria"><figcaption>NCCN 生物標記檢測與標靶治療流程（轉移性攝護腺癌），與本研究 TCGA-PRAD 判定條件逐項對照（<code>scripts/fc3_nccn_flowchart.py</code>）。</figcaption></figure>
<h3>參考文獻</h3>
<ol style="font-size:.85rem">{refs}</ol>
"""
    with open(f"{ROOT}/figures/actionability/fc2_tcga_nonmajor_flowchart.png", "rb") as f:
        FLOW_FIG = ('<figure class="ihc" style="margin:10px 0"><img src="data:image/png;base64,' + base64.b64encode(f.read()).decode() + '" alt="TCGA-PRAD non-major-risk selection">'
                    '<figcaption>TCGA-PRAD non-major-risk training set 的篩選流程。每一步的人數由分析檔案重算（<code>fc1_tcga_flow_counts.R</code>）；'
                    '彩色標籤為每個條件的資料來源（圖下方對照表）。92 個 NCCN 排除者中 69 個只由 GISTIC2 deep deletion 判定；TCGA 只有體細胞資料。</figcaption></figure>')
    V6NOTE = ('<div class="note"><b>第六版的變更：</b>新增第 6 節「臨床落地評估：能否以抽血量測 signature」：GTEx 同一人的攝護腺組織與全血表現量相關，'
              '以及 5 個基因在公開攝護腺癌循環腫瘤細胞（CTC）資料中的可偵測性；報告最前面加入 NCCN 指引流程與本研究 TCGA 條件對照圖（附參考文獻）；第 1 節加入 TCGA-PRAD non-major-risk 篩選流程圖；報告最後新增補充結果：PTEN 正常亞群中各 signature 的表現。其餘內容與第五版相同。</div>')
    LIQ_SUM = ('<li><b>以抽血量測（第六版）：</b>全血 mRNA 反映血球而不是攝護腺組織（GTEx，signature 分數組織–血液 ρ 0.14）；'
               '5 個基因在組織中屬中低表現量，低於公開 CTC 轉錄體的偵測下限，且部分訊號來自背景血球。以目前技術，抽血量測這個 signature 的可行性低（見第 6 節）。</li>')
if V5:
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import ml17_cellorigin_section
    CELL_SEC = ml17_cellorigin_section.build()
    V5NOTE = ('<div class="note"><b>第五版的變更：</b>新增第 5 節「Signature 與腫瘤微環境（TME）的關係」：signature 分數（以及 GPS、CCP）與 TME 的相關及校正 TME 後的 Cox，5 個基因的細胞來源（bulk 純度相關、公開 scRNA、Human Protein Atlas 單細胞 RNA 與 IHC 影像）。其餘內容與第四版相同。</div>')
    CELL_SUM = ('<li><b>與 TME 的關係（第五版）：</b>signature 分數與腫瘤純度、免疫與基質分數的相關都弱，校正後分組 HR 沒有變小（GPS 則與基質分數中度相關）；5 個基因單細胞與 HPA 都顯示由腫瘤／上皮細胞表現；signature 主要反映腫瘤細胞特性，'
                '不是免疫細胞訊號。RPS6KA4 在單核球／巨噬細胞表現最高，部分訊號可能來自骨髓系細胞（見第 5 節）。</li>')

CSS = """
:root{--bg:#fbfaf7;--fg:#1f2328;--muted:#5f6670;--line:#e3e0d8;--card:#ffffff;--accent:#2f6f8f;--accent-soft:#e6f0f4;--warn:#9a5b13;--warn-soft:#fbf1e3}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){--bg:#15181c;--fg:#e6e6e3;--muted:#a0a6ad;--line:#2c3137;--card:#1c2025;--accent:#7fb7d1;--accent-soft:#1f2f38;--warn:#e0a85c;--warn-soft:#33281a}}
:root[data-theme="dark"]{--bg:#15181c;--fg:#e6e6e3;--muted:#a0a6ad;--line:#2c3137;--card:#1c2025;--accent:#7fb7d1;--accent-soft:#1f2f38;--warn:#e0a85c;--warn-soft:#33281a}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--fg);font:15px/1.65 -apple-system,"Segoe UI","Noto Sans TC","PingFang TC",sans-serif}
main{max-width:1100px;margin:0 auto;padding:32px 16px 64px}
h1{font-size:1.6rem;margin:0 0 4px}
h2{font-size:1.25rem;margin:44px 0 8px;padding-top:16px;border-top:1px solid var(--line)}
h3{font-size:1.05rem;margin:28px 0 6px}
.sub{color:var(--muted);margin:0 0 20px}.sub2{color:var(--muted);font-weight:400;font-size:.85rem;margin-left:6px}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:14px 16px;margin:12px 0}
.note{background:var(--warn-soft);border-left:3px solid var(--warn);padding:10px 14px;border-radius:6px;margin:12px 0}
.kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(190px,1fr));gap:10px;margin:14px 0}
.kpi{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:12px 14px}
.kpi b{display:block;font-size:1.45rem;color:var(--accent);font-variant-numeric:tabular-nums}.kpi span{color:var(--muted);font-size:.85rem}
.tw{overflow-x:auto}
table{border-collapse:collapse;width:100%;font-size:.88rem;margin:8px 0}
th,td{border-bottom:1px solid var(--line);padding:6px 8px;text-align:left;vertical-align:top}
th{color:var(--muted);font-weight:600}td.n,th.n{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}
.tag{font-size:.72rem;padding:1px 7px;border-radius:999px;background:var(--accent-soft);color:var(--accent);margin-left:4px}
.km{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:10px;margin:10px 0}
@media (max-width:760px){.km{grid-template-columns:1fr}}
figure{margin:0;background:#fff;border:1px solid var(--line);border-radius:8px;padding:4px}
figure img{width:100%;height:auto;display:block}
nav ol{padding-left:20px;margin:0}ul{padding-left:20px}
code{font-family:ui-monospace,Menlo,Consolas,monospace;font-size:.85em;background:var(--accent-soft);padding:1px 5px;border-radius:4px}
h4{font-size:.95rem;margin:22px 0 6px}
.ihcgrid{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:8px;margin:6px 0 14px}
@media (max-width:760px){.ihcgrid{grid-template-columns:repeat(2,minmax(0,1fr))}}
figure.ihc figcaption{font-size:.75rem;color:var(--muted);padding:4px 2px 2px;line-height:1.4}
"""

doc = f"""<!doctype html>
<html lang="zh-Hant"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>5-Gene Signature Report {VTAG}</title><style>{CSS}</style></head>
<body><main>
<h1>5 基因預後 signature：training 與 validation 報告（{VER}）</h1>
<p class="sub">Non-major risk PRAD biomarker exploration · {"2026-11-17" if V7 else "2026-11-16" if V6 else "2026-11-13" if V4 else "2026-11-12"} · 本研究 5 基因 signature 與 GPS、CCP 在相同資料上的比較（Kaplan-Meier + log-rank、Cox、C-index）</p>
{V7NOTE}{V6NOTE}{V5NOTE}{V4NOTE}{V3NOTE}<div class="note"><b>第二版的變更：</b>(1) validation 只用 Stockholm、CamCaP、DKFZ（使用者指定）；(2) 所有 Cox 模型改以風險分組為自變數（high-risk = 1、low-risk = 0，以各 cohort 中位數切分），不再用連續分數。C-index 仍以連續分數計算。</div>

<div class="kpis">
<div class="kpi"><b>{f2(ps["HR"])}</b><span>validation 合併 HR 高 vs 低（p {p(ps["p"])}，I² {float(ps["I2"]):.0f}%）</span></div>
<div class="kpi"><b>{f2(ps["adj_HR"])}</b><span>校正臨床因子後 HR 高 vs 低（p {p(ps["adj_p"])}）</span></div>
<div class="kpi"><b>{p(ps["logrank_p"])}</b><span>validation log-rank p（cohort 分層）</span></div>
<div class="kpi"><b>{float(ps["C"]):.3f}</b><span>validation 合併 C（連續分數）</span></div>
</div>

<nav class="card"><b>目錄</b><ol>
{'<li><a href="#nccn">NCCN 指引流程與本研究條件對照</a></li>' if V6 else ""}<li><a href="#methods">資料與方法</a></li>
<li><a href="#training">Training set：TCGA-PRAD</a></li>
<li><a href="#validation">Validation cohorts</a></li>
{'<li><a href="#psa">Signature 是否只反映 PSA</a></li>' if V4 else ""}
{'<li><a href="#cellorigin">Signature 與腫瘤微環境（TME）的關係</a></li>' if V5 else ""}{'<li><a href="#liquid">臨床落地評估：能否以抽血量測 signature</a></li>' if V6 else ""}{'<li><a href="#drug">High-risk 病人的候選藥物</a></li>' if V7 else ""}
<li><a href="#summary">結果摘要與限制</a></li>{'<li><a href="#supp">補充結果：PTEN 正常亞群</a></li>' if V6 else ""}
</ol></nav>

{NCCN_SEC}<h2 id="methods">1. 資料與方法</h2>
<h3>病人</h3>
<p>所有分析都只用 <b>non-major</b> 腫瘤：依 NCCN Prostate v5.2026，沒有任何指引可用的生物標記（HRR 基因變異、MSI-H/dMMR、TMB ≥ 10）以及腫瘤不分類型的標的（NTRK/RET 融合、BRAF V600E、ERBB2 擴增）的病人。</p>
<ul>
<li><b>Training：</b>TCGA-PRAD non-major 腫瘤中有 TPM 資料者 {sig_tc["n"]} 人、{sig_tc["events"]} 個 PFI 事件。</li>
<li><b>Validation：</b>Stockholm、CamCaP、DKFZ 三個獨立 cohort 的 non-major 腫瘤，合計 {ps["n"]} 人、{ps["events"]} 個 BCR 事件（第一版另含 CPC-GENE、MSKCC）。</li>
</ul>{FLOW_FIG}
<h3>表現量資料（三個分數完全相同，不做 z 值）</h3>
<ul>
<li>RNA-seq：log2(TPM+1)。TCGA 為 GDC STAR TPM；DKFZ 由 RPKM 依樣本換算 TPM（RPKM / ΣRPKM × 10⁶）。</li>
<li>晶片（Stockholm、CamCaP，Illumina HT-12）：原本發布的 log2 表現值，只把探針合併為基因符號，不做其他轉換。</li>
</ul>
<h3>Signatures</h3>
<ul>
<li><b>本研究 5 基因 signature：</b>在 TCGA 先保留 mean TPM &gt; 10 的基因（7,240 個），單變項 Cox 初篩前 500 個，以 stability selection（500 次 50% 子抽樣的 LASSO-Cox）依入選頻率取前 5 個基因，再以 ridge Cox 定權重；在看任何 validation 結果之前鎖定。分數 = Σ 權重 × log2 表現值。</li>
<li><b>GPS</b>（Oncotype DX Genomic Prostate Score；Klein et al., Eur Urol 2014）：發表的模組與基因權重（資料中缺 SRD5A2，公式不含該基因）。</li>
<li><b>CCP</b>（Prolaris；Cuzick et al., Lancet Oncol 2011）：資料中有的 28 / 31 個細胞週期基因，等權重平均。</li>
<li>Decipher 未比較：只公開標記清單，未公開模型與權重（random forest），無法忠實重現。</li>
</ul>
{t_gene}
<h3>統計</h3>
<ul>
<li>高／低風險：以各 cohort 自己的中位數切分（high = 1、low = 0）。Kaplan-Meier 與 log-rank test；合併 validation 以 cohort 分層 log-rank。</li>
<li>Cox：自變數一律為風險分組（binary）。未校正 HR 高 vs 低；校正 Grade Group（+ pT3）後 HR 高 vs 低；C 從臨床模型到臨床 + 分組的變化。Harrell C-index 以連續分數計算。</li>{COX_DETAIL}
<li>合併：分組 log HR 以 REML 隨機效應合併，並另以 cohort 分層 Cox 估計；C 以反變異數加權；兩分數 C 差以每 cohort 1,000 次配對 bootstrap 估計 SE 後合併。同一模型比較時，兩個分數都以分組放入。</li>
</ul>

<h2 id="training">2. Training set：TCGA-PRAD（n {sig_tc["n"]}，{sig_tc["events"]} PFI 事件）</h2>
<div class="note">TCGA 是本研究 signature 的訓練資料，其數值為表觀值（偏樂觀），不能直接和 GPS、CCP 比強弱；GPS、CCP 使用發表的固定權重，對 TCGA 是獨立的。</div>
{t_train}
<div class="km">{"".join(img("TCGA", s) for s in SC)}</div>

<h2 id="validation">3. Validation cohorts（n {ps["n"]}，{ps["events"]} BCR 事件）</h2>
<h3>合併結果</h3>
{t_pool}
<div class="km">{"".join(img("Pooled3", s) for s in SC)}</div>
<p class="sub">合併 KM：每位病人依自己 cohort 的中位數分組後合併繪圖；log-rank 以 cohort 分層。</p>
<h3>本研究 signature 與 GPS、CCP 的直接比較（相同病人、相同資料）</h3>
{t_pair}
<h2 style="border-top:none;margin-top:24px;padding-top:0;font-size:1.1rem">各 cohort</h2>
{blocks}

{PSA_SEC}
{CELL_SEC}{LIQ_SEC}{DRUG_SEC}
<h2 id="summary">{"8" if V7 else "7" if V6 else "6" if V5 else ("5" if V4 else "4")}. 結果摘要與限制</h2>
<ul>
<li><b>Training（TCGA）：</b>本研究 signature 高 vs 低 HR {math.exp(float(sig_tc["logHR"])):.2f}（log-rank p {p(sig_tc["logrank_p"])}，表觀值）；GPS HR {math.exp(float(gps_tc["logHR"])):.2f}（log-rank p {p(gps_tc["logrank_p"])}）、CCP HR {math.exp(float(ccp_tc["logHR"])):.2f}（log-rank p {p(ccp_tc["logrank_p"])}）；校正臨床因子後只有本研究 signature 顯著。</li>
<li><b>Validation（3 cohorts）：</b>本研究 signature 合併 HR 高 vs 低 {f2(ps["HR"])}（p {p(ps["p"])}，I² {float(ps["I2"]):.0f}%），分層 log-rank p {p(ps["logrank_p"])}，校正臨床因子後 HR {f2(ps["adj_HR"])}（p {p(ps["adj_p"])}）。GPS 合併 HR {f2(pg["HR"])}（校正後 {f2(pg["adj_HR"])}，p {p(pg["adj_p"])}）；CCP 合併 HR {f2(pc["HR"])}（校正後 {f2(pc["adj_HR"])}，p {p(pc["adj_p"])}）。</li>
<li><b>同一模型：</b>本研究分組與 GPS 分組同時放入時，本研究 HR {f2(pair["GPS"]["sig_HR_joint"])}（p {p(pair["GPS"]["sig_p_joint"])}）、GPS HR {f2(pair["GPS"]["cmp_HR_joint"])}（p {p(pair["GPS"]["cmp_p_joint"])}）；與 CCP 同時放入時，本研究 HR {f2(pair["CCP"]["sig_HR_joint"])}（p {p(pair["CCP"]["sig_p_joint"])}）。連續分數 C 的差異：對 GPS {float(pair["GPS"]["dC"]):+.3f}（p {p(pair["GPS"]["dC_p"])}），對 CCP {float(pair["CCP"]["dC"]):+.3f}（p {p(pair["CCP"]["dC_p"])}）。</li>
{PSA_SUM}
{CELL_SUM}{LIQ_SUM}{DRUG_SUM}{SUPP_SUM}
<li><b>限制：</b>validation 只取 3 個 cohort，是在看過第一版（5 cohorts）結果後決定的，CPC-GENE 與 MSKCC 中本研究 signature 不顯著，因此本版的合併結果可能高估，需註明選擇理由；各 cohort 事件數少（{min(int(per[(k, "Signature")]["events"]) for k in VC)}–{max(int(per[(k, "Signature")]["events"]) for k in VC)}）；本研究權重在 TPM 上學得、直接套用到晶片表現值；TCGA 終點為 PFI，validation 為 BCR；GPS 缺 SRD5A2、CCP 缺 3 個基因。{(f"截斷在 {TRUNC} 個月只影響追蹤超過 {TRUNC} 個月的病人：TCGA 與 Stockholm 各有 5 個事件被移除，CamCaP 與 DKFZ 在 {TRUNC} 個月後沒有事件，結果與第二版相同。") if TRUNC else ""}</li>
</ul>
{SUPP_SEC}<p class="sub">程式：<code>scripts/ml7_tpm_signature.R</code>（signature 建立與鎖定）、<code>ml10_rawscale_main.R</code>（validation）、<code>ml11_tcga_tpm_performance.R</code>（TCGA）、<code>ml12_km_logrank.R</code>（KM）、<code>ml14_binary_cox_v2.R</code>（第二版 Cox 與合併）、{"<code>ml16_psa_independence.R</code>（第四版 PSA 分析）、" if V4 else ""}{"<code>ce1_purity_correlation.R</code>、<code>ce2_tisch_scrna.R</code>、<code>ce3_hpa.py</code>、<code>ce4_hpa_images.py</code>、<code>ml17_cellorigin_section.py</code>、<code>ml18_tme_independence.R</code>（第五版 TME）、" if V5 else ""}{"<code>fc3_nccn_flowchart.py</code>（NCCN 對照圖）、<code>fc1_tcga_flow_counts.R</code>、<code>fc2_tcga_flowchart.py</code>（流程圖）、<code>ld1_gtex_tissue_blood.R</code>、<code>ld2_ctc.R</code>、<code>ml19_liquid_section.py</code>（第六版臨床落地）、<code>pt1_pten_calls.R</code>、<code>ps1_pten_intact_eval.R</code>、<code>ps2_build_supp.py</code>（PTEN 補充結果）、" if V6 else ""}{"<code>tm8_oncopredict.R</code>、<code>tm9_drug_compare.R</code>、<code>dr1_drug_rank.R</code>、<code>dr5_core_drugs.R</code>、<code>dr6_core_section.py</code>（第七版藥物）、" if V7 else ""}<code>ml15_build_report_v2.py</code>（本報告{"，TRUNC_M=" + TRUNC if TRUNC else ""}{"，V7=1" if V7 else "，V6=1" if V6 else "，V5=1" if V5 else ("，V4=1" if V4 else "")}）。</p>
</main></body></html>
"""
with open(OUT, "w") as f:
    f.write(doc)
print(OUT, os.path.getsize(OUT))
```

### `scripts/ml21_main_results.R`

*95 lines.*


```r
#!/usr/bin/env Rscript
# Report v8 (user request 2026-11-19): main-result statistics, every cohort on its own (TCGA training, Stockholm, CamCaP, DKFZ validation),
# follow-up truncated at 60 months (as v3-v7), high vs low = above vs at/below the cohort median, same values as before (no z-scores).
# Features: 5-gene signature, GPS, CCP (scores of ml12_scores_all.tsv, identical to v7) and each of the 5 signature genes on its own
# (TCGA log2(TPM + 1) GDC STAR as ml11; DKFZ log2 TPM from RPKM as ml10; Stockholm / CamCaP Illumina log2 values from ml0).
# Per feature and cohort: Cox HR high vs low (95% CI, Wald p), log-rank p, and the multivariable Cox of ml14 (group + Grade Group 1-5 as
# factor, GG1 = reference, + pT3 vs pT2; CamCaP: GG only, pT missing for 89 / 90) with ALL coefficients kept for forest plots.
# Supplementary S1: the signature (and GPS, CCP) applied to ALL TCGA-PRAD primary tumours with TPM and PFI (non-major + major), cohort
# median of all tumours; also the major-only subgroup.
# Output: results/ml/ml21_main_stats.tsv, ml21_multivariable_coef.tsv, ml21_tcga_all_stats.tsv, ml21_tcga_all_coef.tsv;
#   figures/ml/v8/km_gene_<cohort>_<gene>.png, km_all_<group>_<score>.png, forest_<cohort>.png, forest_tcga_all.png.
suppressPackageStartupMessages({ library(data.table); library(survival); library(survminer); library(ggplot2) })
R <- "/mnt/raid5/martinliu/PRAD"; OUT <- file.path(R, "results/ml"); FG <- file.path(R, "figures/ml/v8"); dir.create(FG, showWarnings = FALSE)
TRUNC_M <- 60; CO <- c("TCGA", "Stockholm", "CamCaP", "DKFZ")
D <- readRDS(file.path(R, "data/proc/ml/ml0_data.rds"))$D
lk <- readRDS(file.path(OUT, "ml7_LOCKED_tpm_signature_tpm10.rds")); G <- lk$genes$gene; W <- setNames(lk$genes$weight, G)
## expression: TCGA TPM (ml11 code), DKFZ TPM (ml10 code)
s11 <- readLines(file.path(R, "scripts/ml11_tcga_tpm_performance.R")); TP <- file.path(R, "data/raw/tcga/xena_tpm")
eval(parse(text = s11[grep("^pm <- ", s11):grep("^colnames\\(X\\) <- substr", s11)])); XT <- X
s10 <- readLines(file.path(R, "scripts/ml10_rawscale_main.R"))
eval(parse(text = s10[grep("^r <- fread", s10):grep("^D\\$DKFZ\\$X <- ", s10)]))
eval(parse(text = s10[grep("^ccp <-", s10):(grep("^gps <-", s10) + 2)]))
ex <- list(TCGA = XT, Stockholm = D$Stockholm$X, CamCaP = D$CamCaP$X, DKFZ = D$DKFZ$X)
sc <- fread(file.path(OUT, "ml12_scores_all.tsv"))[cohort %in% CO]
dat <- rbindlist(lapply(CO, function(k) { s <- sc[cohort == k]; X <- ex[[k]][G, s$sample]
    cbind(merge(s, D[[k]]$clin[, .(sample, gg, pT3)], by = "sample", sort = FALSE), as.data.table(t(X))) }))
trunc <- function(d) d[, `:=`(event = as.integer(event == 1 & time <= TRUNC_M), time = pmin(time, TRUNC_M))]
trunc(dat); dat[, gg5 := factor(pmin(gg, 5))]
FEAT <- c("Signature", "GPS", "CCP", G)
coefs <- list()
one <- function(d, f, k, tag = k) {
    d <- copy(d); d[, hi := as.integer(get(f) > median(get(f)))]
    a <- summary(coxph(Surv(time, event) ~ hi, d))$coefficients; lr <- survdiff(Surv(time, event) ~ hi, d)
    has_pT <- sum(!is.na(d$pT3)) > 0.8 * nrow(d); cf <- c("hi", "gg5", if (has_pT) "pT3")
    dc <- d[complete.cases(d[, cf, with = FALSE])]; m <- coxph(as.formula(paste("Surv(time, event) ~", paste(cf, collapse = " + "))), dc)
    ci <- summary(m)$conf.int; cc <- summary(m)$coefficients
    coefs[[paste(tag, f)]] <<- data.table(cohort = tag, feature = f, term = rownames(cc), HR = ci[, 1], lo = ci[, 3], hi = ci[, 4], p = cc[, 5],
                                          n_level = sapply(rownames(cc), function(t) if (t == "hi") sum(dc$hi) else if (t == "pT3") sum(dc$pT3 == 1) else sum(dc$gg5 == sub("gg5", "", t))),
                                          n = nrow(dc), events = sum(dc$event))
    data.table(cohort = tag, feature = f, n = nrow(d), events = sum(d$event), n_high = sum(d$hi), ev_high = sum(d$event[d$hi == 1]), ev_low = sum(d$event[d$hi == 0]),
               HR = exp(a[1, 1]), lo = exp(a[1, 1] - 1.96 * a[1, 3]), hi = exp(a[1, 1] + 1.96 * a[1, 3]), p = a[1, 5], logrank_p = pchisq(lr$chisq, 1, lower.tail = FALSE),
               adj = paste(cf[-1], collapse = " + "), n_adj = nrow(dc), adj_HR = ci["hi", 1], adj_lo = ci["hi", 3], adj_hi = ci["hi", 4], adj_p = cc["hi", 5]) }
st <- rbindlist(lapply(CO, function(k) rbindlist(lapply(FEAT, function(f) one(dat[cohort == k], f, k)))))
fwrite(st, file.path(OUT, "ml21_main_stats.tsv"), sep = "\t")
## check against v7 (ml14, 60 m)
m14 <- fread(file.path(OUT, "ml14_v2_per_cohort_60m.tsv"))
chk <- merge(st[feature %in% c("Signature", "GPS", "CCP"), .(cohort, score = feature, HR, adj_HR)], m14[, .(cohort, score, HR14 = exp(logHR), adj14 = exp(adj_logHR))], by = c("cohort", "score"))
stopifnot(max(abs(chk$HR - chk$HR14)) < 1e-8, max(abs(chk$adj_HR - chk$adj14)) < 1e-8)
## supplementary S1: all TCGA-PRAD
ca <- D$TCGA$clin[sample %in% colnames(XT)]; Xa <- XT[, ca$sample]
ta <- cbind(ca[, .(cohort = "TCGA", sample, time, event, gg, pT3, nonmajor)], data.table(Signature = colSums(Xa[G, ] * W), GPS = as.vector(gps(Xa)),
            CCP = colMeans(Xa[intersect(ccp, rownames(Xa)), ])))
trunc(ta); ta[, gg5 := factor(pmin(gg, 5))]
sa <- rbind(rbindlist(lapply(c("Signature", "GPS", "CCP"), function(f) one(ta, f, "TCGA", "TCGA all"))),
            rbindlist(lapply(c("Signature", "GPS", "CCP"), function(f) one(ta[nonmajor == FALSE], f, "TCGA", "TCGA major only"))),
            rbindlist(lapply(c("Signature", "GPS", "CCP"), function(f) one(ta[nonmajor == TRUE], f, "TCGA", "TCGA non-major"))))
fwrite(sa, file.path(OUT, "ml21_tcga_all_stats.tsv"), sep = "\t")
cf <- rbindlist(coefs); fwrite(cf, file.path(OUT, "ml21_multivariable_coef.tsv"), sep = "\t")
## KM helper (same look as ml12 / ml14, 60 months)
LAB <- c(Signature = "5-gene signature", GPS = "GPS", CCP = "CCP", setNames(paste0(G, " expression"), G))
km <- function(d, f, title, file, ep) { d <- copy(d); d[, grp := factor(ifelse(get(f) > median(get(f)), "High", "Low"), levels = c("Low", "High"))]
    p <- pchisq(survdiff(Surv(time, event) ~ grp, d)$chisq, 1, lower.tail = FALSE); fit <- surv_fit(Surv(time, event) ~ grp, data = d)
    g <- ggsurvplot(fit, data = d, palette = c("#2166AC", "#D6604D"), legend.labs = c("Low", "High"), legend.title = "", risk.table = TRUE, risk.table.height = 0.27,
                    risk.table.fontsize = 3.2, censor.size = 2.5, xlab = "Months", ylab = ep, title = title, ggtheme = theme_bw(11), tables.theme = theme_cleantable(),
                    pval = sprintf("log-rank p = %s", formatC(p, format = "g", digits = 2)), pval.size = 3.6, pval.coord = c(0, 0.08), xlim = c(0, TRUNC_M), break.time.by = 12)
    png(file, width = 1500, height = 1350, res = 230); print(g); dev.off() }
CN <- c(TCGA = "TCGA-PRAD (training)", Stockholm = "Stockholm", CamCaP = "CamCaP", DKFZ = "DKFZ")
for (k in CO) for (g in G) km(dat[cohort == k], g, sprintf("%s (weight %+.3f)  |  %s", g, W[g], CN[k]), file.path(FG, sprintf("km_gene_%s_%s.png", k, g)),
                              if (k == "TCGA") "PFI-free probability" else "BCR-free probability")
for (gp in c("all", "major")) for (f in c("Signature", "GPS", "CCP")) {
    d <- if (gp == "all") ta else ta[nonmajor == FALSE]
    km(d, f, sprintf("%s  |  TCGA-PRAD %s (n %d)", LAB[f], if (gp == "all") "all tumours" else "major only", nrow(d)), file.path(FG, sprintf("km_all_%s_%s.png", gp, f)), "PFI-free probability") }
## forest plots of the multivariable model (signature group + covariates)
tl <- function(t) fifelse(t == "hi", "High vs low risk group", fifelse(t == "pT3", "pT3-4 vs pT2", sub("gg5", "Grade Group ", t) |> paste("vs GG1")))
fp <- function(x, title, file) { x <- copy(x)[, lab := sprintf("%s (n %d)", tl(term), n_level)]
    x[, lab := factor(lab, rev(lab))]
    # a reference level without events (CamCaP, DKFZ: GG1 has 0 events within 60 months) makes the GG coefficients diverge: shown as not estimable
    x[, ne := is.na(HR) | HR > 1e3 | hi > 1e6]
    x[, txt := fifelse(ne, "not estimable (GG1 reference: 0 events)", sprintf("%.2f (%.2f-%.2f)  p %s", HR, lo, hi, formatC(p, format = "g", digits = 2)))]
    x[, `:=`(lo2 = fifelse(ne, NA_real_, pmax(lo, 0.02)), hi2 = fifelse(ne, NA_real_, pmin(hi, 200)), HR = fifelse(ne, NA_real_, HR))]
    g <- ggplot(x, aes(HR, lab)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
        geom_errorbarh(aes(xmin = lo2, xmax = hi2), height = 0.2, na.rm = TRUE, colour = fifelse(x$term == "hi", "#c0392b", "grey30")) +
        geom_point(size = 2.8, colour = fifelse(x$term == "hi", "#c0392b", "grey30"), shape = 15, na.rm = TRUE) +
        geom_text(aes(x = 260, label = txt), hjust = 0, size = 3.1) +
        scale_x_log10(limits = c(0.02, 60000), breaks = c(0.1, 1, 10, 100), labels = c("0.1", "1", "10", "100")) +
        labs(x = "Hazard ratio (log scale; CI truncated at 0.02 and 200)", y = NULL, title = title,
             subtitle = sprintf("Multivariable Cox, n %d, %d events, follow-up truncated at %d months", x$n[1], x$events[1], TRUNC_M)) +
        theme_bw(10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"))
    ggsave(file, g, width = 8.6, height = 1.6 + 0.42 * nrow(x), dpi = 190) }
for (k in CO) fp(cf[cohort == k & feature == "Signature"], sprintf("%s: 5-gene signature group adjusted for clinical factors", CN[k]), file.path(FG, sprintf("forest_%s.png", k)))
fp(cf[cohort == "TCGA all" & feature == "Signature"], "TCGA-PRAD all tumours: 5-gene signature group adjusted for clinical factors", file.path(FG, "forest_tcga_all.png"))
options(width = 230)
print(st[, .(cohort, feature, n, events, HR = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi), lr = signif(logrank_p, 2), adj, adjHR = sprintf("%.2f (%.2f-%.2f)", adj_HR, adj_lo, adj_hi), adj_p = signif(adj_p, 2))])
print(sa[, .(cohort, feature, n, events, HR = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi), lr = signif(logrank_p, 2), adjHR = sprintf("%.2f (%.2f-%.2f)", adj_HR, adj_lo, adj_hi), adj_p = signif(adj_p, 2))])
```

### `scripts/ml22_build_report_v8.py`

*161 lines.*


```python
#!/usr/bin/env python3
"""Report v8 (user request 2026-11-19): main results first, details in the supplementary.
Main: (1) patient selection (fc2 flowchart); (2) the 5-gene signature built in TCGA-PRAD, with per-gene KM and statistics in every cohort;
(3) training cohort: signature vs GPS vs CCP; (4) validation cohorts, each on its own: same comparison; for (3)-(4) only HR high vs low
(95% CI), log-rank p and the multivariable Cox HR (95% CI, p) of the signature, plus forest plots of the multivariable models;
(5) drug-response heatmap of the 15 candidate drugs (dr5).
Supplementary: S1 = the signature applied to ALL TCGA-PRAD primary tumours (ml21); S2-S11 = the full content of report v7, taken from the
saved v7 file (not rebuilt), headings renumbered; S12 = version history notes of v2-v7.
Statistics: results/ml/ml21_main_stats.tsv, ml21_multivariable_coef.tsv, ml21_tcga_all_stats.tsv (scripts/ml21_main_results.R).
Output: non-major-risk-PRAD/report_signature_training_validation_v8.html."""
import base64, csv, re

R = "/mnt/raid5/martinliu/PRAD"
V7 = f"{R}/non-major-risk-PRAD/report_signature_training_validation_v7.html"
OUT = f"{R}/non-major-risk-PRAD/report_signature_training_validation_v8.html"
rd = lambda f: list(csv.DictReader(open(f"{R}/results/{f}"), delimiter="\t"))
v7 = open(V7).read()
CSS = re.search(r"<style>.*?</style>", v7, re.S).group(0)
CSS = CSS.replace("</style>", ".g3{display:grid;grid-template-columns:repeat(auto-fit,minmax(250px,1fr));gap:8px}"
                  ".g2{display:grid;grid-template-columns:repeat(auto-fit,minmax(340px,1fr));gap:8px}.sec-s{border-top:3px double var(--line);margin-top:56px}"
                  "details{margin:8px 0}summary{cursor:pointer;color:var(--accent)}</style>")
st = rd("ml/ml21_main_stats.tsv"); sa = rd("ml/ml21_tcga_all_stats.tsv")
lk = {r["gene"]: r for r in rd("ml/ml7_LOCKED_tpm_signature_genes_tpm10.tsv")}
G = ["FEN1", "RPS6KA4", "PTER", "GHDC", "SLC16A9"]
CO = ["TCGA", "Stockholm", "CamCaP", "DKFZ"]
CN = {"TCGA": "TCGA-PRAD（training，PFI）", "Stockholm": "Stockholm（BCR）", "CamCaP": "CamCaP（BCR）", "DKFZ": "DKFZ（BCR）"}
LAB = {"Signature": "<b>5 基因 signature</b>", "GPS": "GPS", "CCP": "CCP"}
ADJ = {"gg5 + pT3": "GG（1–5）+ pT3", "gg5": "GG（1–5）"}


def img(path, alt=""):
    return f'<figure><img src="data:image/png;base64,{base64.b64encode(open(path, "rb").read()).decode()}" alt="{alt}"></figure>'


def pv(x):
    x = float(x)
    return f"{x:.3f}" if x >= 0.001 else f"{x:.1e}"


ci = lambda h, lo, hi: f"{float(h):.2f} ({float(lo):.2f}–{float(hi):.2f})"
bold = lambda s, p: f"<b>{s}</b>" if float(p) < 0.05 else s


def table(head, rows):
    h = "".join(f"<th>{c}</th>" for c in head)
    return '<div class="tw"><table><tr>' + h + "</tr>" + "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows) + "</table></div>"


HEAD = ["分數", "n／事件", "HR 高 vs 低（95% CI）", "log-rank p", "多變項 Cox：HR（95% CI）", "多變項 p", "校正因子"]


def srow(r, lab):
    return [lab, f'{r["n"]}／{r["events"]}', ci(r["HR"], r["lo"], r["hi"]), bold(pv(r["logrank_p"]), r["logrank_p"]), ci(r["adj_HR"], r["adj_lo"], r["adj_hi"]),
            bold(pv(r["adj_p"]), r["adj_p"]), ADJ.get(r["adj"], r["adj"])]


def cohort_table(k, feats=("Signature", "GPS", "CCP")):
    return table(HEAD, [srow(next(r for r in st if r["cohort"] == k and r["feature"] == f), LAB[f]) for f in feats])


KM = f"{R}/figures/ml/km60"; V8 = f"{R}/figures/ml/v8"
## ---- main sections
gene_rows = []
for g in G:
    for k in CO:
        r = next(x for x in st if x["cohort"] == k and x["feature"] == g)
        gene_rows.append([f"<b>{g}</b>（{float(lk[g]['weight']):+.3f}）" if k == "TCGA" else "", k, f'{r["n"]}／{r["events"]}', ci(r["HR"], r["lo"], r["hi"]),
                          bold(pv(r["logrank_p"]), r["logrank_p"]), ci(r["adj_HR"], r["adj_lo"], r["adj_hi"]), bold(pv(r["adj_p"]), r["adj_p"])])
M1 = f"""<h2 id="m1">1. 病人篩選流程</h2>
<p>TCGA-PRAD 中排除有 NCCN 生物標記導向藥物（HRR 有害變異、MSI-H／dMMR、TMB ≥ 10）或 FDA 腫瘤不分類型標的的腫瘤，得到 non-major-risk 訓練族群 385 人（70 個 PFI 事件；60 個月內 65 個）。每個條件的資料來源以彩色標籤標示；與 NCCN 指引的逐項對照見 <a href="#nccn">S2</a>，詳細方法見 <a href="#methods">S3</a>。Validation cohort（Stockholm、CamCaP、DKFZ）以相同條件在各自可得的 DNA 資料上篩選。</p>
{img(f"{R}/figures/actionability/fc2_tcga_nonmajor_flowchart.png", "Patient selection")}"""
M2 = f"""<h2 id="m2">2. 5 基因 signature 的建立（TCGA-PRAD）</h2>
<p>在 385 位 non-major 病人中，以 log2(TPM + 1)、PFI 為終點，經 stability selection 與 ridge Cox 選出 5 個基因並鎖定權重（方法見 <a href="#methods">S3</a>）。分數 = Σ 權重 × log2 表現量；高低風險以各 cohort 的中位數切分。</p>
{table(["基因", "權重", "方向", "TCGA 中位 log2(TPM+1)"], [[f"<b>{g}</b>", f"{float(lk[g]['weight']):+.3f}", "表現越高風險越高" if float(lk[g]['weight']) > 0 else "表現越高風險越低", f"{float(lk[g]['tcga_median_log2tpm']):.2f}"] for g in G])}
<h3>各基因單獨的預後表現（每個 cohort 分開）</h3>
<p>每個基因以該 cohort 的表現量中位數分高低；HR 為高 vs 低。權重為負的基因（PTER、GHDC、SLC16A9）預期 HR &lt; 1。多變項 Cox 校正因子同下表（TCGA、Stockholm、DKFZ：GG + pT3；CamCaP：GG）。粗體 = p &lt; 0.05。追蹤時間截斷於 60 個月。</p>
{table(["基因（權重）", "Cohort", "n／事件", "HR 高 vs 低（95% CI）", "log-rank p", "多變項 HR（95% CI）", "多變項 p"], gene_rows)}
<h3>TCGA-PRAD 各基因的 KM 曲線</h3>
<div class="g3">{"".join(img(f"{V8}/km_gene_TCGA_{g}.png", g) for g in G)}</div>
<details><summary>Validation cohort 各基因的 KM 曲線（Stockholm、CamCaP、DKFZ，共 15 張）</summary>
{"".join(f"<h4>{k}</h4><div class='g3'>" + "".join(img(f"{V8}/km_gene_{k}_{g}.png", g) for g in G) + "</div>" for k in CO[1:])}</details>"""
M3 = f"""<h2 id="m3">3. Training cohort：與其他方法比較（TCGA-PRAD，n 385）</h2>
<p>三個分數使用相同的 log2(TPM + 1)；GPS、CCP 用各自發表的基因與權重。5 基因 signature 是在這群病人上訓練的，所以它在此的數字是訓練組表現（偏高）。</p>
{cohort_table("TCGA")}
<div class="g3">{"".join(img(f"{KM}/TCGA_{s}.png", s) for s in ("Signature", "GPS", "CCP"))}</div>
<h3>多變項 Cox（signature 分組 + 臨床因子）</h3>
{img(f"{V8}/forest_TCGA.png", "Forest TCGA")}"""
vblocks = ""
for k in CO[1:]:
    vblocks += f"""<h3>{CN[k]}</h3>
{cohort_table(k)}
<div class="g3">{"".join(img(f"{KM}/{k}_{s}.png", s) for s in ("Signature", "GPS", "CCP"))}</div>
{img(f"{V8}/forest_{k}.png", "Forest " + k)}"""
M4 = f"""<h2 id="m4">4. Validation cohorts：與其他方法比較（每個 cohort 分開）</h2>
<p>鎖定的權重直接套用在各 cohort 的原始表現值上（DKFZ log2 TPM；Stockholm、CamCaP 為晶片 log2 值），不做 z-score。三個 cohort 合併的結果見 <a href="#validation">S5</a>。</p>
<div class="note"><b>多變項模型的注意事項：</b>CamCaP 與 DKFZ 的 GG1 在 60 個月內沒有事件，使 Grade Group 的係數無法估計（forest plot 中標為 not estimable），但 signature 分組的 HR 仍可估計；CamCaP 的 pT 幾乎全缺，只校正 GG。這是第三版以來同一個模型，本版未更動。</div>
{vblocks}"""
M5 = f"""<h2 id="m5">5. 藥物反應分析：high-risk 病人的候選藥物</h2>
<p>oncoPredict（GDSC2 IC50、CTRP2 AUC）預測藥物反應，每個 cohort 分開比較 high-risk 與 low-risk；入選條件為至少 3 個 cohort 顯著（cohort 內 FDR &lt; 0.05）且都是 high-risk 預測較敏感、沒有 cohort 反向顯著；依 4 個 cohort 的 Stouffer p 排序。15 個藥物中只有 docetaxel 是攝護腺癌常規治療。排序表與細節見 <a href="#drug">S9</a>。</p>
{img(f"{R}/figures/drug/dr5_core_heatmap.png", "Drug heatmap")}"""
## ---- supplementary S1
s1rows = []
for grp, lab in (("TCGA all", "全部腫瘤"), ("TCGA major only", "只有 major"), ("TCGA non-major", "只有 non-major（= 主結果）")):
    for f in ("Signature", "GPS", "CCP"):
        r = next(x for x in sa if x["cohort"] == grp and x["feature"] == f)
        s1rows.append([lab if f == "Signature" else ""] + srow(r, LAB[f]))
S1 = f"""<h2 id="s1" class="sec-s">S1. 5 基因 signature 套用到全部 TCGA-PRAD</h2>
<p>將鎖定的 signature（以及 GPS、CCP）套用到 TCGA-PRAD 所有有 TPM（01A）與 PFI 的原發腫瘤（n {next(x for x in sa if x['cohort'] == 'TCGA all')['n']}），不論是否為 non-major；高低風險以全部腫瘤的中位數切分；60 個月截斷；多變項 Cox 校正 GG + pT3。另列只有 major 腫瘤（有 NCCN 生物標記或腫瘤不分類型標的）的子群。</p>
{table(["族群"] + HEAD, s1rows)}
<ul>
<li><b>全部腫瘤：</b>signature HR {ci(*[next(x for x in sa if x['cohort'] == 'TCGA all' and x['feature'] == 'Signature')[c] for c in ('HR', 'lo', 'hi')])}，log-rank p {pv(next(x for x in sa if x['cohort'] == 'TCGA all' and x['feature'] == 'Signature')['logrank_p'])}；校正臨床因子後 HR {ci(*[next(x for x in sa if x['cohort'] == 'TCGA all' and x['feature'] == 'Signature')[c] for c in ('adj_HR', 'adj_lo', 'adj_hi')])}，p {pv(next(x for x in sa if x['cohort'] == 'TCGA all' and x['feature'] == 'Signature')['adj_p'])}。GPS、CCP 校正後不顯著。</li>
<li><b>限制：</b>全部腫瘤的 81%（385/475）是訓練用的 non-major 病人，這個結果大部分仍是訓練組表現；只有 major 的子群（n 90、17 事件）是 signature 沒看過的病人，在此 signature 不顯著（HR 1.86，p 0.20），GPS、CCP 未校正時顯著。因此 S1 顯示 signature 在全部 TCGA-PRAD 中仍能分層，但<b>不足以單獨證明適用於 major 病人</b>；需要在不分 non-major 的獨立 cohort 驗證。</li>
</ul>
<h3>全部腫瘤</h3>
<div class="g3">{"".join(img(f"{V8}/km_all_all_{s}.png", s) for s in ("Signature", "GPS", "CCP"))}</div>
{img(f"{V8}/forest_tcga_all.png", "Forest all TCGA")}
<h3>只有 major 腫瘤</h3>
<div class="g3">{"".join(img(f"{V8}/km_all_major_{s}.png", s) for s in ("Signature", "GPS", "CCP"))}</div>"""
## ---- supplementary S2-S11 from v7 (saved file, not rebuilt)
a = v7.index('<h2 id="nccn">'); b = v7.index('<p class="sub">程式')
body = v7[a:b]
ren = [('<h2 id="nccn">NCCN 指引流程與本研究 TCGA 條件對照（第六版新增）', '<h2 id="nccn" class="sec-s">S2. NCCN 指引流程與本研究 TCGA 條件對照'),
       ('<h2 id="methods">1. ', '<h2 id="methods">S3. '), ('<h2 id="training">2. ', '<h2 id="training">S4. '), ('<h2 id="validation">3. ', '<h2 id="validation">S5. '),
       ('<h2 id="psa">4. ', '<h2 id="psa">S6. '), ('<h2 id="cellorigin">5. ', '<h2 id="cellorigin">S7. '), ('<h2 id="liquid">6. ', '<h2 id="liquid">S8. '),
       ('<h2 id="drug">7. ', '<h2 id="drug">S9. '), ('<h2 id="summary">8. ', '<h2 id="summary">S10. '), ('<h2 id="supp">補充結果（Supplementary）：', '<h2 id="supp">S11. ')]
for x, y in ren:
    assert body.count(x) == 1, x
    body = body.replace(x, y)
notes = v7[v7.index("</h1>") + 5: v7.index("<nav")]
notes = re.sub(r'<p class="sub">.*?</p>', "", notes, count=1, flags=re.S)
S12 = f'<h2 id="s12">S12. 版本變更紀錄（第二版至第七版）</h2>{notes}'
nav = """<nav class="card"><b>目錄</b>
<p style="margin:6px 0 2px"><b>主要結果</b></p><ol>
<li><a href="#m1">病人篩選流程</a></li><li><a href="#m2">5 基因 signature 的建立與各基因表現</a></li><li><a href="#m3">Training cohort：與其他方法比較</a></li>
<li><a href="#m4">Validation cohorts：與其他方法比較</a></li><li><a href="#m5">藥物反應分析</a></li></ol>
<p style="margin:10px 0 2px"><b>Supplementary</b></p><ol style="list-style:none;padding-left:4px">
<li><a href="#s1">S1. Signature 套用到全部 TCGA-PRAD</a></li><li><a href="#nccn">S2. NCCN 指引流程對照</a></li><li><a href="#methods">S3. 資料與方法</a></li>
<li><a href="#training">S4. Training 詳細結果</a></li><li><a href="#validation">S5. Validation 詳細結果（含三 cohort 合併）</a></li><li><a href="#psa">S6. PSA</a></li>
<li><a href="#cellorigin">S7. TME 與基因來源細胞</a></li><li><a href="#liquid">S8. 抽血量測可行性</a></li><li><a href="#drug">S9. 候選藥物排序與 PRAD 常規治療</a></li>
<li><a href="#summary">S10. 第七版摘要與限制</a></li><li><a href="#supp">S11. PTEN 正常亞群</a></li><li><a href="#s12">S12. 版本變更紀錄</a></li></ol></nav>"""
html = f"""<!doctype html>
<html lang="zh-Hant"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>5-Gene Signature Report v8</title>{CSS}</head><body><main>
<h1>5 基因預後 signature：training 與 validation 報告（第八版）</h1>
<p class="sub">Non-major risk PRAD biomarker exploration · 2026-11-19 · 主要結果在前，細節在 Supplementary</p>
<div class="note"><b>第八版的變更：</b>重新編排：主要結果集中在前（篩選流程 → signature 建立與各基因表現 → training 比較 → validation 各 cohort 比較 → 藥物反應熱圖），只呈現高低風險 HR（95% CI）、log-rank p 與多變項 Cox 的 signature HR（95% CI）、p。新增：5 個基因各自的 KM 與統計量（每個 cohort）、多變項 Cox 的 forest plot、Supplementary S1（signature 套用到全部 TCGA-PRAD）。第七版的全部內容移到 S2–S11（數值未變，標題重新編號；S2–S11 內文中的「第 n 節」為第七版編號，即 S(n+2)），各版變更紀錄在 S12。</div>
{nav}
{M1}
{M2}
{M3}
{M4}
{M5}
<h2 class="sec-s" style="font-size:1.4rem">Supplementary</h2>
{S1}
{body}
{S12}
<p class="sub">程式：主要結果 <code>scripts/ml21_main_results.R</code>（統計、各基因 KM、forest plot、S1）、<code>scripts/ml22_build_report_v8.py</code>（本報告；S2–S11 取自已存檔的第七版）；KM（signature、GPS、CCP）<code>scripts/ml14_binary_cox_v2.R</code>（TRUNC_M=60）；篩選流程 <code>fc1_tcga_flow_counts.R</code>、<code>fc2_tcga_flowchart.py</code>；藥物 <code>dr5_core_drugs.R</code>。</p>
</main></body></html>"""
open(OUT, "w").write(html)
print(OUT, len(html))
```
