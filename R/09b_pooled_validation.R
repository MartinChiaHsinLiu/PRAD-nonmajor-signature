#!/usr/bin/env Rscript
# Step 9b. Pooled validation (Stockholm, CamCaP, DKFZ), for the 5-gene signature, GPS and CCP (TCGA training is never pooled with
# validation). This is the source of the headline "validation pooled" numbers quoted in the report (Sections 3-4, S4-S5, S10) and
# was missing from step 9: step 9 reports every cohort on its own but never combines them. Follow-up truncated at 60 months, high vs
# low = above vs at/below each cohort's own median, same values as step 9 (no z-scores).
#   Per cohort and score (prerequisite for pooling): logHR and SE of a univariable Cox (group only) and of the group term in the
#   step-9 multivariable model (group + Grade Group + pT3; CamCaP: Grade Group only), and Harrell's C of the continuous score.
#   Pooled: random-effects (REML, metafor::rma) meta-analysis of the group log-HR (unadjusted and adjusted); a cohort-stratified Cox
#   model (Surv ~ group + strata(cohort)) and a cohort-stratified log-rank test on the same pooled patients; inverse-variance pooled
#   C-index.
#   Head-to-head: the 5-gene signature and GPS (or CCP) group in the same Cox model, per cohort, pooled by REML; the C-index
#   difference of the two continuous scores by 1,000 paired bootstrap resamples per cohort (same resample for both scores),
#   inverse-variance pooled.
#   Pooled KM: all three validation cohorts' patients, grouped by their own cohort's median, one curve per score; log-rank
#   stratified by cohort.
# Output: results/tables/survival_pooled_validation.tsv, survival_pairwise_validation.tsv; results/figures/km/Pooled3_<score>.png.
source("R/00_setup.R")
suppressPackageStartupMessages({ library(survival); library(survminer); library(metafor) })
set.seed(20261112)
D <- readRDS(file.path(PROC, "analysis_data.rds"))$D
XT <- read_tcga_tpm()
ex <- list(TCGA = XT, Stockholm = D$Stockholm$X, CamCaP = D$CamCaP$X, DKFZ = read_dkfz_tpm())
sc <- fread(file.path(PROC, "scores.tsv"))
dat <- rbindlist(lapply(CO, function(k) { s <- sc[cohort == k]; X <- ex[[k]][G, s$sample]
    cbind(merge(s, D[[k]]$clin[, .(sample, gg, pT3)], by = "sample", sort = FALSE), as.data.table(t(X))) }))
truncate_fu(dat); dat[, gg5 := factor(pmin(gg, 5))]
SC <- c("Signature", "GPS", "CCP")
for (s in SC) dat[, paste0(s, "_hi") := as.integer(get(s) > median(get(s))), by = cohort]
hc <- function(d, s) concordance(Surv(time, event) ~ get(s), data = d, reverse = TRUE)

## per-cohort logHR / SE (TCGA kept as a reference row; never pooled into validation)
per <- rbindlist(lapply(CO, function(k) { d <- dat[cohort == k]; has_pT <- sum(!is.na(d$pT3)) > 0.8 * nrow(d); cf <- if (has_pT) "gg5 + pT3" else "gg5"
    rbindlist(lapply(SC, function(s) { x <- paste0(s, "_hi")
        a <- summary(coxph(as.formula(paste("Surv(time, event) ~", x)), d))$coefficients
        dc <- d[complete.cases(d[, c("gg5", if (has_pT) "pT3"), with = FALSE])]
        m1 <- coxph(as.formula(paste("Surv(time, event) ~", cf, "+", x)), dc); am <- summary(m1)$coefficients[x, ]
        cc <- hc(d, s)
        data.table(cohort = k, score = s, n = nrow(d), events = sum(d$event), n_high = sum(d[[x]]), ev_high = sum(d$event[d[[x]] == 1]),
                   n_low = sum(1 - d[[x]]), ev_low = sum(d$event[d[[x]] == 0]), logHR = a[1, 1], se = a[1, 3], p = a[1, 5],
                   adj = cf, adj_logHR = am[["coef"]], adj_se = am[["se(coef)"]], adj_p = am[["Pr(>|z|)"]],
                   C = cc$concordance, C_se = sqrt(cc$var)) })) }))

## pooled validation (Stockholm, CamCaP, DKFZ)
v <- dat[cohort %in% VC]
pool <- rbindlist(lapply(SC, function(s) { x <- per[cohort %in% VC & score == s]; xh <- paste0(s, "_hi")
    m1 <- rma(yi = x$logHR, sei = x$se, method = "REML"); m2 <- rma(yi = x$adj_logHR, sei = x$adj_se, method = "REML")
    st <- summary(coxph(as.formula(paste("Surv(time, event) ~", xh, "+ strata(cohort)")), v))$coefficients
    lr <- survdiff(as.formula(paste("Surv(time, event) ~", xh, "+ strata(cohort)")), v); wc <- 1 / x$C_se^2
    data.table(score = s, n = sum(x$n), events = sum(x$events), n_high = sum(x$n_high), ev_high = sum(x$ev_high),
               n_low = sum(x$n_low), ev_low = sum(x$ev_low), HR = exp(m1$b[1]), lo = exp(m1$ci.lb), hi = exp(m1$ci.ub),
               p = m1$pval, I2 = m1$I2, HR_strat = exp(st[1, 1]), lo_strat = exp(st[1, 1] - 1.96 * st[1, 3]),
               hi_strat = exp(st[1, 1] + 1.96 * st[1, 3]), p_strat = st[1, 5], logrank_p = pchisq(lr$chisq, 1, lower.tail = FALSE),
               adj_HR = exp(m2$b[1]), adj_lo = exp(m2$ci.lb), adj_hi = exp(m2$ci.ub), adj_p = m2$pval,
               C = sum(wc * x$C) / sum(wc), C_se = sqrt(1 / sum(wc)), I2_adj = m2$I2) }))
fwrite(rbind(per, pool, fill = TRUE), file.path(TAB, "survival_pooled_validation.tsv"), sep = "\t")

## head-to-head vs GPS / CCP (pooled across the 3 validation cohorts)
pair <- rbindlist(lapply(c("GPS", "CCP"), function(cn) { r <- rbindlist(lapply(VC, function(k) { d <- dat[cohort == k]
        jm <- summary(coxph(as.formula(paste0("Surv(time, event) ~ Signature_hi + ", cn, "_hi")), d))$coefficients
        B <- replicate(1000, sample(nrow(d), replace = TRUE))
        db <- apply(B, 2, function(i) hc(d[i], "Signature")$concordance - hc(d[i], cn)$concordance)
        data.table(cohort = k, sig_logHR = jm[1, 1], sig_se = jm[1, 3], cmp_logHR = jm[2, 1], cmp_se = jm[2, 3],
                   dC = hc(d, "Signature")$concordance - hc(d, cn)$concordance, dC_se = sd(db)) }))
    a <- rma(yi = r$sig_logHR, sei = r$sig_se, method = "REML"); b <- rma(yi = r$cmp_logHR, sei = r$cmp_se, method = "REML")
    w <- 1 / r$dC_se^2; dd <- sum(w * r$dC) / sum(w); se <- sqrt(1 / sum(w))
    data.table(comparator = cn, sig_HR_joint = exp(a$b[1]), sig_p_joint = a$pval, cmp_HR_joint = exp(b$b[1]), cmp_p_joint = b$pval,
               dC = dd, dC_lo = dd - 1.96 * se, dC_hi = dd + 1.96 * se, dC_p = 2 * pnorm(-abs(dd / se))) }))
fwrite(pair, file.path(TAB, "survival_pairwise_validation.tsv"), sep = "\t")

## pooled KM (Stockholm + CamCaP + DKFZ), patients grouped by their own cohort's median, log-rank stratified by cohort
FK <- file.path(FIG, "km"); dir.create(FK, showWarnings = FALSE, recursive = TRUE)
km_pooled <- function(d, f) { d <- copy(d); d[, grp := factor(ifelse(get(f) > median(get(f)), "High", "Low")), by = cohort]
    d[, grp := factor(grp, levels = c("Low", "High"))]
    p <- pchisq(survdiff(Surv(time, event) ~ grp + strata(cohort), d)$chisq, 1, lower.tail = FALSE); fit <- surv_fit(Surv(time, event) ~ grp, data = d)
    g <- ggsurvplot(fit, data = d, palette = c("#2166AC", "#D6604D"), legend.labs = c("Low", "High"), legend.title = "", risk.table = TRUE,
                    risk.table.height = 0.27, risk.table.fontsize = 3.2, censor.size = 2.5, xlab = "Months", ylab = "BCR-free probability",
                    title = sprintf("%s  |  Pooled validation (Stockholm + CamCaP + DKFZ)", LAB[f]), ggtheme = theme_bw(11), tables.theme = theme_cleantable(),
                    pval = sprintf("log-rank p = %s (stratified)", formatC(p, format = "g", digits = 2)), pval.size = 3.6, pval.coord = c(0, 0.08),
                    xlim = c(0, TRUNC_M), break.time.by = 12)
    png(file.path(FK, sprintf("Pooled3_%s.png", f)), width = 1500, height = 1350, res = 230); print(g); dev.off() }
for (f in SC) km_pooled(v, f)
options(width = 230)
print(pool[, .(score, n, events, HR = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi), p = signif(p, 2), I2 = round(I2, 0),
               HR_strat = round(HR_strat, 2), logrank_p = signif(logrank_p, 2), adj_HR = sprintf("%.2f (%.2f-%.2f)", adj_HR, adj_lo, adj_hi),
               adj_p = signif(adj_p, 2), C = round(C, 3))])
print(pair, digits = 3)
