#!/usr/bin/env Rscript
# Step 10. Is the signature only a surrogate of PSA? Patients with pre-operative PSA, every cohort on its own, follow-up truncated at 60 months,
# risk groups as in step 9 (signature > cohort median = high).
#   PSA by group: median (IQR), Wilcoxon p, Cliff's delta, mean (SD) of log2(PSA) and Welch t-test on log2(PSA); Grade-Group-adjusted rank
#   regression p (rank(PSA) ~ group + GG). Spearman rho of each continuous score (signature, GPS, CCP) with log2(PSA + 1).
#   Cox: group alone; group + log2(PSA + 1); PSA alone; Harrell C of the PSA model and of PSA + group.
# TCGA PSA = PREOPERATIVE_PSA of cBioPortal prad_tcga_pub (subset of patients).
# Output: results/tables/psa_per_cohort.tsv.
source("R/00_setup.R")
suppressPackageStartupMessages({ library(survival) })
D <- readRDS(file.path(PROC, "analysis_data.rds"))$D
al <- fread(file.path(PROC, "scores.tsv")); al[, hi := as.integer(Signature > median(Signature)), by = cohort]; truncate_fu(al)
cliff <- function(x, y) mean(sign(outer(x, y, "-")))
sp <- function(a, b) suppressWarnings(cor.test(a, b, method = "spearman"))
per <- rbindlist(lapply(CO, function(k) {
    a <- merge(al[cohort == k, .(sample, Signature, GPS, CCP, hi, time, event)], D[[k]]$clin[, .(sample, gg, lpsa)], by = "sample")
    d <- a[!is.na(lpsa)]; d[, psa := 2^lpsa - 1]; h <- d[hi == 1, psa]; l <- d[hi == 0, psa]; dg <- d[!is.na(gg)]
    ap <- summary(lm(rank(psa) ~ hi + factor(pmin(gg, 5)), dg))$coefficients["hi", 4]
    m1 <- summary(coxph(Surv(time, event) ~ hi, d))$coefficients; m2 <- coxph(Surv(time, event) ~ hi + lpsa, d); s2 <- summary(m2)$coefficients
    m0 <- coxph(Surv(time, event) ~ lpsa, d); s0 <- summary(m0)$coefficients
    data.table(cohort = k, n_total = nrow(a), n = nrow(d), events = sum(d$event), n_high = length(h), n_low = length(l),
               psa_med_high = median(h), psa_q1_high = quantile(h, 0.25), psa_q3_high = quantile(h, 0.75),
               psa_med_low = median(l), psa_q1_low = quantile(l, 0.25), psa_q3_low = quantile(l, 0.75), psa_wilcox_p = wilcox.test(h, l, exact = FALSE)$p.value,
               lpsa_mean_high = mean(log2(h)), lpsa_sd_high = sd(log2(h)), lpsa_mean_low = mean(log2(l)), lpsa_sd_low = sd(log2(l)),
               lpsa_t = t.test(log2(h), log2(l))$statistic, lpsa_t_p = t.test(log2(h), log2(l))$p.value, psa_cliff = cliff(h, l), psa_gg_adj_p = ap,
               rho = sp(d$Signature, d$lpsa)$estimate, rho_p = sp(d$Signature, d$lpsa)$p.value, rho_GPS = sp(d$GPS, d$lpsa)$estimate,
               rho_GPS_p = sp(d$GPS, d$lpsa)$p.value, rho_CCP = sp(d$CCP, d$lpsa)$estimate, rho_CCP_p = sp(d$CCP, d$lpsa)$p.value,
               HR = exp(m1[1, 1]), p = m1[1, 5], adj_HR = exp(s2["hi", 1]), adj_lo = exp(s2["hi", 1] - 1.96 * s2["hi", 3]), adj_hi = exp(s2["hi", 1] + 1.96 * s2["hi", 3]),
               adj_p = s2["hi", 5], psa_HR_alone = exp(s0[1, 1]), psa_p_alone = s0[1, 5], psa_HR_adj = exp(s2["lpsa", 1]), psa_p_adj = s2["lpsa", 5],
               C_psa = concordance(m0)$concordance, C_psa_group = concordance(m2)$concordance) }))
fwrite(per, file.path(TAB, "psa_per_cohort.tsv"), sep = "\t"); options(width = 250); print(per, digits = 3)
