#!/usr/bin/env Rscript
# Step 20. Supplementary S13: does the 5-gene signature add prognostic information over GPS / CCP? Each cohort on its own (TCGA
# training, Stockholm, CamCaP, DKFZ; not pooled), 60-month truncation, high vs low = above vs at/below the cohort median
# (scores.tsv, no z-scores). Nested Cox models, base = comparator(s), full = base + signature group:
#   GPS | CCP | GPS + CCP | Clinical + GPS + CCP (clinical = Grade Group 1-5 factor + pT3; CamCaP: Grade Group only).
# Per model: signature HR (95% CI, Wald p) adjusted for the base, likelihood-ratio test of adding the signature, Harrell's C of the
# base and full model and the bootstrap (1,000 resamples) 95% CI of the gain in C. Reverse check: LR p of adding GPS / CCP to a
# signature-only model.
# Output: results/tables/incremental_value.tsv; results/figures/incremental_value.png.
source("R/00_setup.R")
suppressPackageStartupMessages({ library(survival); library(ggplot2); library(patchwork) })
NB <- 1000; set.seed(20261127)
D <- readRDS(file.path(PROC, "analysis_data.rds"))$D
sc <- fread(file.path(PROC, "scores.tsv"))
dat <- rbindlist(lapply(CO, function(k) merge(sc[cohort == k], D[[k]]$clin[, .(sample, gg, pT3)], by = "sample", sort = FALSE)))
truncate_fu(dat); dat[, gg5 := factor(pmin(gg, 5))]
for (s in c("Signature", "GPS", "CCP")) dat[, paste0(s, "_hi") := as.integer(get(s) > median(get(s))), by = cohort]
fit <- function(d, v) suppressWarnings(coxph(as.formula(paste("Surv(time, event) ~", paste(v, collapse = " + "))), d))
cidx <- function(m) unname(m$concordance["concordance"])
BASES <- list("GPS" = "GPS_hi", "CCP" = "CCP_hi", "GPS + CCP" = c("GPS_hi", "CCP_hi"), "Clinical + GPS + CCP" = c("CLIN", "GPS_hi", "CCP_hi"))
res <- rbindlist(lapply(CO, function(k) {
    d0 <- dat[cohort == k]; clin <- if (sum(!is.na(d0$pT3)) > 0.8 * nrow(d0)) c("gg5", "pT3") else "gg5"
    rbindlist(lapply(names(BASES), function(bn) {
        b <- unlist(lapply(BASES[[bn]], function(x) if (x == "CLIN") clin else x)); f <- c(b, "Signature_hi")
        d <- d0[complete.cases(d0[, f, with = FALSE])]
        m0 <- fit(d, b); m1 <- fit(d, f); s1 <- summary(m1)
        lr <- 2 * (m1$loglik[2] - m0$loglik[2]); df <- length(coef(m1)) - length(coef(m0))
        rev <- setdiff(b, clin); mr0 <- fit(d, c(intersect(b, clin), "Signature_hi")); lr_r <- 2 * (m1$loglik[2] - mr0$loglik[2])
        bt <- replicate(NB, { i <- sample(nrow(d), replace = TRUE); di <- d[i]
            if (sum(di$event) < 2) return(NA_real_)
            tryCatch(cidx(fit(di, f)) - cidx(fit(di, b)), error = function(e) NA_real_) })
        data.table(cohort = k, base = bn, adjusted_for = paste(b, collapse = " + "), n = nrow(d), events = sum(d$event),
                   sig_HR = s1$conf.int["Signature_hi", 1], sig_lo = s1$conf.int["Signature_hi", 3], sig_hi = s1$conf.int["Signature_hi", 4],
                   sig_p = s1$coefficients["Signature_hi", 5], LR_chisq = lr, LR_p = pchisq(lr, df, lower.tail = FALSE),
                   C_base = cidx(m0), C_full = cidx(m1), dC = cidx(m1) - cidx(m0),
                   dC_lo = quantile(bt, 0.025, na.rm = TRUE), dC_hi = quantile(bt, 0.975, na.rm = TRUE), n_boot = sum(!is.na(bt)),
                   reverse_LR_p = pchisq(lr_r, length(rev), lower.tail = FALSE)) })) }))
fwrite(res, file.path(TAB, "incremental_value.tsv"), sep = "\t")
options(width = 220); print(res[, .(cohort, base, n, events, sig_HR, sig_p, LR_p, C_base, C_full, dC, dC_lo, dC_hi, reverse_LR_p)], digits = 3)
## figure: A signature HR adjusted for each base; B Delta C-index
res[, base := factor(base, levels = rev(names(BASES)))]; res[, cohort := factor(cohort, levels = CO)]
pa <- ggplot(res, aes(sig_HR, base)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
    geom_errorbar(aes(xmin = sig_lo, xmax = sig_hi), width = 0.2, orientation = "y") + geom_point(aes(colour = sig_p < 0.05), size = 2.6) +
    geom_text(aes(label = sprintf("%.2f, p %s", sig_HR, ifelse(sig_p < 0.001, sprintf("%.1e", sig_p), sprintf("%.3f", sig_p)))), vjust = -0.9, size = 3) +
    scale_x_log10() + scale_colour_manual(values = c(`TRUE` = "#b2182b", `FALSE` = "grey45"), labels = c(`TRUE` = "p < 0.05", `FALSE` = "p >= 0.05"), name = NULL) +
    facet_wrap(~cohort, nrow = 1) + labs(x = "Signature HR, high vs low (95% CI)", y = "Adjusted for",
    title = "A. Signature HR after adjustment for GPS / CCP (and clinical factors)") + theme_bw(base_size = 11) + theme(legend.position = "top")
pb <- ggplot(res, aes(dC, base)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    geom_errorbar(aes(xmin = dC_lo, xmax = dC_hi), width = 0.2, orientation = "y") + geom_point(aes(colour = dC_lo > 0), size = 2.6) +
    geom_text(aes(label = sprintf("%.3f -> %.3f", C_base, C_full)), vjust = -0.9, size = 3) +
    scale_colour_manual(values = c(`TRUE` = "#b2182b", `FALSE` = "grey45"), labels = c(`TRUE` = "95% CI > 0", `FALSE` = "95% CI includes 0"), name = NULL) +
    facet_wrap(~cohort, nrow = 1) + labs(x = "Delta C-index when the signature is added (bootstrap 95% CI); label = C base -> C with signature", y = "Base model",
    title = "B. Gain in C-index from adding the signature") + theme_bw(base_size = 11) + theme(legend.position = "top")
ggsave(file.path(FIG, "incremental_value.png"), (pa / pb) + plot_annotation(caption = "Each cohort on its own; 60-month follow-up; Cox models; TCGA = training cohort (apparent, optimistic). Clinical = Grade Group (1-5) + pT3; CamCaP: Grade Group only."),
       width = 14, height = 9, dpi = 150, bg = "white")
