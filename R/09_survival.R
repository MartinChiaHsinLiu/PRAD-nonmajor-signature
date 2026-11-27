#!/usr/bin/env Rscript
# Step 9. Survival analysis, every cohort on its own (TCGA training, Stockholm, CamCaP, DKFZ validation), follow-up truncated at 60 months.
# Features: 5-gene signature, GPS, CCP and each of the 5 signature genes. High vs low = above vs at / below the cohort median.
#   Cox HR high vs low (95% CI, Wald p), log-rank p; multivariable Cox: group + Grade Group 1-5 (factor, GG1 reference) + pT3
#   (CamCaP: Grade Group only, pT is missing for 89 / 90); all coefficients kept for the forest plots. For signature / GPS / CCP also
#   Harrell's C of the continuous score and the C of the clinical model without and with the group.
#   In CamCaP and DKFZ no GG1 tumour has an event within 60 months, so the GG coefficients are not estimable (shown as such); the group
#   HR is estimable.
# Supplementary S1: the signature, GPS and CCP applied to ALL TCGA-PRAD primary tumours with TPM and PFI (non-major + major; median of all
#   tumours), and to the major tumours alone.
# Output: results/tables/survival_per_cohort.tsv, survival_multivariable_coefficients.tsv, survival_tcga_all_tumours.tsv;
#   results/figures/km/*.png (scores, genes, all TCGA), results/figures/forest/*.png.
source("R/00_setup.R")
suppressPackageStartupMessages({ library(survival); library(survminer); library(ggplot2) })
FK <- file.path(FIG, "km"); FF <- file.path(FIG, "forest"); dir.create(FK, showWarnings = FALSE); dir.create(FF, showWarnings = FALSE)
D <- readRDS(file.path(PROC, "analysis_data.rds"))$D
XT <- read_tcga_tpm()
ex <- list(TCGA = XT, Stockholm = D$Stockholm$X, CamCaP = D$CamCaP$X, DKFZ = read_dkfz_tpm())
sc <- fread(file.path(PROC, "scores.tsv"))
dat <- rbindlist(lapply(CO, function(k) { s <- sc[cohort == k]; X <- ex[[k]][G, s$sample]
    cbind(merge(s, D[[k]]$clin[, .(sample, gg, pT3)], by = "sample", sort = FALSE), as.data.table(t(X))) }))
truncate_fu(dat); dat[, gg5 := factor(pmin(gg, 5))]
FEAT <- c("Signature", "GPS", "CCP", G_ORDER)
coefs <- list()
one <- function(d, f, tag) {
    d <- copy(d); d[, hi := as.integer(get(f) > median(get(f)))]
    a <- summary(coxph(Surv(time, event) ~ hi, d))$coefficients; lr <- survdiff(Surv(time, event) ~ hi, d)
    has_pT <- sum(!is.na(d$pT3)) > 0.8 * nrow(d); cf <- c("hi", "gg5", if (has_pT) "pT3")
    dc <- d[complete.cases(d[, cf, with = FALSE])]
    m <- coxph(as.formula(paste("Surv(time, event) ~", paste(cf, collapse = " + "))), dc); m0 <- coxph(as.formula(paste("Surv(time, event) ~", paste(cf[-1], collapse = " + "))), dc)
    ci <- summary(m)$conf.int; cc <- summary(m)$coefficients; hc <- concordance(Surv(time, event) ~ get(f), data = d, reverse = TRUE)
    coefs[[paste(tag, f)]] <<- data.table(cohort = tag, feature = f, term = rownames(cc), HR = ci[, 1], lo = ci[, 3], hi = ci[, 4], p = cc[, 5],
        n_level = sapply(rownames(cc), function(t) if (t == "hi") sum(dc$hi) else if (t == "pT3") sum(dc$pT3 == 1) else sum(dc$gg5 == sub("gg5", "", t))),
        n = nrow(dc), events = sum(dc$event))
    data.table(cohort = tag, feature = f, n = nrow(d), events = sum(d$event), n_high = sum(d$hi), ev_high = sum(d$event[d$hi == 1]), ev_low = sum(d$event[d$hi == 0]),
               HR = exp(a[1, 1]), lo = exp(a[1, 1] - 1.96 * a[1, 3]), hi = exp(a[1, 1] + 1.96 * a[1, 3]), p = a[1, 5],
               logrank_p = pchisq(lr$chisq, 1, lower.tail = FALSE), adj = paste(cf[-1], collapse = " + "), n_adj = nrow(dc),
               adj_HR = ci["hi", 1], adj_lo = ci["hi", 3], adj_hi = ci["hi", 4], adj_p = cc["hi", 5],
               C = hc$concordance, C_se = sqrt(hc$var), C_clin = concordance(m0)$concordance, C_clin_plus = concordance(coxph(as.formula(paste("Surv(time, event) ~", paste(c(cf[-1], "hi"), collapse = " + "))), dc))$concordance) }  # term order as originally fitted (tied linear predictors)
st <- rbindlist(lapply(CO, function(k) rbindlist(lapply(FEAT, function(f) one(dat[cohort == k], f, k)))))
fwrite(st, file.path(TAB, "survival_per_cohort.tsv"), sep = "\t")
## Supplementary S1: all TCGA-PRAD tumours
ca <- D$TCGA$clin[sample %in% colnames(XT)]
ta <- cbind(ca[, .(cohort = "TCGA", sample, time, event, gg, pT3, nonmajor)], as.data.table(lapply(scores(XT[, ca$sample]), as.vector)))
truncate_fu(ta); ta[, gg5 := factor(pmin(gg, 5))]
sa <- rbind(rbindlist(lapply(c("Signature", "GPS", "CCP"), function(f) one(ta, f, "TCGA all"))),
            rbindlist(lapply(c("Signature", "GPS", "CCP"), function(f) one(ta[nonmajor == FALSE], f, "TCGA major only"))),
            rbindlist(lapply(c("Signature", "GPS", "CCP"), function(f) one(ta[nonmajor == TRUE], f, "TCGA non-major"))))
fwrite(sa, file.path(TAB, "survival_tcga_all_tumours.tsv"), sep = "\t")
cf <- rbindlist(coefs)
fwrite(cf, file.path(TAB, "survival_multivariable_coefficients.tsv"), sep = "\t")
## Kaplan-Meier curves
km <- function(d, f, title, file, ep) { d <- copy(d); d[, grp := factor(ifelse(get(f) > median(get(f)), "High", "Low"), levels = c("Low", "High"))]
    p <- pchisq(survdiff(Surv(time, event) ~ grp, d)$chisq, 1, lower.tail = FALSE); fit <- surv_fit(Surv(time, event) ~ grp, data = d)
    g <- ggsurvplot(fit, data = d, palette = c("#2166AC", "#D6604D"), legend.labs = c("Low", "High"), legend.title = "", risk.table = TRUE, risk.table.height = 0.27,
                    risk.table.fontsize = 3.2, censor.size = 2.5, xlab = "Months", ylab = ep, title = title, ggtheme = theme_bw(11), tables.theme = theme_cleantable(),
                    pval = sprintf("log-rank p = %s", formatC(p, format = "g", digits = 2)), pval.size = 3.6, pval.coord = c(0, 0.08), xlim = c(0, TRUNC_M), break.time.by = 12)
    png(file, width = 1500, height = 1350, res = 230); print(g); dev.off() }
EP <- function(k) if (k == "TCGA") "PFI-free probability" else "BCR-free probability"
for (k in CO) {
    for (f in c("Signature", "GPS", "CCP")) km(dat[cohort == k], f, sprintf("%s  |  %s", LAB[f], CNAME[k]), file.path(FK, sprintf("%s_%s.png", k, f)), EP(k))
    for (g in G_ORDER) km(dat[cohort == k], g, sprintf("%s (weight %+.3f)  |  %s", g, W[g], CNAME[k]), file.path(FK, sprintf("gene_%s_%s.png", k, g)), EP(k)) }
for (gp in c("all", "major")) for (f in c("Signature", "GPS", "CCP")) { d <- if (gp == "all") ta else ta[nonmajor == FALSE]
    km(d, f, sprintf("%s  |  TCGA-PRAD %s (n %d)", LAB[f], if (gp == "all") "all tumours" else "major only", nrow(d)), file.path(FK, sprintf("tcga_%s_%s.png", gp, f)), EP("TCGA")) }
## forest plots of the multivariable model (signature group + clinical factors)
tl <- function(t) fifelse(t == "hi", "High vs low risk group", fifelse(t == "pT3", "pT3-4 vs pT2", sub("gg5", "Grade Group ", t) |> paste("vs GG1")))
fp <- function(x, title, file) { x <- copy(x)[, lab := sprintf("%s (n %d)", tl(term), n_level)]
    x[, lab := factor(lab, rev(lab))]
    x[, ne := is.na(HR) | HR > 1e3 | hi > 1e6]  # reference level without events -> diverging coefficients
    x[, txt := fifelse(ne, "not estimable (GG1 reference: 0 events)", sprintf("%.2f (%.2f-%.2f)  p %s", HR, lo, hi, formatC(p, format = "g", digits = 2)))]
    x[, `:=`(lo2 = fifelse(ne, NA_real_, pmax(lo, 0.02)), hi2 = fifelse(ne, NA_real_, pmin(hi, 200)), HR = fifelse(ne, NA_real_, HR))]
    g <- ggplot(x, aes(HR, lab)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
        geom_errorbar(aes(xmin = lo2, xmax = hi2), width = 0.2, orientation = "y", na.rm = TRUE, colour = fifelse(x$term == "hi", "#c0392b", "grey30")) +
        geom_point(size = 2.8, colour = fifelse(x$term == "hi", "#c0392b", "grey30"), shape = 15, na.rm = TRUE) +
        geom_text(aes(x = 260, label = txt), hjust = 0, size = 3.1) +
        scale_x_log10(limits = c(0.02, 60000), breaks = c(0.1, 1, 10, 100), labels = c("0.1", "1", "10", "100")) +
        labs(x = "Hazard ratio (log scale; CI truncated at 0.02 and 200)", y = NULL, title = title,
             subtitle = sprintf("Multivariable Cox, n %d, %d events, follow-up truncated at %d months", x$n[1], x$events[1], TRUNC_M)) +
        theme_bw(10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"))
    ggsave(file, g, width = 8.6, height = 1.6 + 0.42 * nrow(x), dpi = 190) }
for (k in CO) fp(cf[cohort == k & feature == "Signature"], sprintf("%s: 5-gene signature group adjusted for clinical factors", CNAME[k]), file.path(FF, sprintf("forest_%s.png", k)))
fp(cf[cohort == "TCGA all" & feature == "Signature"], "TCGA-PRAD all tumours: 5-gene signature group adjusted for clinical factors", file.path(FF, "forest_tcga_all.png"))
options(width = 230)
print(st[, .(cohort, feature, n, events, HR = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi), lr = signif(logrank_p, 2), adj, adjHR = sprintf("%.2f (%.2f-%.2f)", adj_HR, adj_lo, adj_hi), adj_p = signif(adj_p, 2))])
print(sa[, .(cohort, feature, n, events, HR = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi), lr = signif(logrank_p, 2), adjHR = sprintf("%.2f (%.2f-%.2f)", adj_HR, adj_lo, adj_hi), adj_p = signif(adj_p, 2))])
