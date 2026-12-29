#!/usr/bin/env Rscript
# Step 19. Supplementary S11: PTEN-intact subgroup. PTEN loss now has its own biomarker-matched drug (capivasertib + abiraterone,
# FDA 2026-06-12), so this checks whether the 5-gene signature still works after removing PTEN-loss tumours from the main non-major
# set. PTEN loss is called with exactly the rules steps 4-5 use for the NCCN HRR / MMR genes, applied to PTEN alone (no new rule):
#   TCGA: deleterious mutation (truncating, hotspot, or ClinVar pathogenic / likely pathogenic) or GISTIC2 deep deletion (-2).
#   Stockholm, CamCaP: the same TCGA-calibrated array deep-deletion threshold as step 5 (threshold x platform factor from PTEN,
#     NKX3-1, CHD1 quantiles), confirmed by PTEN's own mRNA (z <= -1 within the cohort). CN-only calls kept as a sensitivity count.
#   DKFZ: truncating or hotspot mutation only (no reliable CN call available, as step 5).
# PTEN-intact = main non-major (steps 4-5) AND no PTEN loss. The locked signature, GPS and CCP (scores.tsv) are re-evaluated in this
# subgroup with the same method as step 9b: per cohort (HR high vs low, log-rank, HR adjusted for Grade Group + pT3, Harrell C) and
# pooled across Stockholm / CamCaP / DKFZ (REML, cohort-stratified Cox, inverse-variance C, head-to-head vs GPS / CCP).
# Output: results/tables/pten_calls.tsv, pten_summary.tsv, pten_subgroup_scores.tsv, pten_subgroup_per_cohort.tsv,
#   pten_subgroup_pooled.tsv, pten_subgroup_pairwise.tsv; results/figures/km/pten/<cohort>_<score>.png.
source("R/00_setup.R")
suppressPackageStartupMessages({ library(survival); library(survminer); library(metafor)
    library(GenomicRanges); library(TxDb.Hsapiens.UCSC.hg19.knownGene); library(org.Hs.eg.db) })
set.seed(20261112)
D <- readRDS(file.path(PROC, "analysis_data.rds"))$D
PB <- file.path(PROC, "cohorts")
trunc_cl <- c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Nonstop_Mutation", "Translation_Start_Site")

## ---- PTEN loss calls ----
## TCGA: deleterious mutation or GISTIC2 -2, on the tumour set step 4 already classified (mutation + CNA data available)
TD <- file.path(CB, "prad_tcga_pan_can_atlas_2018")
smp <- fread(file.path(TAB, "nonmajor_tcga_calls.tsv"))$sample
cn_t <- fread(file.path(TD, "data_cna.txt")); p <- unlist(cn_t[Hugo_Symbol == "PTEN", smp, with = FALSE])
mu_t <- fread(file.path(TD, "data_mutations.txt"), select = c("Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode", "Hotspot", "CLIN_SIG"))
mu_t <- mu_t[Hugo_Symbol == "PTEN" & (Variant_Classification %in% trunc_cl | Hotspot == 1 |
         (grepl("pathogenic", CLIN_SIG, ignore.case = TRUE) & !grepl("conflicting|benign", CLIN_SIG, ignore.case = TRUE)))]
t1 <- data.table(sample = substr(smp, 1, 12), del = p[smp] == -2, mut = smp %in% mu_t$Tumor_Sample_Barcode)
t1 <- t1[!duplicated(sample)]  # one row per patient (defensive; step 4's sample set is already one tumour per patient)
calls <- list(TCGA = t1[, .(cohort = "TCGA", sample, pten_loss = del | mut,
                            how = fifelse(del & mut, "mut+del", fifelse(del, "deep_del", fifelse(mut, "mut", ""))))])

## Stockholm, CamCaP: same calibration as step 5 (gene CN function, TCGA threshold, platform factor), applied to PTEN;
## own-gene mRNA (not the NCCN22 panel z-matrix of step 5, since PTEN is not in that panel)
calg <- c("PTEN", "NKX3-1", "CHD1", "RB1", "TP53", "CDKN1B", "MAP3K7")
txg <- suppressMessages(genes(TxDb.Hsapiens.UCSC.hg19.knownGene)); txg$symbol <- suppressMessages(mapIds(org.Hs.eg.db, txg$gene_id, "SYMBOL", "ENTREZID"))
gr <- txg[txg$symbol %in% c(NCCN22, calg) & seqnames(txg) %in% paste0("chr", 1:22)]; seqlevels(gr) <- sub("chr", "", seqlevels(gr))
genecn <- function(seg) { s <- GRanges(as.character(seg$chrom), IRanges(seg$loc.start, seg$loc.end), id = seg$ID, v = seg$seg.mean)
    ov <- findOverlaps(gr, s); w <- width(pintersect(gr[queryHits(ov)], s[subjectHits(ov)]))
    data.table(gene = gr$symbol[queryHits(ov)], ID = s$id[subjectHits(ov)], v = s$v[subjectHits(ov)], w = w)[, .(cn = sum(v * w) / sum(w)), by = .(gene, ID)] }
tc <- genecn(fread(file.path(TD, "data_cna_hg19.seg")))
gi <- melt(fread(file.path(TD, "data_cna.txt"))[Hugo_Symbol %in% c(NCCN22, calg), -2], id.vars = "Hugo_Symbol", variable.name = "ID", value.name = "gistic")
tc <- merge(tc, gi[, .(gene = Hugo_Symbol, ID = as.character(ID), gistic)], by = c("gene", "ID"))
ts <- seq(-1.5, -0.1, by = 0.01)
t0 <- ts[which.max(sapply(ts, function(t) mean(tc[gistic == -2, cn] <= t) + mean(tc[gistic == -1, cn] > t) - 1))]
SEGS <- Sys.getenv("PRAD_SEGMENTS", "paper")
segf <- function(k) if (SEGS == "paper") file.path(ROOT, "copy_number", sprintf("%s_segments_paper.tsv", k)) else file.path(PROC, "cn", sprintf("%s_segments.tsv", k))
sk <- readRDS(file.path(PB, "Stockholm.rds")); seg_s <- fread(segf("stockholm"))
cc <- readRDS(file.path(PB, "CamCaP.rds")); seg_c <- fread(segf("camcap"))
ph <- fread(file.path(PB, "GSE70770_GPL10558_pheno.tsv"))[, .(sample = gsm, pid = sub(".*_", "", title))]
map_c <- merge(cc$clin[, .(sample)], ph, by = "sample")[pid %in% seg_c$ID & !grepl("^(ALCaP|ARM|NS)", pid), .(ID = pid, sample)]
co <- list(Stockholm = list(seg = seg_s, map = sk$clin[patient %in% seg_s$ID, .(ID = patient, sample)], o = sk),
           CamCaP = list(seg = seg_c, map = map_c, o = cc))
qs <- c(0.05, 0.10); sens <- list()
for (k in names(co)) {
    x <- genecn(co[[k]]$seg[ID %in% co[[k]]$map$ID])
    fr <- unlist(lapply(c("PTEN", "NKX3-1", "CHD1"), function(g) { a <- quantile(tc[gene == g, cn], qs); b <- quantile(x[gene == g, cn], qs); (b / a)[a < -0.2] }))
    th <- t0 * median(fr)
    o <- co[[k]]$o; z <- (o$expr["PTEN", ] - mean(o$expr["PTEN", ])) / sd(o$expr["PTEN", ])
    m <- merge(co[[k]]$map, x[gene == "PTEN", .(ID, cn)], by = "ID", all.x = TRUE)[sample %in% names(z)]
    m[, `:=`(cn_call = !is.na(cn) & cn <= th, z = z[sample])]
    calls[[k]] <- m[, .(cohort = k, sample, pten_loss = cn_call & z <= -1, how = fifelse(cn_call & z <= -1, "deep_del+mRNA", ""))]
    sens[[k]] <- data.table(cohort = k, threshold = round(th, 3), cn_only = sum(m$cn_call), cn_and_mRNA = sum(m$cn_call & m$z <= -1))
}
## DKFZ: mutations only
dm <- fread(file.path(CB, "prostate_dkfz_2018", "data_mutations.txt"), skip = "Hugo_Symbol")
dm <- dm[Hugo_Symbol == "PTEN" & (Variant_Classification %in% trunc_cl | (!is.na(Hotspot) & Hotspot == 1))]
ds <- D$DKFZ$clin$sample
calls$DKFZ <- data.table(cohort = "DKFZ", sample = ds, pten_loss = ds %in% dm$Tumor_Sample_Barcode, how = fifelse(ds %in% dm$Tumor_Sample_Barcode, "mut", ""))
sens$DKFZ <- data.table(cohort = "DKFZ", threshold = NA_real_, cn_only = NA_integer_, cn_and_mRNA = NA_integer_)
al <- rbindlist(calls); fwrite(al, file.path(TAB, "pten_calls.tsv"), sep = "\t")

## summary within each cohort's main non-major set used for scoring (step 8's scores.tsv; for TCGA this also restricts to
## tumours with 01A TPM, as the main analysis does -- step 4-5's `nonmajor` alone is not yet TPM-restricted)
sc <- fread(file.path(PROC, "scores.tsv"))
sm <- rbindlist(lapply(CO, function(k) { cl <- D[[k]]$clin[nonmajor == TRUE & sample %in% sc[cohort == k, sample]]
    d <- merge(cl, al[cohort == k], by = "sample", all.x = TRUE); stopifnot(!anyNA(d$pten_loss))
    data.table(cohort = k, nonmajor = nrow(d), events = sum(d$event), pten_loss = sum(d$pten_loss), pten_loss_events = sum(d$event[d$pten_loss]),
               branch_n = sum(!d$pten_loss), branch_events = sum(d$event[!d$pten_loss]),
               pten_rule = c(TCGA = "mutation or GISTIC2 -2", Stockholm = "array deep deletion + mRNA",
                             CamCaP = "array deep deletion + mRNA", DKFZ = "mutation only")[k]) }))
sm <- merge(sm, rbindlist(sens), by = "cohort", all.x = TRUE)
fwrite(sm, file.path(TAB, "pten_summary.tsv"), sep = "\t"); print(sm)

## ---- re-evaluate Signature / GPS / CCP in the PTEN-intact subgroup ----
al2 <- rbindlist(lapply(CO, function(k) { cl <- D[[k]]$clin[nonmajor == TRUE]; cl <- cl[!sample %in% al[cohort == k & pten_loss == TRUE, sample]]
    merge(sc[cohort == k], cl[, .(sample, gg, pT3)], by = "sample") }))
fwrite(al2, file.path(TAB, "pten_subgroup_scores.tsv"), sep = "\t")
truncate_fu(al2); al2[, gg5 := factor(pmin(gg, 5))]
SC <- c("Signature", "GPS", "CCP")
for (s in SC) al2[, paste0(s, "_hi") := as.integer(get(s) > median(get(s))), by = cohort]
hc <- function(d, s) concordance(Surv(time, event) ~ get(s), data = d, reverse = TRUE)
per <- rbindlist(lapply(CO, function(k) { d <- al2[cohort == k]; has_pT <- sum(!is.na(d$pT3)) > 0.8 * nrow(d); cf <- if (has_pT) "gg5 + pT3" else "gg5"
    rbindlist(lapply(SC, function(s) { x <- paste0(s, "_hi")
        a <- summary(coxph(as.formula(paste("Surv(time, event) ~", x)), d))$coefficients; lr <- survdiff(as.formula(paste("Surv(time, event) ~", x)), d)
        dc <- d[complete.cases(d[, c("gg5", if (has_pT) "pT3"), with = FALSE])]
        m1 <- coxph(as.formula(paste("Surv(time, event) ~", cf, "+", x)), dc); am <- summary(m1)$coefficients[x, ]; cc <- hc(d, s)
        data.table(cohort = k, score = s, n = nrow(d), events = sum(d$event), n_high = sum(d[[x]]), ev_high = sum(d$event[d[[x]] == 1]),
                   n_low = sum(1 - d[[x]]), ev_low = sum(d$event[d[[x]] == 0]), logHR = a[1, 1], se = a[1, 3], p = a[1, 5],
                   logrank_p = pchisq(lr$chisq, 1, lower.tail = FALSE), adj = cf, n_adj = nrow(dc), adj_logHR = am[["coef"]], adj_se = am[["se(coef)"]],
                   adj_p = am[["Pr(>|z|)"]], C = cc$concordance, C_se = sqrt(cc$var)) })) }))
fwrite(per, file.path(TAB, "pten_subgroup_per_cohort.tsv"), sep = "\t")
v <- al2[cohort %in% VC]
pool <- rbindlist(lapply(SC, function(s) { x <- per[cohort %in% VC & score == s]; xh <- paste0(s, "_hi")
    m1 <- rma(yi = x$logHR, sei = x$se, method = "REML"); m2 <- rma(yi = x$adj_logHR, sei = x$adj_se, method = "REML")
    st <- summary(coxph(as.formula(paste("Surv(time, event) ~", xh, "+ strata(cohort)")), v))$coefficients
    lr <- survdiff(as.formula(paste("Surv(time, event) ~", xh, "+ strata(cohort)")), v); wc <- 1 / x$C_se^2
    data.table(score = s, n = sum(x$n), events = sum(x$events), HR = exp(m1$b[1]), lo = exp(m1$ci.lb), hi = exp(m1$ci.ub), p = m1$pval, I2 = m1$I2,
               HR_strat = exp(st[1, 1]), p_strat = st[1, 5], logrank_p = pchisq(lr$chisq, 1, lower.tail = FALSE),
               adj_HR = exp(m2$b[1]), adj_lo = exp(m2$ci.lb), adj_hi = exp(m2$ci.ub), adj_p = m2$pval,
               C = sum(wc * x$C) / sum(wc), C_se = sqrt(1 / sum(wc))) }))
fwrite(pool, file.path(TAB, "pten_subgroup_pooled.tsv"), sep = "\t")
pair <- rbindlist(lapply(c("GPS", "CCP"), function(cn) { r <- rbindlist(lapply(VC, function(k) { d <- al2[cohort == k]
        jm <- summary(coxph(as.formula(paste0("Surv(time, event) ~ Signature_hi + ", cn, "_hi")), d))$coefficients
        B <- replicate(1000, sample(nrow(d), replace = TRUE))
        db <- apply(B, 2, function(i) hc(d[i], "Signature")$concordance - hc(d[i], cn)$concordance)
        data.table(cohort = k, sig_logHR = jm[1, 1], sig_se = jm[1, 3], cmp_logHR = jm[2, 1], cmp_se = jm[2, 3],
                   dC = hc(d, "Signature")$concordance - hc(d, cn)$concordance, dC_se = sd(db)) }))
    a <- rma(yi = r$sig_logHR, sei = r$sig_se, method = "REML"); b <- rma(yi = r$cmp_logHR, sei = r$cmp_se, method = "REML")
    w <- 1 / r$dC_se^2; dd <- sum(w * r$dC) / sum(w); se <- sqrt(1 / sum(w))
    data.table(comparator = cn, sig_HR_joint = exp(a$b[1]), sig_p_joint = a$pval, cmp_HR_joint = exp(b$b[1]), cmp_p_joint = b$pval,
               dC = dd, dC_lo = dd - 1.96 * se, dC_hi = dd + 1.96 * se, dC_p = 2 * pnorm(-abs(dd / se))) }))
fwrite(pair, file.path(TAB, "pten_subgroup_pairwise.tsv"), sep = "\t")

## KM (each cohort + pooled validation, stratified log-rank for the pool)
FK <- file.path(FIG, "km", "pten"); dir.create(FK, showWarnings = FALSE, recursive = TRUE)
CNAME2 <- c(CNAME, Pooled3 = "Pooled validation (3 cohorts)")
km <- function(d, k, f, strat = FALSE) { d <- copy(d); d[, grp := factor(ifelse(get(paste0(f, "_hi")) == 1, "High", "Low"), levels = c("Low", "High"))]
    sdf <- if (strat) survdiff(Surv(time, event) ~ grp + strata(cohort), d) else survdiff(Surv(time, event) ~ grp, d)
    p <- pchisq(sdf$chisq, 1, lower.tail = FALSE); fit <- surv_fit(Surv(time, event) ~ grp, data = d)
    g <- ggsurvplot(fit, data = d, palette = c("#2166AC", "#D6604D"), legend.labs = c("Low", "High"), legend.title = "", risk.table = TRUE,
                    risk.table.height = 0.27, risk.table.fontsize = 3.2, censor.size = 2.5, xlab = "Months",
                    ylab = if (k == "TCGA") "PFI-free probability" else "BCR-free probability", title = sprintf("%s  |  %s (PTEN-intact)", LAB[f], CNAME2[k]),
                    ggtheme = theme_bw(11), tables.theme = theme_cleantable(),
                    pval = sprintf("log-rank p = %s%s", formatC(p, format = "g", digits = 2), if (strat) " (stratified)" else ""), pval.size = 3.6,
                    pval.coord = c(0, 0.08), xlim = c(0, TRUNC_M), break.time.by = 12)
    png(file.path(FK, sprintf("%s_%s.png", k, f)), width = 1500, height = 1350, res = 230); print(g); dev.off() }
for (k in CO) for (f in SC) km(al2[cohort == k], k, f)
for (f in SC) km(v, "Pooled3", f, strat = TRUE)
options(width = 230); print(sm); print(pool, digits = 3); print(pair, digits = 3)
