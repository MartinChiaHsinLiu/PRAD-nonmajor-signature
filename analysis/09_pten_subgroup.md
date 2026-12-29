# 09. PTEN-loss subgroup: does the signature still work after removing capivasertib-eligible patients?

Corresponds to v12 **Supplementary S11** ("PTEN 正常亞群中各 signature 的表現") and the related discussion in **S2** (PTEN added
to NCCN after the non-major definition was fixed) and **S10**.

## Why this analysis exists

FDA approved **capivasertib + abiraterone** for PTEN-deficient mHSPC on 2026-06-12 (companion test: VENTANA PTEN [SP218] IHC) —
*after* this project's non-major definition (NCCN v5.2026, 2026-01-23) was fixed, so PTEN loss was never excluded from the main
"non-major" population. `pt1_pten_calls.R` calls genomic PTEN loss with the **same rule each cohort already uses for the
HRR/MMR genes** (TCGA: deleterious mutation or GISTIC2 -2; Stockholm/CamCaP: array deep deletion confirmed by the gene's own
mRNA; DKFZ: mutation only, no copy-number data available). `ps1_pten_intact_eval.R` then re-runs the **unchanged, locked**
main signature (`ml7`), GPS and CCP in the PTEN-loss-excluded subgroup, with the identical statistics as the main report
(`ml14`/`ml21`). `ps2_build_supp.py` builds the HTML supplementary section (S11).

## Result (S11)

Removing PTEN loss (Validation: 232/250 patients, 57/64 events remain) does not remove the prognostic signal: pooled HR 2.29
(95% CI 1.33-3.96, p 0.003) vs. 2.45 in the full non-major population; after Grade-Group/pT adjustment none of the three scores
(signature, GPS, CCP) remains significant in this smaller subgroup (fewer events), which v12 attributes at least partly to
reduced event count rather than a PTEN-specific effect.

## An abandoned side branch, kept here for completeness: `pt2`-`pt4`

Separately from `pt1`/`ps1` (which apply the *unchanged* main signature), `pt2_train_signature.R` **retrained a brand-new
5-gene signature from scratch** on the PTEN-loss-excluded training tumours, to see whether a signature trained without PTEN-loss
patients would differ. `pt3_evaluate.R` validated it and `pt4_build_report.py` built its own report. This "PTEN-branch
signature" **was abandoned** (explicitly noted in `ps1`'s own header: *"the PTEN-branch signature was abandoned"*) and plays
no role in `report_signature_training_validation_v12.html` — it is included here only so the full research history is traceable
for the Methods/robustness narrative, not because it should be cited as a result.


---

## Source code

### `scripts/pt1_pten_calls.R`

*61 lines.*


```r
#!/usr/bin/env Rscript
# PTEN branch (user request 2026-11-17): PTEN-deficient disease now has a biomarker-matched drug (capivasertib + abiraterone, FDA
# 2026-06-12; IHC test). Branch definition: non-major (main definition, ml0) AND no genomic PTEN loss. PTEN loss is called with the
# same rules the main definition uses for the HRR / MMR genes in each cohort (no new rule):
#   TCGA: deleterious mutation (truncating, hotspot, ClinVar P/LP; ac1 rule) or GISTIC2 deep deletion (-2).
#   Stockholm, CamCaP: array deep deletion as in ac4 (TCGA-calibrated threshold x platform factor) confirmed by own-gene mRNA
#     (z <= -1 within cohort; = act_conc, the rule of the main definition). CN-only calls reported as a sensitivity count.
#   DKFZ: mutations only (WGS; truncating or hotspot, ac3 rule). cBioPortal sv_data has SCNA deletion segments but they do not separate
#     hemizygous from homozygous loss and were not used in the main definition; overlap with PTEN reported only.
# Output: results/pten_branch/pt1_pten_calls.tsv (cohort, sample, pten_loss, how), pt1_pten_summary.tsv.
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(TxDb.Hsapiens.UCSC.hg19.knownGene); library(org.Hs.eg.db) })
R <- "/mnt/raid5/martinliu/PRAD"; CB <- file.path(R, "data/raw/cbioportal"); OUT <- file.path(R, "results/pten_branch")
D <- readRDS(file.path(R, "data/proc/ml/ml0_data.rds"))$D
trunc <- c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Nonstop_Mutation", "Translation_Start_Site")
calls <- list()
## TCGA
tc_s <- fread(file.path(R, "results/actionability/ac1_tcga_actionability.tsv"))$sample
cn <- fread(file.path(CB, "prad_tcga_pan_can_atlas_2018/data_cna.txt")); p <- unlist(cn[Hugo_Symbol == "PTEN", tc_s, with = FALSE])
mu <- fread(file.path(CB, "prad_tcga_pan_can_atlas_2018/data_mutations.txt"), select = c("Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode", "Hotspot", "CLIN_SIG"))
mu <- mu[Hugo_Symbol == "PTEN" & (Variant_Classification %in% trunc | Hotspot == 1 |
         (grepl("pathogenic", CLIN_SIG, ignore.case = TRUE) & !grepl("conflicting|benign", CLIN_SIG, ignore.case = TRUE)))]
t1 <- data.table(sample = substr(tc_s, 1, 12), del = p[tc_s] == -2, mut = tc_s %in% mu$Tumor_Sample_Barcode)
calls$TCGA <- t1[, .(cohort = "TCGA", sample, pten_loss = del | mut, how = fifelse(del & mut, "mut+del", fifelse(del, "deep_del", fifelse(mut, "mut", ""))))]
## Stockholm, CamCaP: ac4 calibration, applied to PTEN
src <- readLines(file.path(R, "scripts/ac4_stockholm_camcap_deepdel.R"))
eval(parse(text = src[grep("^G <- ", src):grep("^t0 <- ", src)]))  # gene CN function, TCGA calibration, t0 (same code as the main definition)
CB <- file.path(R, "data/raw/cbioportal")  # ac4 code redefines CB
co <- list(Stockholm = list(seg = fread(file.path(G, "stockholm_segments.tsv")), map = fread(file.path(RES, "bulk/gs9_stockholm_merged.tsv"))[, .(ID = patient, sample)]),
           CamCaP = list(seg = fread(file.path(G, "camcap_omni_segments.tsv")), map = fread(file.path(RES, "bulk/gs10_camcap_merged.tsv"))[, .(ID = pid, sample)]))
qs <- c(0.05, 0.10); sens <- list()
for (k in names(co)) {
    x <- genecn(co[[k]]$seg[ID %in% co[[k]]$map$ID])
    fr <- unlist(lapply(c("PTEN", "NKX3-1", "CHD1"), function(g) { a <- quantile(tc[gene == g, cn], qs); b <- quantile(x[gene == g, cn], qs); (b / a)[a < -0.2] }))
    th <- t0 * median(fr)
    o <- readRDS(file.path(PB, paste0(k, ".rds"))); z <- (o$expr["PTEN", ] - mean(o$expr["PTEN", ])) / sd(o$expr["PTEN", ])
    m <- merge(co[[k]]$map, x[gene == "PTEN", .(ID, cn)], by = "ID", all.x = TRUE)[sample %in% names(z)]
    m[, `:=`(cn_call = !is.na(cn) & cn <= th, z = z[sample])]
    calls[[k]] <- m[, .(cohort = k, sample, pten_loss = cn_call & z <= -1, how = fifelse(cn_call & z <= -1, "deep_del+mRNA", ""))]
    sens[[k]] <- m[, .(cohort = k, threshold = round(th, 3), cn_only = sum(cn_call), cn_and_mRNA = sum(cn_call & z <= -1))]
}
## DKFZ: mutations (truncating or hotspot)
dm <- fread(file.path(CB, "prostate_dkfz_2018/data_mutations.txt"), skip = "Hugo_Symbol")
dm <- dm[Hugo_Symbol == "PTEN" & (Variant_Classification %in% trunc | (!is.na(Hotspot) & Hotspot == 1))]
sv <- fread(file.path(CB, "prostate_dkfz_2018/sv_data.txt"))[grepl("^SCNA", Sv_VariantId) & Site1_Chrom == "10" & Site1_Start_Pos < 89728532 & Site2_Start_Pos > 89623195]
ds <- D$DKFZ$clin$sample
calls$DKFZ <- data.table(cohort = "DKFZ", sample = ds, pten_loss = ds %in% dm$Tumor_Sample_Barcode, how = fifelse(ds %in% dm$Tumor_Sample_Barcode, "mut", ""))
sens$DKFZ <- data.table(cohort = "DKFZ", threshold = NA, cn_only = sum(ds %in% sv$SampleId), cn_and_mRNA = NA)
al <- rbindlist(calls); fwrite(al, file.path(OUT, "pt1_pten_calls.tsv"), sep = "\t")
## summary within the main non-major sets used for training / validation (ml0 nonmajor; TCGA: also needs 01A TPM, as in ml7)
TP <- file.path(R, "data/raw/tcga/xena_tpm"); s01 <- names(fread(file.path(TP, "TCGA-PRAD.star_tpm.tsv.gz"), nrows = 1))[-1]
s01 <- unique(substr(s01[grepl("-01A$", s01)], 1, 12))
sm <- rbindlist(lapply(c("TCGA", "Stockholm", "CamCaP", "DKFZ"), function(k) { cl <- D[[k]]$clin[nonmajor == TRUE]
    if (k == "TCGA") cl <- cl[sample %in% s01]
    d <- merge(cl, al[cohort == k], by = "sample", all.x = TRUE); stopifnot(!anyNA(d$pten_loss))
    data.table(cohort = k, nonmajor = nrow(d), events = sum(d$event), pten_loss = sum(d$pten_loss), pten_loss_events = sum(d$event[d$pten_loss]),
               branch_n = sum(!d$pten_loss), branch_events = sum(d$event[!d$pten_loss]), pten_rule = c(TCGA = "mutation or GISTIC2 -2", Stockholm = "array deep deletion + mRNA",
               CamCaP = "array deep deletion + mRNA", DKFZ = "mutation only")[k]) }))
sm <- merge(sm, rbindlist(sens), by = "cohort", all.x = TRUE)
fwrite(sm, file.path(OUT, "pt1_pten_summary.tsv"), sep = "\t"); options(width = 200); print(sm)
print(al[pten_loss == TRUE, .N, by = .(cohort, how)])
```

### `scripts/pt2_train_signature.R`

*40 lines.*


```r
#!/usr/bin/env Rscript
# PTEN branch: train a new signature on TCGA non-major tumours WITHOUT genomic PTEN loss (pt1), with exactly the ml7 pipeline and
# settings (TPM_MIN = 10): log2(TPM + 1) GDC STAR, primary aliquot 01A; genes = ml0 universe present in TPM, mean TPM > 10 in the
# training tumours; score-test top 500; stability selection (500 x 50% subsamples stratified by event, LASSO-Cox at the full-data
# lambda.min); genes with freq >= 0.5 (max 20, min 5); ridge Cox weights on the raw log2 scale; same seed as ml7.
# One addition, following the ml0 rule that genes used in the definition are not candidates: PTEN is removed from the gene universe.
# Locked BEFORE any validation cohort is scored. Output: results/pten_branch/pt2_LOCKED_signature.rds / _genes.tsv.
suppressPackageStartupMessages({ library(data.table); library(survival); library(glmnet); library(parallel) })
R <- "/mnt/raid5/martinliu/PRAD"; OUT <- file.path(R, "results/pten_branch"); set.seed(20261111)
M0 <- readRDS(file.path(R, "data/proc/ml/ml0_data.rds")); D <- M0$D; TP <- file.path(R, "data/raw/tcga/xena_tpm")
pm <- fread(file.path(TP, "gencode.v36.annotation.gtf.gene.probemap"))
tp <- fread(file.path(TP, "TCGA-PRAD.star_tpm.tsv.gz")); X <- as.matrix(tp[, -1]); rownames(X) <- pm$gene[match(tp$Ensembl_ID, pm$id)]
X <- X[!is.na(rownames(X)), grepl("-01A$", colnames(X))]; X <- X[order(-rowMeans(X)), ]; X <- X[!duplicated(rownames(X)), ]
colnames(X) <- substr(colnames(X), 1, 12); X <- X[, !duplicated(colnames(X))]
pl <- fread(file.path(OUT, "pt1_pten_calls.tsv"))[cohort == "TCGA" & pten_loss == TRUE, sample]
cl <- D$TCGA$clin[nonmajor == TRUE & sample %in% colnames(X) & !sample %in% pl]
gu <- setdiff(intersect(M0$genes, rownames(X)), "PTEN"); A0 <- t(X[gu, cl$sample]); y <- Surv(cl$time, cl$event)
cat(sprintf("TCGA non-major without PTEN loss, with TPM: %d tumours (%d PFI events); %d genes in universe\n", nrow(cl), sum(cl$event), length(gu)))
src <- readLines(file.path(R, "scripts/ml1_nested_cv.R")); i0 <- grep("^score_z", src); eval(parse(text = src[i0:(i0 + 8)]))
A0 <- A0[, apply(A0, 2, sd) > 0]
TPM_MIN <- 10; A0 <- A0[, colMeans(2^A0 - 1) > TPM_MIN]; cat(sprintf("genes with mean TPM > %g: %d\n", TPM_MIN, ncol(A0)))
top <- names(sort(abs(score_z(A0, cl$time, cl$event)), decreasing = TRUE))[1:500]
cvf <- cv.glmnet(A0[, top], y, family = "cox", alpha = 1, nfolds = 10); lam <- cvf$lambda.min
sel <- mclapply(1:500, function(b) { i <- unlist(lapply(0:1, function(ev) { w <- which(cl$event == ev); sample(w, floor(length(w) / 2)) }))
    tb <- names(sort(abs(score_z(A0[i, ], cl$time[i], cl$event[i])), decreasing = TRUE))[1:500]
    bb <- coef(glmnet(A0[i, tb], y[i], family = "cox", alpha = 1, lambda = lam))[, 1]; names(bb)[bb != 0] }, mc.cores = 20, mc.set.seed = TRUE)
fq <- sort(table(unlist(sel)) / 500, decreasing = TRUE); fq <- data.table(gene = names(fq), freq = as.numeric(fq))
genes <- fq[freq >= 0.5, gene]; if (length(genes) > 20) genes <- fq$gene[1:20]; if (length(genes) < 5) genes <- fq$gene[1:5]
w <- coef(cv.glmnet(A0[, genes, drop = FALSE], y, family = "cox", alpha = 0, nfolds = 10), s = "lambda.min")[, 1]
sc_tr <- as.vector(A0[, genes, drop = FALSE] %*% w[genes])
sig <- merge(data.table(gene = names(w), weight = as.numeric(w)), fq, by = "gene")[order(-freq)]
sig[, tcga_median_tpm := apply(2^A0[, gene, drop = FALSE] - 1, 2, median)]
lock <- list(locked_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), training = "TCGA non-major without PTEN loss, log2(TPM+1), PFI",
             n = nrow(cl), events = sum(cl$event), genes = sig, tcga_median_cut = median(sc_tr),
             apparent_C_TCGA = concordance(y ~ sc_tr, reverse = TRUE)$concordance, top_freq = head(fq, 30))
saveRDS(lock, file.path(OUT, "pt2_LOCKED_signature.rds")); fwrite(sig, file.path(OUT, "pt2_LOCKED_signature_genes.tsv"), sep = "\t")
fwrite(head(fq, 30), file.path(OUT, "pt2_selection_freq_top30.tsv"), sep = "\t")
cat(sprintf("LOCKED %s: %d genes, apparent C %.3f\n", lock$locked_at, length(genes), lock$apparent_C_TCGA)); print(sig, digits = 3); print(head(fq, 15))
orig <- fread(file.path(R, "results/ml/ml7_LOCKED_tpm_signature_genes_tpm10.tsv")); cat("overlap with the main 5-gene signature:", intersect(genes, orig$gene), "\n")
```

### `scripts/pt3_evaluate.R`

*87 lines.*


```r
#!/usr/bin/env Rscript
# PTEN branch: evaluation of the pt2 signature ("PTEN-branch signature") against the main 5-gene signature (ml7 TPM10 lock, unchanged),
# GPS and CCP, all on the same values (no z-scores): TCGA log2(TPM + 1) (PFI; apparent for the branch signature), DKFZ log2 TPM from
# RPKM, Stockholm / CamCaP Illumina log2 values (BCR). Population in every cohort = main non-major AND no PTEN loss (pt1).
# Same analysis as report v3-v6 (ml14): follow-up truncated at TRUNC_M months (default 60; 0 = none); risk group = score > cohort median;
# per cohort HR high vs low, log-rank, HR adjusted for GG (+ pT3), Harrell C of the continuous score, C of clinical vs clinical + group;
# pooled validation (Stockholm, CamCaP, DKFZ): REML of log HRs, cohort-stratified Cox and log-rank, inverse-variance C; head-to-head of
# the branch signature vs each other score (both groups in one Cox, REML; paired bootstrap C difference, 1,000 per cohort).
# KM curves: figures/pten_branch/km<TRUNC_M>/<cohort>_<score>.png.
suppressPackageStartupMessages({ library(data.table); library(survival); library(survminer); library(metafor) })
R <- "/mnt/raid5/martinliu/PRAD"; OUT <- file.path(R, "results/pten_branch"); set.seed(20261112)
TRUNC_M <- as.numeric(Sys.getenv("TRUNC_M", "60")); TAG <- if (TRUNC_M > 0) sprintf("_%gm", TRUNC_M) else "_full"
FIG <- file.path(R, sprintf("figures/pten_branch/km%s", if (TRUNC_M > 0) TRUNC_M else "full")); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
D <- readRDS(file.path(R, "data/proc/ml/ml0_data.rds"))$D
## scoring functions (ml10: GPS, CCP, main signature) + branch signature
src <- readLines(file.path(R, "scripts/ml10_rawscale_main.R"))
lk <- readRDS(file.path(R, "results/ml/ml7_LOCKED_tpm_signature_tpm10.rds")); w <- setNames(lk$genes$weight, lk$genes$gene); eval(parse(text = src[grep("^ccp <-", src):(grep("^gps <-", src) + 2)]))
w0 <- w; nb <- readRDS(file.path(OUT, "pt2_LOCKED_signature.rds")); w1 <- setNames(nb$genes$weight, nb$genes$gene)
SC <- c("Branch", "Signature", "GPS", "CCP"); LAB <- c(Branch = "PTEN-branch signature", Signature = "Main 5-gene signature", GPS = "GPS", CCP = "CCP")
scores <- function(X) list(Branch = colSums(X[names(w1), , drop = FALSE] * w1), Signature = colSums(X[names(w0), , drop = FALSE] * w0), GPS = gps(X),
                           CCP = colMeans(X[intersect(ccp, rownames(X)), , drop = FALSE]))
## expression: TCGA TPM (ml11 code), DKFZ TPM (ml10 code), arrays from ml0
s11 <- readLines(file.path(R, "scripts/ml11_tcga_tpm_performance.R")); TP <- file.path(R, "data/raw/tcga/xena_tpm")
eval(parse(text = s11[grep("^pm <- ", s11):grep("^colnames\\(X\\) <- substr", s11)])); XT <- X
eval(parse(text = src[grep("^r <- fread", src):grep("^D\\$DKFZ\\$X <- ", src)]))
D$TCGA$X <- XT[, intersect(D$TCGA$clin$sample, colnames(XT))]
pc <- fread(file.path(OUT, "pt1_pten_calls.tsv"))
CO <- c("TCGA", "Stockholm", "CamCaP", "DKFZ"); VC <- CO[-1]
al <- rbindlist(lapply(CO, function(k) { cl <- D[[k]]$clin[nonmajor == TRUE & sample %in% colnames(D[[k]]$X)]
    cl <- cl[!sample %in% pc[cohort == k & pten_loss == TRUE, sample]]; X <- D[[k]]$X[, cl$sample]
    stopifnot(all(c(names(w0), names(w1), "TPX2", "BGN") %in% rownames(X)))
    cbind(cl[, .(cohort = k, sample, time, event, gg, pT3)], as.data.table(lapply(scores(X), as.vector))) }))
fwrite(al, file.path(OUT, "pt3_scores.tsv"), sep = "\t")
if (TRUNC_M > 0) al[, `:=`(event = as.integer(event == 1 & time <= TRUNC_M), time = pmin(time, TRUNC_M))]
for (s in SC) al[, paste0(s, "_hi") := as.integer(get(s) > median(get(s))), by = cohort]
al[, gg5 := factor(pmin(gg, 5))]
hc <- function(d, s) concordance(Surv(time, event) ~ get(s), data = d, reverse = TRUE)
per <- rbindlist(lapply(CO, function(k) { d <- al[cohort == k]; has_pT <- sum(!is.na(d$pT3)) > 0.8 * nrow(d); cf <- if (has_pT) "gg5 + pT3" else "gg5"
    rbindlist(lapply(SC, function(s) { x <- paste0(s, "_hi")
        a <- summary(coxph(as.formula(paste("Surv(time, event) ~", x)), d))$coefficients; lr <- survdiff(as.formula(paste("Surv(time, event) ~", x)), d)
        dc <- d[complete.cases(d[, c("gg5", if (has_pT) "pT3"), with = FALSE])]
        m0 <- coxph(as.formula(paste("Surv(time, event) ~", cf)), dc); m1 <- coxph(as.formula(paste("Surv(time, event) ~", cf, "+", x)), dc)
        am <- summary(m1)$coefficients[x, ]; cc <- hc(d, s)
        data.table(cohort = k, score = s, n = nrow(d), events = sum(d$event), n_high = sum(d[[x]]), ev_high = sum(d$event[d[[x]] == 1]),
                   n_low = sum(1 - d[[x]]), ev_low = sum(d$event[d[[x]] == 0]), logHR = a[1, 1], se = a[1, 3], p = a[1, 5],
                   logrank_p = pchisq(lr$chisq, 1, lower.tail = FALSE), adj = cf, n_adj = nrow(dc), adj_logHR = am[["coef"]], adj_se = am[["se(coef)"]],
                   adj_p = am[["Pr(>|z|)"]], C = cc$concordance, C_se = sqrt(cc$var), C_clin = concordance(m0)$concordance, C_clin_plus = concordance(m1)$concordance) })) }))
fwrite(per, file.path(OUT, paste0("pt3_per_cohort", TAG, ".tsv")), sep = "\t")
v <- al[cohort %in% VC]
pool <- rbindlist(lapply(SC, function(s) { x <- per[cohort %in% VC & score == s]; xh <- paste0(s, "_hi")
    m1 <- rma(yi = x$logHR, sei = x$se, method = "REML"); m2 <- rma(yi = x$adj_logHR, sei = x$adj_se, method = "REML")
    st <- summary(coxph(as.formula(paste("Surv(time, event) ~", xh, "+ strata(cohort)")), v))$coefficients
    lr <- survdiff(as.formula(paste("Surv(time, event) ~", xh, "+ strata(cohort)")), v); wc <- 1 / x$C_se^2
    data.table(score = s, n = sum(x$n), events = sum(x$events), HR = exp(m1$b[1]), lo = exp(m1$ci.lb), hi = exp(m1$ci.ub), p = m1$pval, I2 = m1$I2,
               HR_strat = exp(st[1, 1]), p_strat = st[1, 5], logrank_p = pchisq(lr$chisq, 1, lower.tail = FALSE),
               adj_HR = exp(m2$b[1]), adj_lo = exp(m2$ci.lb), adj_hi = exp(m2$ci.ub), adj_p = m2$pval,
               C = sum(wc * x$C) / sum(wc), C_se = sqrt(1 / sum(wc)), dC_clin_mean = mean(x$C_clin_plus - x$C_clin)) }))
fwrite(pool, file.path(OUT, paste0("pt3_pooled", TAG, ".tsv")), sep = "\t")
pair <- rbindlist(lapply(setdiff(SC, "Branch"), function(cn) { r <- rbindlist(lapply(VC, function(k) { d <- al[cohort == k]
        jm <- summary(coxph(as.formula(paste0("Surv(time, event) ~ Branch_hi + ", cn, "_hi")), d))$coefficients
        B <- replicate(1000, sample(nrow(d), replace = TRUE))
        db <- apply(B, 2, function(i) hc(d[i], "Branch")$concordance - hc(d[i], cn)$concordance)
        data.table(cohort = k, sig_l = jm[1, 1], sig_se = jm[1, 3], cmp_l = jm[2, 1], cmp_se = jm[2, 3],
                   dC = hc(d, "Branch")$concordance - hc(d, cn)$concordance, dC_se = sd(db), r = cor(d$Branch, d[[cn]], method = "spearman")) }))
    a <- rma(yi = r$sig_l, sei = r$sig_se, method = "REML"); b <- rma(yi = r$cmp_l, sei = r$cmp_se, method = "REML")
    wv <- 1 / r$dC_se^2; dd <- sum(wv * r$dC) / sum(wv); se <- sqrt(1 / sum(wv))
    data.table(comparator = cn, rho_mean = mean(r$r), branch_HR_joint = exp(a$b[1]), branch_p_joint = a$pval, cmp_HR_joint = exp(b$b[1]), cmp_p_joint = b$pval,
               dC = dd, dC_lo = dd - 1.96 * se, dC_hi = dd + 1.96 * se, dC_p = 2 * pnorm(-abs(dd / se))) }))
fwrite(pair, file.path(OUT, paste0("pt3_pairwise", TAG, ".tsv")), sep = "\t")
## KM
cname <- c(TCGA = "TCGA-PRAD (training)", Stockholm = "Stockholm", CamCaP = "CamCaP", DKFZ = "DKFZ", Pooled3 = "Pooled validation (3 cohorts)")
km <- function(d, k, nm) { d <- copy(d); d[, grp := factor(ifelse(get(paste0(nm, "_hi")) == 1, "High", "Low"), levels = c("Low", "High"))]
    sdf <- if (k == "Pooled3") survdiff(Surv(time, event) ~ grp + strata(cohort), d) else survdiff(Surv(time, event) ~ grp, d)
    p <- pchisq(sdf$chisq, 1, lower.tail = FALSE); f <- surv_fit(Surv(time, event) ~ grp, data = d)
    g <- ggsurvplot(f, data = d, palette = c("#2166AC", "#D6604D"), legend.labs = c("Low", "High"), legend.title = "", risk.table = TRUE,
                    risk.table.height = 0.27, risk.table.fontsize = 3.2, censor.size = 2.5, xlab = "Months",
                    ylab = if (k == "TCGA") "PFI-free probability" else "BCR-free probability", title = sprintf("%s  |  %s", LAB[nm], cname[k]),
                    ggtheme = theme_bw(11), tables.theme = theme_cleantable(),
                    pval = sprintf("log-rank p = %s%s", formatC(p, format = "g", digits = 2), if (k == "Pooled3") " (stratified)" else ""), pval.size = 3.6,
                    pval.coord = c(0, 0.08), xlim = if (TRUNC_M > 0) c(0, TRUNC_M) else NULL, break.time.by = if (TRUNC_M > 0) 12 else NULL)
    png(file.path(FIG, sprintf("%s_%s.png", k, nm)), width = 1500, height = 1350, res = 230); print(g); dev.off() }
for (k in c(CO, "Pooled3")) for (nm in SC) km(if (k == "Pooled3") v else al[cohort == k], k, nm)
options(width = 230)
print(per[, .(cohort, score, ev = sprintf("%d/%d vs %d/%d", ev_high, n_high, ev_low, n_low), HR = sprintf("%.2f (%.2f-%.2f)", exp(logHR), exp(logHR - 1.96 * se), exp(logHR + 1.96 * se)),
              p = signif(p, 2), lr = signif(logrank_p, 2), adjHR = round(exp(adj_logHR), 2), adj_p = signif(adj_p, 2), C = round(C, 3), cc = sprintf("%.3f>%.3f", C_clin, C_clin_plus))])
print(pool, digits = 3); print(pair, digits = 3)
```

### `scripts/pt4_build_report.py`

*141 lines.*


```python
#!/usr/bin/env python3
"""PTEN branch report (user request 2026-11-17): new signature trained on TCGA non-major tumours without genomic PTEN loss (pt1, pt2),
evaluated as report v6 (60-month truncation, cohort-median groups) in Stockholm, CamCaP, DKFZ against the main 5-gene signature, GPS
and CCP (pt3). Output: non-major-risk-PRAD/branch_PTEN/report_PTEN_branch.html (CSS copied from the main research log)."""
import base64, csv, math, re

R = "/mnt/raid5/martinliu/PRAD"
RS = f"{R}/results/pten_branch"
OUT = f"{R}/non-major-risk-PRAD/branch_PTEN/report_PTEN_branch.html"
rd = lambda f: list(csv.DictReader(open(f"{RS}/{f}"), delimiter="\t"))
CSS = re.search(r"<style>.*?</style>", open(f"{R}/non-major-risk-PRAD/research_log.html").read(), re.S).group(0)
CSS = CSS.replace("</style>", "figure{margin:10px 0;background:#fff;border:1px solid var(--line);border-radius:8px;padding:4px}"
                  "figure img{width:100%;height:auto;display:block}.g2{display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:8px}"
                  "figcaption{font-size:.78rem;color:var(--muted);padding:4px}</style>")
LAB = {"Branch": "PTEN 分支 signature", "Signature": "主線 5 基因 signature", "GPS": "GPS", "CCP": "CCP"}
SC = ["Branch", "Signature", "GPS", "CCP"]
f = lambda x, d=2: f"{float(x):.{d}f}"


def pv(x):
    x = float(x)
    return f"{x:.3f}" if x >= 0.001 else f"{x:.1e}"


def table(head, rows):
    h = "".join(f'<th{" class=n" if i else ""}>{c}</th>' for i, c in enumerate(head))
    b = "".join("<tr>" + "".join(f'<td{" class=n" if i else ""}>{c}</td>' for i, c in enumerate(r)) + "</tr>" for r in rows)
    return f'<div class="tw"><table><tr>{h}</tr>{b}</table></div>'


def img(path, cap=""):
    b = base64.b64encode(open(path, "rb").read()).decode()
    return f'<figure><img src="data:image/png;base64,{b}" alt="{cap}">' + (f"<figcaption>{cap}</figcaption>" if cap else "") + "</figure>"


sm = {r["cohort"]: r for r in rd("pt1_pten_summary.tsv")}
genes = rd("pt2_LOCKED_signature_genes.tsv")
fq = rd("pt2_selection_freq_top30.tsv")
res = {}
for t in ("60m", "full"):
    res[t] = (rd(f"pt3_per_cohort_{t}.tsv"), rd(f"pt3_pooled_{t}.tsv"), rd(f"pt3_pairwise_{t}.tsv"))
per, pool, pair = res["60m"]
hr = lambda r: f'{math.exp(float(r["logHR"])):.2f} ({math.exp(float(r["logHR"]) - 1.96 * float(r["se"])):.2f}–{math.exp(float(r["logHR"]) + 1.96 * float(r["se"])):.2f})'

s1 = table(["Cohort", "主線 non-major", "事件", "PTEN loss", "其中事件", "分支人數", "分支事件", "PTEN 判定方式"],
           [[k, sm[k]["nonmajor"], sm[k]["events"], sm[k]["pten_loss"], sm[k]["pten_loss_events"], f'<b>{sm[k]["branch_n"]}</b>', f'<b>{sm[k]["branch_events"]}</b>',
             {"TCGA": "有害突變或 GISTIC2 −2", "Stockholm": "陣列 deep deletion + 自身 mRNA 降低（與主線相同）", "CamCaP": "同 Stockholm",
              "DKFZ": "只有突變（WGS）；無 deep deletion 判定"}[k]] for k in ("TCGA", "Stockholm", "CamCaP", "DKFZ")])
s2 = table(["基因", "權重", "選中頻率", "TCGA 中位 TPM"], [[g["gene"], f(g["weight"], 3), f(g["freq"]), f(g["tcga_median_tpm"], 1)] for g in genes])
s2b = ", ".join(f'{r["gene"]} {float(r["freq"]):.2f}' for r in fq[5:15])


def per_tab(rows, k):
    return table(["分數", "n", "高風險組 事件/人數", "低風險組 事件/人數", "HR 高 vs 低 (95% CI)", "p", "log-rank p", "校正後 HR", "校正 p", "C-index", "臨床 → 臨床 + 分組 C"],
                 [[LAB[r["score"]], r["n"], f'{r["ev_high"]}/{r["n_high"]}', f'{r["ev_low"]}/{r["n_low"]}', hr(r), pv(r["p"]), pv(r["logrank_p"]),
                   f'{math.exp(float(r["adj_logHR"])):.2f}', pv(r["adj_p"]), f(r["C"], 3), f'{f(r["C_clin"], 3)} → {f(r["C_clin_plus"], 3)}'] for r in rows if r["cohort"] == k])


def pool_tab(p):
    return table(["分數", "n / 事件", "合併 HR (95% CI)", "p", "I²", "分層 Cox p", "分層 log-rank p", "校正後 HR (95% CI)", "校正 p", "合併 C-index"],
                 [[LAB[r["score"]], f'{r["n"]} / {r["events"]}', f'{f(r["HR"])} ({f(r["lo"])}–{f(r["hi"])})', pv(r["p"]), f'{float(r["I2"]):.0f}%', pv(r["p_strat"]),
                   pv(r["logrank_p"]), f'{f(r["adj_HR"])} ({f(r["adj_lo"])}–{f(r["adj_hi"])})', pv(r["adj_p"]),
                   f'{f(r["C"], 3)} ({float(r["C"]) - 1.96 * float(r["C_se"]):.3f}–{float(r["C"]) + 1.96 * float(r["C_se"]):.3f})'] for r in p])


def pair_tab(p):
    return table(["比較對象", "平均 Spearman ρ", "同一模型：分支 HR (p)", "同一模型：對象 HR (p)", "C 差（分支 − 對象，95% CI）", "p"],
                 [[LAB[r["comparator"]], f(r["rho_mean"]), f'{f(r["branch_HR_joint"])} ({pv(r["branch_p_joint"])})', f'{f(r["cmp_HR_joint"])} ({pv(r["cmp_p_joint"])})',
                   f'{float(r["dC"]):+.3f} ({float(r["dC_lo"]):+.3f} to {float(r["dC_hi"]):+.3f})', pv(r["dC_p"])] for r in p])


pd = {r["score"]: r for r in pool}
KM = f"{R}/figures/pten_branch/km60"
km_pool = '<div class="g2">' + "".join(img(f"{KM}/Pooled3_{s}.png") for s in SC) + "</div>"
km_coh = "".join(f"<h3>{k}</h3>" + per_tab(per, k) + '<div class="g2">' + "".join(img(f"{KM}/{k}_{s}.png") for s in SC) + "</div>"
                 for k in ("Stockholm", "CamCaP", "DKFZ"))
pf, pof, paf = res["full"]
html = f"""<!doctype html>
<html lang="zh-Hant"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>PTEN Branch Signature</title>{CSS}</head><body><main>
<h1>研究分支：排除 PTEN loss 後的 signature</h1>
<p class="sub">Non-major risk PRAD · PTEN 分支 · 2026-11-17 · 主線（第六版報告）不受影響</p>
<div class="note"><b>為什麼開這個分支：</b>FDA 於 2026-06-12 核准 capivasertib + abiraterone 用於 PTEN 缺失（IHC）的轉移性荷爾蒙敏感攝護腺癌，據報導 NCCN V1.2027 已列入。主線的 non-major 定義（依 NCCN v5.2026）沒有排除 PTEN loss。本分支在主線 non-major 之外，再排除基因體 PTEN loss（deep deletion 或有害突變）的病人，重新訓練 signature，並用與第六版相同的方法評估。</div>
<div class="kpis">
<div class="kpi"><b>{sm["TCGA"]["branch_n"]}</b><span>訓練病人（TCGA，{sm["TCGA"]["branch_events"]} 個 PFI 事件；主線 385 / 70）</span></div>
<div class="kpi"><b>{pd["Branch"]["n"]}</b><span>validation 病人（{pd["Branch"]["events"]} 個 60 個月內 BCR 事件）</span></div>
<div class="kpi"><b>{f(pd["Branch"]["HR"])}</b><span>分支 signature 合併 HR，p {pv(pd["Branch"]["p"])}，I² {float(pd["Branch"]["I2"]):.0f}%</span></div>
<div class="kpi"><b>{f(pd["Signature"]["HR"])}</b><span>主線 5 基因 signature 在同一群病人，p {pv(pd["Signature"]["p"])}，I² {float(pd["Signature"]["I2"]):.0f}%</span></div>
</div>
<nav class="card"><ol><li><a href="#def">族群與 PTEN 判定</a></li><li><a href="#sig">新 signature</a></li><li><a href="#tcga">TCGA（訓練組）</a></li>
<li><a href="#val">Validation 合併結果</a></li><li><a href="#cmp">與其他 signature 比較</a></li><li><a href="#coh">各 cohort</a></li><li><a href="#full">敏感度：不截斷追蹤</a></li><li><a href="#sum">結論與限制</a></li></ol></nav>

<h2 id="def">1. 族群與 PTEN 判定</h2>
<p>分支族群 = 主線 non-major（NCCN v5.2026 + 腫瘤不分類型標的）<b>且</b>沒有基因體 PTEN loss。PTEN 的判定沿用主線對 HRR/MMR 基因在各 cohort 的同一套規則，沒有新增規則。</p>
{s1}
<ul>
<li>TCGA 的 PTEN loss：deep deletion 82、突變 11、兩者 3（全部 489 個腫瘤中 96 個）。</li>
<li>Stockholm、CamCaP：只採計拷貝數低於校正閾值且 PTEN mRNA 同時降低者（主線 HRR 的規則）；只看拷貝數則為 {sm["Stockholm"]["cn_only"]} 和 {sm["CamCaP"]["cn_only"]} 個。</li>
<li><b>DKFZ 沒有 deep deletion 資料</b>，82 人中沒有 PTEN 有害突變，因此 DKFZ 等於沒有排除任何人。cBioPortal 的 SCNA 缺失片段涵蓋 PTEN 的有 {sm["DKFZ"]["cn_only"]} 人，但無法區分單套或雙套缺失，主線也沒用，所以這裡也不用。</li>
<li>FDA 的 PTEN 缺失是以 IHC（VENTANA SP218）判定，基因體 loss 只是代理指標。</li>
</ul>

<h2 id="sig">2. 新 signature（訓練完成後先鎖定，再計算 validation）</h2>
<p>流程與主線 ml7 完全相同：log2(TPM + 1)、平均 TPM &gt; 10 的基因、score test 前 500、500 次 50% 子抽樣 LASSO-Cox stability selection、選中頻率 ≥ 0.5（不足 5 個時取前 5）、ridge Cox 權重、相同 random seed。唯一差別：PTEN 依主線「定義用到的基因不作候選」原則移出候選基因。</p>
{s2}
<p>分數 = Σ 權重 × log2 表現量；高低風險以各 cohort 中位數切分。</p>
<div class="note"><b>選擇穩定度低：</b>沒有基因的選中頻率達到 0.5，最高只有 {f(genes[0]["freq"])}，所以依規則取前 5 個。主線 5 個基因的頻率是 0.37–0.47，同樣未達 0.5，但比這次高。第 6 名以後頻率非常接近（{s2b}），前 5 名的組成容易因資料小變動而改變。<b>與主線 signature 沒有共同基因</b>（主線的 GHDC 在這次排第 6）。</div>

<h2 id="tcga">3. TCGA-PRAD（訓練組，PFI，60 個月截斷）</h2>
<p>分支 signature 的 TCGA 數字是訓練組上的表現（apparent），會高估；其他分數在這裡是獨立的。</p>
{per_tab(per, "TCGA")}

<h2 id="val">4. Validation 合併結果（Stockholm + CamCaP + DKFZ，BCR，60 個月截斷）</h2>
{pool_tab(pool)}
<p>合併 HR 以 REML 隨機效應整合各 cohort 的高 vs 低 log HR；校正後 HR 校正 grade group（+ pT3）。</p>
{km_pool}

<h2 id="cmp">5. 分支 signature 與其他 signature 的直接比較（同一群病人、相同資料）</h2>
{pair_tab(pair)}
<p>「同一模型」= 兩個分數的高低分組同時放入一個 Cox 模型，各 cohort 結果以 REML 合併。C 差 = 連續分數的 Harrell C 差，各 cohort 1,000 次配對 bootstrap 後以反變異數加權合併。</p>

<h2 id="coh">6. 各 cohort</h2>
{km_coh}

<h2 id="full">7. 敏感度分析：不截斷追蹤時間</h2>
{pool_tab(pof)}
{pair_tab(paf)}

<h2 id="sum">8. 結論與限制</h2>
<ul>
<li><b>可以得到另一個 signature，但驗證結果不一致：</b>分支 signature 在 CamCaP（HR {next(hr(r) for r in per if r["cohort"] == "CamCaP" and r["score"] == "Branch")}）與 DKFZ（{next(hr(r) for r in per if r["cohort"] == "DKFZ" and r["score"] == "Branch")}）顯著，Stockholm 則完全沒有區分力（{next(hr(r) for r in per if r["cohort"] == "Stockholm" and r["score"] == "Branch")}）。合併 HR {f(pd["Branch"]["HR"])}（{f(pd["Branch"]["lo"])}–{f(pd["Branch"]["hi"])}），p {pv(pd["Branch"]["p"])}，異質性高（I² {float(pd["Branch"]["I2"]):.0f}%）；分層 Cox p {pv(pd["Branch"]["p_strat"])}。</li>
<li><b>在同一群 PTEN 正常的病人中，主線 5 基因 signature 表現較一致：</b>合併 HR {f(pd["Signature"]["HR"])}（{f(pd["Signature"]["lo"])}–{f(pd["Signature"]["hi"])}），p {pv(pd["Signature"]["p"])}，I² {float(pd["Signature"]["I2"]):.0f}%。也就是說，主線 signature 不是靠 PTEN loss 病人才有預後力。</li>
<li><b>與 GPS、CCP 比較：</b>分支 signature 的合併 C-index（{f(pd["Branch"]["C"], 3)}）低於 GPS（{f(pd["GPS"]["C"], 3)}）與 CCP（{f(pd["CCP"]["C"], 3)}），與 GPS 的 C 差接近顯著（p {pv(next(r["dC_p"] for r in pair if r["comparator"] == "GPS"))}）。同一模型中，GPS、CCP 與主線 signature 仍保持顯著，分支 signature 則否。</li>
<li>TCGA 訓練組的 HR 很高（apparent），但 validation 結果明顯較低，加上選擇頻率低，顯示這個 signature 有過度擬合的跡象。</li>
<li>限制：PTEN 以基因體代理指標判定，不是 IHC；DKFZ 無 deep deletion 資料，等於沒有排除 PTEN loss；validation 事件數少（CamCaP 12、DKFZ 18）；所有 validation 都是原發腫瘤的 BCR，而 capivasertib 用於轉移性疾病。</li>
</ul>
<p class="sub">程式：<code>scripts/pt1_pten_calls.R</code>（PTEN 判定）、<code>pt2_train_signature.R</code>（訓練與鎖定）、<code>pt3_evaluate.R</code>（評估；TRUNC_M=60 與 0）、<code>pt4_build_report.py</code>（本報告）。結果 <code>results/pten_branch/</code>，圖 <code>figures/pten_branch/</code>。</p>
</main></body></html>"""
open(OUT, "w").write(html)
print(OUT, len(html))
```

### `scripts/ps1_pten_intact_eval.R`

*86 lines.*


```r
#!/usr/bin/env Rscript
# Supplementary analysis (user request 2026-11-17; the PTEN-branch signature was abandoned): the LOCKED main 5-gene signature
# (ml7 TPM10, unchanged), GPS and CCP tested in the PTEN-intact subpopulation = main non-major AND no genomic PTEN loss (pt1 calls:
# TCGA mutation or GISTIC2 -2; Stockholm / CamCaP array deep deletion + own mRNA; DKFZ mutations only). Same values (no z-scores) and
# the same analysis as report v6 (ml14): TRUNC_M months (default 60; 0 = full follow-up), cohort-median groups, HR high vs low,
# log-rank, HR adjusted for GG (+ pT3), Harrell C, clinical vs clinical + group C; pooled validation (Stockholm, CamCaP, DKFZ) by REML,
# stratified Cox / log-rank, inverse-variance C; signature vs GPS / CCP in one Cox model and paired-bootstrap C difference.
# Output: results/pten_supp/ps1_*.tsv, figures/pten_supp/km<TRUNC_M>/.
suppressPackageStartupMessages({ library(data.table); library(survival); library(survminer); library(metafor) })
R <- "/mnt/raid5/martinliu/PRAD"; OUT <- file.path(R, "results/pten_supp"); dir.create(OUT, showWarnings = FALSE); set.seed(20261112)
TRUNC_M <- as.numeric(Sys.getenv("TRUNC_M", "60")); TAG <- if (TRUNC_M > 0) sprintf("_%gm", TRUNC_M) else "_full"
FIG <- file.path(R, sprintf("figures/pten_supp/km%s", if (TRUNC_M > 0) TRUNC_M else "full")); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
D <- readRDS(file.path(R, "data/proc/ml/ml0_data.rds"))$D
## scoring functions (ml10: GPS, CCP, main signature)
src <- readLines(file.path(R, "scripts/ml10_rawscale_main.R"))
lk <- readRDS(file.path(R, "results/ml/ml7_LOCKED_tpm_signature_tpm10.rds")); w <- setNames(lk$genes$weight, lk$genes$gene); eval(parse(text = src[grep("^ccp <-", src):(grep("^gps <-", src) + 2)]))
w0 <- w
SC <- c("Signature", "GPS", "CCP"); LAB <- c(Signature = "5-gene signature", GPS = "GPS", CCP = "CCP")
scores <- function(X) list(Signature = colSums(X[names(w0), , drop = FALSE] * w0), GPS = gps(X),
                           CCP = colMeans(X[intersect(ccp, rownames(X)), , drop = FALSE]))
## expression: TCGA TPM (ml11 code), DKFZ TPM (ml10 code), arrays from ml0
s11 <- readLines(file.path(R, "scripts/ml11_tcga_tpm_performance.R")); TP <- file.path(R, "data/raw/tcga/xena_tpm")
eval(parse(text = s11[grep("^pm <- ", s11):grep("^colnames\\(X\\) <- substr", s11)])); XT <- X
eval(parse(text = src[grep("^r <- fread", src):grep("^D\\$DKFZ\\$X <- ", src)]))
D$TCGA$X <- XT[, intersect(D$TCGA$clin$sample, colnames(XT))]
pc <- fread(file.path(R, "results/pten_branch/pt1_pten_calls.tsv"))
CO <- c("TCGA", "Stockholm", "CamCaP", "DKFZ"); VC <- CO[-1]
al <- rbindlist(lapply(CO, function(k) { cl <- D[[k]]$clin[nonmajor == TRUE & sample %in% colnames(D[[k]]$X)]
    cl <- cl[!sample %in% pc[cohort == k & pten_loss == TRUE, sample]]; X <- D[[k]]$X[, cl$sample]
    stopifnot(all(c(names(w0), "TPX2", "BGN") %in% rownames(X)))
    cbind(cl[, .(cohort = k, sample, time, event, gg, pT3)], as.data.table(lapply(scores(X), as.vector))) }))
fwrite(al, file.path(OUT, "ps1_scores.tsv"), sep = "\t")
if (TRUNC_M > 0) al[, `:=`(event = as.integer(event == 1 & time <= TRUNC_M), time = pmin(time, TRUNC_M))]
for (s in SC) al[, paste0(s, "_hi") := as.integer(get(s) > median(get(s))), by = cohort]
al[, gg5 := factor(pmin(gg, 5))]
hc <- function(d, s) concordance(Surv(time, event) ~ get(s), data = d, reverse = TRUE)
per <- rbindlist(lapply(CO, function(k) { d <- al[cohort == k]; has_pT <- sum(!is.na(d$pT3)) > 0.8 * nrow(d); cf <- if (has_pT) "gg5 + pT3" else "gg5"
    rbindlist(lapply(SC, function(s) { x <- paste0(s, "_hi")
        a <- summary(coxph(as.formula(paste("Surv(time, event) ~", x)), d))$coefficients; lr <- survdiff(as.formula(paste("Surv(time, event) ~", x)), d)
        dc <- d[complete.cases(d[, c("gg5", if (has_pT) "pT3"), with = FALSE])]
        m0 <- coxph(as.formula(paste("Surv(time, event) ~", cf)), dc); m1 <- coxph(as.formula(paste("Surv(time, event) ~", cf, "+", x)), dc)
        am <- summary(m1)$coefficients[x, ]; cc <- hc(d, s)
        data.table(cohort = k, score = s, n = nrow(d), events = sum(d$event), n_high = sum(d[[x]]), ev_high = sum(d$event[d[[x]] == 1]),
                   n_low = sum(1 - d[[x]]), ev_low = sum(d$event[d[[x]] == 0]), logHR = a[1, 1], se = a[1, 3], p = a[1, 5],
                   logrank_p = pchisq(lr$chisq, 1, lower.tail = FALSE), adj = cf, n_adj = nrow(dc), adj_logHR = am[["coef"]], adj_se = am[["se(coef)"]],
                   adj_p = am[["Pr(>|z|)"]], C = cc$concordance, C_se = sqrt(cc$var), C_clin = concordance(m0)$concordance, C_clin_plus = concordance(m1)$concordance) })) }))
fwrite(per, file.path(OUT, paste0("ps1_per_cohort", TAG, ".tsv")), sep = "\t")
v <- al[cohort %in% VC]
pool <- rbindlist(lapply(SC, function(s) { x <- per[cohort %in% VC & score == s]; xh <- paste0(s, "_hi")
    m1 <- rma(yi = x$logHR, sei = x$se, method = "REML"); m2 <- rma(yi = x$adj_logHR, sei = x$adj_se, method = "REML")
    st <- summary(coxph(as.formula(paste("Surv(time, event) ~", xh, "+ strata(cohort)")), v))$coefficients
    lr <- survdiff(as.formula(paste("Surv(time, event) ~", xh, "+ strata(cohort)")), v); wc <- 1 / x$C_se^2
    data.table(score = s, n = sum(x$n), events = sum(x$events), HR = exp(m1$b[1]), lo = exp(m1$ci.lb), hi = exp(m1$ci.ub), p = m1$pval, I2 = m1$I2,
               HR_strat = exp(st[1, 1]), p_strat = st[1, 5], logrank_p = pchisq(lr$chisq, 1, lower.tail = FALSE),
               adj_HR = exp(m2$b[1]), adj_lo = exp(m2$ci.lb), adj_hi = exp(m2$ci.ub), adj_p = m2$pval,
               C = sum(wc * x$C) / sum(wc), C_se = sqrt(1 / sum(wc)), dC_clin_mean = mean(x$C_clin_plus - x$C_clin)) }))
fwrite(pool, file.path(OUT, paste0("ps1_pooled", TAG, ".tsv")), sep = "\t")
pair <- rbindlist(lapply(setdiff(SC, "Signature"), function(cn) { r <- rbindlist(lapply(VC, function(k) { d <- al[cohort == k]
        jm <- summary(coxph(as.formula(paste0("Surv(time, event) ~ Signature_hi + ", cn, "_hi")), d))$coefficients
        B <- replicate(1000, sample(nrow(d), replace = TRUE))
        db <- apply(B, 2, function(i) hc(d[i], "Signature")$concordance - hc(d[i], cn)$concordance)
        data.table(cohort = k, sig_l = jm[1, 1], sig_se = jm[1, 3], cmp_l = jm[2, 1], cmp_se = jm[2, 3],
                   dC = hc(d, "Signature")$concordance - hc(d, cn)$concordance, dC_se = sd(db), r = cor(d$Signature, d[[cn]], method = "spearman")) }))
    a <- rma(yi = r$sig_l, sei = r$sig_se, method = "REML"); b <- rma(yi = r$cmp_l, sei = r$cmp_se, method = "REML")
    wv <- 1 / r$dC_se^2; dd <- sum(wv * r$dC) / sum(wv); se <- sqrt(1 / sum(wv))
    data.table(comparator = cn, rho_mean = mean(r$r), sig_HR_joint = exp(a$b[1]), sig_p_joint = a$pval, cmp_HR_joint = exp(b$b[1]), cmp_p_joint = b$pval,
               dC = dd, dC_lo = dd - 1.96 * se, dC_hi = dd + 1.96 * se, dC_p = 2 * pnorm(-abs(dd / se))) }))
fwrite(pair, file.path(OUT, paste0("ps1_pairwise", TAG, ".tsv")), sep = "\t")
## KM
cname <- c(TCGA = "TCGA-PRAD (training)", Stockholm = "Stockholm", CamCaP = "CamCaP", DKFZ = "DKFZ", Pooled3 = "Pooled validation (3 cohorts)")
km <- function(d, k, nm) { d <- copy(d); d[, grp := factor(ifelse(get(paste0(nm, "_hi")) == 1, "High", "Low"), levels = c("Low", "High"))]
    sdf <- if (k == "Pooled3") survdiff(Surv(time, event) ~ grp + strata(cohort), d) else survdiff(Surv(time, event) ~ grp, d)
    p <- pchisq(sdf$chisq, 1, lower.tail = FALSE); f <- surv_fit(Surv(time, event) ~ grp, data = d)
    g <- ggsurvplot(f, data = d, palette = c("#2166AC", "#D6604D"), legend.labs = c("Low", "High"), legend.title = "", risk.table = TRUE,
                    risk.table.height = 0.27, risk.table.fontsize = 3.2, censor.size = 2.5, xlab = "Months",
                    ylab = if (k == "TCGA") "PFI-free probability" else "BCR-free probability", title = sprintf("%s  |  %s", LAB[nm], cname[k]),
                    ggtheme = theme_bw(11), tables.theme = theme_cleantable(),
                    pval = sprintf("log-rank p = %s%s", formatC(p, format = "g", digits = 2), if (k == "Pooled3") " (stratified)" else ""), pval.size = 3.6,
                    pval.coord = c(0, 0.08), xlim = if (TRUNC_M > 0) c(0, TRUNC_M) else NULL, break.time.by = if (TRUNC_M > 0) 12 else NULL)
    png(file.path(FIG, sprintf("%s_%s.png", k, nm)), width = 1500, height = 1350, res = 230); print(g); dev.off() }
for (k in c(CO, "Pooled3")) for (nm in SC) km(if (k == "Pooled3") v else al[cohort == k], k, nm)
options(width = 230)
print(per[, .(cohort, score, ev = sprintf("%d/%d vs %d/%d", ev_high, n_high, ev_low, n_low), HR = sprintf("%.2f (%.2f-%.2f)", exp(logHR), exp(logHR - 1.96 * se), exp(logHR + 1.96 * se)),
              p = signif(p, 2), lr = signif(logrank_p, 2), adjHR = round(exp(adj_logHR), 2), adj_p = signif(adj_p, 2), C = round(C, 3), cc = sprintf("%.3f>%.3f", C_clin, C_clin_plus))])
print(pool, digits = 3); print(pair, digits = 3)
```

### `scripts/ps2_build_supp.py`

*132 lines.*


```python
#!/usr/bin/env python3
"""Supplementary results page (user request 2026-11-17): the locked 5-gene signature, GPS and CCP in the PTEN-intact subpopulation
(ps1), side by side with the whole non-major population of report v6 (ml14_v2_*). BODY (sections S1-S7) is also
imported by ml15 for report v6. Output: non-major-risk-PRAD/supplementary_PTEN_intact.html."""
import base64, csv, math, re

R = "/mnt/raid5/martinliu/PRAD"
OUT = f"{R}/non-major-risk-PRAD/supplementary_PTEN_intact.html"
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
CSS = re.search(r"<style>.*?</style>", open(f"{R}/non-major-risk-PRAD/research_log.html").read(), re.S).group(0)
CSS = CSS.replace("</style>", "figure{margin:10px 0;background:#fff;border:1px solid var(--line);border-radius:8px;padding:4px}"
                  "figure img{width:100%;height:auto;display:block}.g3{display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));gap:8px}</style>")
LAB = {"Signature": "5 基因 signature", "GPS": "GPS", "CCP": "CCP"}
SC = ["Signature", "GPS", "CCP"]
f = lambda x, d=2: f"{float(x):.{d}f}"
pv = lambda x: f"{float(x):.3f}" if float(x) >= 0.001 else f"{float(x):.1e}"


def table(head, rows):
    h = "".join(f'<th{" class=n" if i else ""}>{c}</th>' for i, c in enumerate(head))
    b = "".join("<tr>" + "".join(f'<td{" class=n" if i else ""}>{c}</td>' for i, c in enumerate(r)) + "</tr>" for r in rows)
    return f'<div class="tw"><table><tr>{h}</tr>{b}</table></div>'


def img(p):
    return f'<figure><img src="data:image/png;base64,{base64.b64encode(open(p, "rb").read()).decode()}" alt="Kaplan-Meier"></figure>'


hr = lambda r: (f'{math.exp(float(r["logHR"])):.2f} ({math.exp(float(r["logHR"]) - 1.96 * float(r["se"])):.2f}–'
                f'{math.exp(float(r["logHR"]) + 1.96 * float(r["se"])):.2f})')
sm = {r["cohort"]: r for r in rd(f"{R}/results/pten_branch/pt1_pten_summary.tsv")}
RES = {}
for t, a, b in (("60m", "_60m", "_60m"), ("full", "_full", "")):
    RES[t] = dict(per=rd(f"{R}/results/pten_supp/ps1_per_cohort{a}.tsv"), pool=rd(f"{R}/results/pten_supp/ps1_pooled{a}.tsv"),
                  pair=rd(f"{R}/results/pten_supp/ps1_pairwise{a}.tsv"), mpool=rd(f"{R}/results/ml/ml14_v2_pooled{b}.tsv"),
                  mpair=rd(f"{R}/results/ml/ml14_v2_pairwise{b}.tsv"), mper=rd(f"{R}/results/ml/ml14_v2_per_cohort{b}.tsv"))


def per_tab(rows, k):
    return table(["分數", "n", "高風險 事件/人數", "低風險 事件/人數", "HR 高 vs 低 (95% CI)", "p", "log-rank p", "校正後 HR", "校正 p", "C-index", "臨床 → 臨床 + 分組 C"],
                 [[LAB[r["score"]], r["n"], f'{r["ev_high"]}/{r["n_high"]}', f'{r["ev_low"]}/{r["n_low"]}', hr(r), pv(r["p"]), pv(r["logrank_p"]),
                   f'{math.exp(float(r["adj_logHR"])):.2f}', pv(r["adj_p"]), f(r["C"], 3), f'{f(r["C_clin"], 3)} → {f(r["C_clin_plus"], 3)}'] for r in rows if r["cohort"] == k])


def pool_cmp(t):
    m = {r["score"]: r for r in RES[t]["mpool"]}; rows = []
    for r in RES[t]["pool"]:
        a = m[r["score"]]
        for lab, x in (("全體 non-major（第六版）", a), ("<b>PTEN 正常</b>", r)):
            rows.append([LAB[r["score"]], lab, f'{x["n"]} / {x["events"]}', f'{f(x["HR"])} ({f(x["lo"])}–{f(x["hi"])})', pv(x["p"]), f'{float(x["I2"]):.0f}%',
                         pv(x["p_strat"]), f'{f(x["adj_HR"])} ({f(x["adj_lo"])}–{f(x["adj_hi"])})', pv(x["adj_p"]),
                         f'{f(x["C"], 3)} ({float(x["C"]) - 1.96 * float(x["C_se"]):.3f}–{float(x["C"]) + 1.96 * float(x["C_se"]):.3f})'])
    return table(["分數", "族群", "n / 事件", "合併 HR (95% CI)", "p", "I²", "分層 Cox p", "校正後 HR (95% CI)", "校正 p", "合併 C-index"], rows)


def pair_cmp(t):
    m = {r["comparator"]: r for r in RES[t]["mpair"]}; rows = []
    for r in RES[t]["pair"]:
        a = m[r["comparator"]]
        for lab, x in (("全體 non-major（第六版）", a), ("<b>PTEN 正常</b>", r)):
            rows.append([f'5 基因 signature vs {r["comparator"]}', lab, f'{f(x["sig_HR_joint"])} ({pv(x["sig_p_joint"])})', f'{f(x["cmp_HR_joint"])} ({pv(x["cmp_p_joint"])})',
                         f'{float(x["dC"]):+.3f} ({float(x["dC_lo"] if "dC_lo" in x else 0):+.3f} to {float(x["dC_hi"]):+.3f})', pv(x["dC_p"])])
    return table(["比較", "族群", "同一模型：signature HR (p)", "同一模型：對象 HR (p)", "C 差（signature − 對象，95% CI）", "p"], rows)


def tcga_cmp(t):
    rows = []
    for s in SC:
        a = next(r for r in RES[t]["mper"] if r["cohort"] == "TCGA" and r["score"] == s); b = next(r for r in RES[t]["per"] if r["cohort"] == "TCGA" and r["score"] == s)
        for lab, x in (("全體 non-major", a), ("<b>PTEN 正常</b>", b)):
            rows.append([LAB[s], lab, f'{x["n"]} / {x["events"]}', hr(x), pv(x["p"]), f'{math.exp(float(x["adj_logHR"])):.2f}', pv(x["adj_p"]), f(x["C"], 3)])
    return table(["分數", "族群", "n / 事件", "HR 高 vs 低 (95% CI)", "p", "校正後 HR", "校正 p", "C-index"], rows)


P = {r["score"]: r for r in RES["60m"]["pool"]}; M = {r["score"]: r for r in RES["60m"]["mpool"]}
KM = f"{R}/figures/pten_supp/km60"
s1 = table(["Cohort", "全體 non-major", "事件", "PTEN loss（排除）", "其中事件", "PTEN 正常", "事件", "PTEN 判定"],
           [[k, sm[k]["nonmajor"], sm[k]["events"], sm[k]["pten_loss"], sm[k]["pten_loss_events"], f'<b>{sm[k]["branch_n"]}</b>', f'<b>{sm[k]["branch_events"]}</b>',
             {"TCGA": "有害突變或 GISTIC2 −2", "Stockholm": "陣列 deep deletion + PTEN mRNA 降低", "CamCaP": "同 Stockholm", "DKFZ": "只有突變（無 deep deletion 資料）"}[k]]
            for k in ("TCGA", "Stockholm", "CamCaP", "DKFZ")])
BODY = f"""<h2>S1. PTEN 正常亞群</h2>
<p>PTEN loss 的判定沿用主線在各 cohort 判定 HRR/MMR 基因的同一套規則。</p>
{s1}
<p>DKFZ 沒有 deep deletion 資料，82 人中也沒有 PTEN 有害突變，因此 DKFZ 的結果與第六版相同。FDA 的 PTEN 缺失以 IHC（VENTANA SP218）判定，基因體 loss 只是代理指標。</p>

<h2>S2. Validation 合併結果（Stockholm + CamCaP + DKFZ，BCR，60 個月截斷）</h2>
{pool_cmp("60m")}
<div class="g3">{"".join(img(f"{KM}/Pooled3_{s}.png") for s in SC)}</div>

<h2>S3. 5 基因 signature 與 GPS、CCP 的直接比較</h2>
{pair_cmp("60m")}
<p>同一模型 = 兩個分數的高低分組同時放入 Cox 模型，各 cohort 以 REML 合併。C 差 = 連續分數的 Harrell C 差，各 cohort 1,000 次配對 bootstrap，反變異數加權合併。</p>

<h2>S4. TCGA-PRAD（訓練組，PFI，60 個月截斷）</h2>
<p>5 基因 signature 是在全體 385 人上訓練的，這裡的 PTEN 正常 309 人是訓練組的子集，數字屬於訓練組上的表現。</p>
{tcga_cmp("60m")}
<div class="g3">{"".join(img(f"{KM}/TCGA_{s}.png") for s in SC)}</div>

<h2>S5. 各 validation cohort（PTEN 正常）</h2>
{"".join(f"<h3>{k}</h3>" + per_tab(RES["60m"]["per"], k) + '<div class="g3">' + "".join(img(f"{KM}/{k}_{s}.png") for s in SC) + "</div>" for k in ("Stockholm", "CamCaP", "DKFZ"))}

<h2>S6. 敏感度分析：不截斷追蹤時間</h2>
{pool_cmp("full")}
{pair_cmp("full")}

<h2>S7. 摘要</h2>
<ul>
<li>移除 PTEN loss 後，5 基因 signature 的合併 HR 為 {f(P["Signature"]["HR"])}（{f(P["Signature"]["lo"])}–{f(P["Signature"]["hi"])}），p {pv(P["Signature"]["p"])}，I² {float(P["Signature"]["I2"]):.0f}%；全體 non-major 為 {f(M["Signature"]["HR"])}（p {pv(M["Signature"]["p"])}）。預後力沒有因移除 PTEN loss 而消失。</li>
<li>GPS（{f(P["GPS"]["HR"])}，p {pv(P["GPS"]["p"])}）與 CCP（{f(P["CCP"]["HR"])}，p {pv(P["CCP"]["p"])}）在 PTEN 正常亞群也維持顯著；三者的合併 C-index：signature {f(P["Signature"]["C"], 3)}、GPS {f(P["GPS"]["C"], 3)}、CCP {f(P["CCP"]["C"], 3)}。</li>
<li>校正 grade group（+ pT3）後，三個分數在 PTEN 正常亞群的合併 HR 都不顯著（signature p {pv(P["Signature"]["adj_p"])}）；全體 non-major 中 signature 校正後 p {pv(M["Signature"]["adj_p"])}。事件數減少（{M["Signature"]["events"]} → {P["Signature"]["events"]}）是可能原因之一。</li>
<li>限制：PTEN 以基因體代理指標判定，不是 IHC；DKFZ 無法排除 PTEN deep deletion；validation 都是原發腫瘤的 BCR。</li>
</ul>
"""
html = f"""<!doctype html>
<html lang="zh-Hant"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>PTEN-Intact Supplementary</title>{CSS}</head><body><main>
<h1>Supplementary：PTEN 正常亞群中各 signature 的表現</h1>
<p class="sub">Non-major risk PRAD · 2026-11-17 · 使用已鎖定的 5 基因 signature（未重新訓練）、GPS、CCP；方法同第六版報告（60 個月截斷、各 cohort 中位數分組）</p>
<div class="note"><b>背景：</b>FDA 於 2026-06-12 核准 capivasertib + abiraterone 用於 PTEN 缺失（IHC）的轉移性荷爾蒙敏感攝護腺癌，據報導 NCCN V1.2027 已列入。主線 non-major 定義依 NCCN v5.2026，沒有排除 PTEN loss。本補充分析把有基因體 PTEN loss 的病人移除，檢查各 signature 在 PTEN 正常亞群的表現。</div>
<div class="kpis">
<div class="kpi"><b>{f(P["Signature"]["HR"])}</b><span>5 基因 signature 合併 HR（PTEN 正常），p {pv(P["Signature"]["p"])}；全體 {f(M["Signature"]["HR"])}</span></div>
<div class="kpi"><b>{f(P["GPS"]["HR"])}</b><span>GPS，p {pv(P["GPS"]["p"])}；全體 {f(M["GPS"]["HR"])}</span></div>
<div class="kpi"><b>{f(P["CCP"]["HR"])}</b><span>CCP，p {pv(P["CCP"]["p"])}；全體 {f(M["CCP"]["HR"])}</span></div>
<div class="kpi"><b>{P["Signature"]["n"]} / {P["Signature"]["events"]}</b><span>validation 病人 / 60 個月內 BCR 事件（全體 {M["Signature"]["n"]} / {M["Signature"]["events"]}）</span></div>
</div>
{BODY}
<p class="sub">程式：<code>scripts/pt1_pten_calls.R</code>（PTEN 判定）、<code>scripts/ps1_pten_intact_eval.R</code>（評估；TRUNC_M=60 與 0）、<code>scripts/ps2_build_supp.py</code>（本頁）。結果 <code>results/pten_supp/</code>，圖 <code>figures/pten_supp/</code>。全體 non-major 數字來自第六版（<code>results/ml/ml14_v2_*</code>）。</p>
</main></body></html>"""
if __name__ == "__main__":
    open(OUT, "w").write(html)
    print(OUT, len(html))
```
