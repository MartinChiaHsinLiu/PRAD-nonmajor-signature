# 11. Extended, exploratory robustness analyses (v12 Supplementary S14) and the single-cell main result

v12 explicitly separates this section from the "formal manuscript": *"這一節是研究上的延伸，與正式 manuscript 版
（manuscript_flow.html）分開，未修改它"* ("this section is a research extension, kept separate from the formal manuscript
version; that version is not modified"). It is still fully reported here because it is exactly the kind of robustness evidence
a peer reviewer (or the authors, writing the Discussion/Limitations) will want the provenance for.

## S14.1 — honest, nested-cross-validated performance (`ex1_nested_cv_stability.R`)

Re-runs the **entire locked training procedure from scratch** (gene filter, Cox top-500, 500x stability selection, ridge
weights) inside 50 train/test splits (5-fold x 10 repeats) of the TCGA training data, instead of reusing the one full-data lock.
**Result**: the apparent TCGA C-index of 0.78 (main results) drops to an honest 0.63 — on par with GPS (0.64) and CCP (0.63) —
and no single re-run selects the same 5 genes as the lock (PTER and FEN1, the most frequent, are each selected in only about
half of the 50 re-runs). The *prognostic signal* is nonetheless stable: the 50 refit signatures are HR > 1 in validation almost
every time, so the biology is reproducible even though "these specific 5 genes" is not.

## S14.2 — is this just genomic instability / BRCAness? (`ex2_hrd_phenotype.R`)

TCGA: Knijnenburg et al. 2018 GDC PanCan-DDR `TCGA_DDR_Data_Resources.xlsx` (HRD score, FGA, LOH, aneuploidy, mutational
signature 3, PARPi7, RPS). Stockholm/CamCaP: FGA from the paper's own copy-number segments. DKFZ: WGS SV count, SCNA length,
TMB. **Result**: weak-to-moderate correlation with general genomic instability (TCGA rho 0.22-0.33), markedly weaker than GPS
(0.40-0.57) and CCP (0.36-0.51); no correlation with mutational-signature-3/PARPi7 (BRCAness-specific); adjusting for HRD score
or FGA does not shrink the signature's HR.

## S14.3 — biology after removing proliferation (`ex3_pathways.R`)

MSigDB Hallmark fgsea, ranked by Spearman rho with the score (raw, and **CCP-adjusted** = partial Spearman residual against CCP
rank, to remove the generic cell-cycle/proliferation axis CCP captures). **Result**: unadjusted, the signature tracks E2F
targets/G2M checkpoint/MYC targets (proliferation); after removing the CCP axis, what remains is **MYC_TARGETS_V2 up,
ANDROGEN_RESPONSE down** — i.e. a "MYC-high, AR-low" state, independent of proliferation per se.

## S14.4 — sensitivity to the non-major definition itself (`ex4_definition_sensitivity.R`)

Re-scores under alternative definitions (D1 mutation-visible-only, D2 deep-deletion-only, D3 + PTEN loss as major, "All
tumours" = no filter at all). **Result**: HR stays in a similar range (3.74-4.67 in TCGA) under every definition, including
"all tumours" — i.e. the signature is not *specific* to the non-major population; it behaves like a general prognostic score
that happened to be trained inside it. v12 flags this as something the paper's Discussion should address directly.

## S14.5 — harder endpoints and specimen types: Belfast and Moffitt (`ex5_belfast_moffitt.R`)

**Belfast (GSE116918)**: 248 diagnostic biopsies, radiotherapy + ADT, Almac DSA array; BCR and **metastasis** endpoints.
**Moffitt (GSE54460)**: 96 radical-prostatectomy FFPE RNA-seq (FPKM, small-RNA loci excluded before renormalising to TPM); BCR.
Both are expression-only (no DNA), so non-major status is unknown; analysed as all tumours (~81% would be non-major, per TCGA's
own rate). **Result**: the signature is **not prognostic** in either cohort (BCR or metastasis); GPS is prognostic in both.
Candidate explanations (not separable): array/FFPE measurement quality (Belfast's PTER measures near background; the signature
there is driven almost entirely by FEN1), specimen type (biopsy vs. prostatectomy) and treatment context (radiotherapy), or
genuine limited transportability — consistent with S14.1's finding that the specific 5 genes are not a stable selection.

## S14.6 and main result 6 — single-cell and spatial: where are the genes expressed, and is the score higher in malignant cells?

- `sc1_load_qc.R` -> `sc2_integrate_annotate.R` -> `sc3_clean_export_cnv.R` -> `sc4_infercnv.py` -> `sc5_malignant_call.R`: the
  shared scRNA-processing pipeline (QC, Harmony integration, clustering/annotation, inferCNV, and the final malignant-vs-benign
  luminal cell call) that produces `data/proc/sc/sc5_primary_annotated.rds` — **177,039 cells, 47 samples**, from three public
  primary-prostate-cancer scRNA datasets (**GSE181294, GSE193337, GSE157703**). This same processed object is reused by the
  separate PTEN/CAF research line (file 14 of this folder); it is documented here because `ex6`/`ex9` (immediately below) are
  its consumers for v12.
- `sp1_visium_preprocess.R`: Visium spatial preprocessing for **GSE278936** (Kiviaho 2024; 17 treatment-naive prostate-cancer +
  4 BPH sections) — QC, deconvolution, signature scoring; used by `ex6` for the spatial part of S14.6. (The PTEN-specific spatial
  follow-ups `sp2`-`sp5c` belong to the separate CAF study, file 14.)
- `ex6_sc_spatial.R` (**S14.6**): per cell type, % of cells expressing each gene and pseudobulk log2(CPM+1); malignant-vs-benign
  luminal comparisons (same patient's adjacent-normal tissue, same tumour's benign cells, healthy donors) and the Visium
  spot/section-level analysis.
- `ex9_sc_malignant_main.R` (**v12 main result 6, added 2026-11-28**): the depth-normalised pseudobulk version of the
  malignant-vs-benign comparison that corrects a sequencing-depth confound identified in the v11 S14.6 per-cell detection-rate
  statement (malignant luminal cells have ~5.7x the UMI/cell of other types, so raw "% cells expressing" is not comparable
  across cell types). **Result**: the signature score is higher in malignant luminal cells than in the same patient's
  adjacent-normal luminal cells (7/7 patients, p 0.016) and than healthy-donor luminal cells (p 0.008); the same-tumour benign
  luminal comparison is directionally concordant (5/7) but not significant (p 0.16). The effect is driven mainly by RPS6KA4
  (up) and SLC16A9 (down) in malignant cells, not all 5 genes moving together.
- `ex7_figures.R`: figures for `ex1`/`ex4`/`ex5`.
- `ex8_build_report_v11.py` / `ex10_build_report_v12.py`: the report builders that add S14 (v11) and then main result 6 + the
  S14.6 correction note (v12, the current report).


---

## Source code

### `scripts/ex1_nested_cv_stability.R`

*88 lines.*


```r
#!/usr/bin/env Rscript
# v11 extension 1: honest (nested cross-validated) performance of the signature training procedure in TCGA, and how much the selected
# genes and the validation performance depend on the particular training sample.
# Procedure = the locked procedure (public code R/07): TCGA non-major tumours with GDC STAR TPM (n 385, PFI), gene universe, sd > 0 and
#   mean TPM > 10 (recomputed inside each training fold), Cox score-test top 500, stability selection (500 x 50% LASSO-Cox at the
#   training-fold lambda.min), 5 most frequent genes if none >= 0.5, ridge Cox weights; score = sum(weight x log2(TPM + 1)).
# Outer loop: 5-fold x 10 repeats, stratified by event (50 fits). Every fit runs in its own worker with its own seed (reproducible; the
#   original run's RNG issue does not apply here).
# Evaluation in each test fold (60-month truncation, as in the main analyses): Harrell's C of the continuous score; HR of above vs at /
#   below the test-fold median. For comparison the same test folds are scored with the locked signature (trained on all TCGA, so
#   apparent), GPS and CCP (not trained in TCGA).
# Each fold signature is also applied to the three validation cohorts (non-major, cohort median, 60 months): HR, log-rank p, C.
# Inputs: public pipeline outputs (verified identical to the original analysis): github/test_run2/data/proc.
# Output: results/ex/ex1_folds.tsv, ex1_fold_signatures.tsv, ex1_gene_frequency.tsv, ex1_validation.tsv, ex1_summary.tsv.
Sys.setenv(PRAD_ROOT = "/mnt/raid5/martinliu/PRAD/github/PRAD-nonmajor-signature", PRAD_DATA = "/mnt/raid5/martinliu/PRAD/github/test_run2/data")
setwd(Sys.getenv("PRAD_ROOT")); source("R/00_setup.R")
suppressPackageStartupMessages({ library(survival); library(glmnet); library(parallel) })
OUT <- "/mnt/raid5/martinliu/PRAD/results/ex"; dir.create(OUT, showWarnings = FALSE)
M0 <- readRDS(file.path(PROC, "analysis_data.rds")); D <- M0$D
X <- read_tcga_tpm()
cl <- D$TCGA$clin[nonmajor == TRUE & sample %in% colnames(X)]
gu <- intersect(M0$genes, rownames(X)); A0 <- t(X[gu, cl$sample]); A0 <- A0[, apply(A0, 2, sd) > 0]
msg("TCGA: %d tumours, %d PFI events, %d genes", nrow(A0), sum(cl$event), ncol(A0))
score_z <- function(Z, time, event) {
    o <- order(-time); Z <- Z[o, , drop = FALSE]; t <- time[o]; e <- event[o]
    cs1 <- apply(Z, 2, cumsum); cs2 <- apply(Z^2, 2, cumsum); nr <- seq_along(t)
    idx <- ave(nr, t, FUN = max)
    ev <- which(e == 1); k <- idx[ev]
    m1 <- cs1[k, , drop = FALSE] / k; m2 <- cs2[k, , drop = FALSE] / k
    U <- colSums(Z[ev, , drop = FALSE] - m1); I <- colSums(m2 - m1^2)
    U / sqrt(I) }
train <- function(tr, seed) {
    set.seed(seed); A <- A0[tr, ]; A <- A[, apply(A, 2, sd) > 0 & colMeans(2^A - 1) > 10]; tm <- cl$time[tr]; ev <- cl$event[tr]; y <- Surv(tm, ev)
    top <- names(sort(abs(score_z(A, tm, ev)), decreasing = TRUE))[1:500]
    lam <- cv.glmnet(A[, top], y, family = "cox", alpha = 1, nfolds = 10)$lambda.min
    sel <- lapply(1:500, function(b) { i <- unlist(lapply(0:1, function(e) { w <- which(ev == e); sample(w, floor(length(w) / 2)) }))
        tb <- names(sort(abs(score_z(A[i, ], tm[i], ev[i])), decreasing = TRUE))[1:500]
        bb <- coef(glmnet(A[i, tb], y[i], family = "cox", alpha = 1, lambda = lam))[, 1]; names(bb)[bb != 0] })
    fq <- sort(table(unlist(sel)) / 500, decreasing = TRUE)
    genes <- names(fq)[fq >= 0.5]; if (length(genes) > 20) genes <- names(fq)[1:20]; if (length(genes) < 5) genes <- names(fq)[1:5]
    w <- coef(cv.glmnet(A[, genes, drop = FALSE], y, family = "cox", alpha = 0, nfolds = 10), s = "lambda.min")[, 1]
    list(w = w, freq = as.numeric(fq[genes]), top_freq = head(fq, 10)) }
## outer folds
set.seed(20261128); R <- 10; K <- 5
folds <- lapply(1:R, function(r) { f <- integer(nrow(cl)); for (e in 0:1) { w <- which(cl$event == e); f[w] <- sample(rep(1:K, length.out = length(w))) }; f })
jobs <- expand.grid(k = 1:K, r = 1:R)
fits <- mclapply(seq_len(nrow(jobs)), function(j) { f <- folds[[jobs$r[j]]]; train(which(f != jobs$k[j]), 1000 + j) }, mc.cores = min(NCORES, 22), mc.preschedule = FALSE)
stopifnot(!any(sapply(fits, inherits, "try-error")))
saveRDS(list(folds = folds, jobs = jobs, fits = fits), file.path(OUT, "ex1_fits.rds"))
## test-fold evaluation (60 months)
ev60 <- function(tm, ev) list(t = pmin(tm, TRUNC_M), e = as.integer(ev == 1 & tm <= TRUNC_M))
cidx <- function(t, e, s) concordance(Surv(t, e) ~ s, reverse = TRUE)$concordance
hr <- function(t, e, s) { g <- as.integer(s > median(s)); if (sum(e[g == 1]) == 0 || sum(e[g == 0]) == 0) return(c(NA, NA))
    a <- summary(coxph(Surv(t, e) ~ g))$coefficients; c(exp(a[1, 1]), a[1, 5]) }
sc_all <- scores(X[, cl$sample])
res <- rbindlist(lapply(seq_len(nrow(jobs)), function(j) { te <- which(folds[[jobs$r[j]]] == jobs$k[j]); w <- fits[[j]]$w
    s <- colSums(t(A0[te, names(w), drop = FALSE]) * w); z <- ev60(cl$time[te], cl$event[te])
    rbindlist(lapply(list(CV_signature = s, Locked_signature = sc_all$Signature[te], GPS = sc_all$GPS[te], CCP = sc_all$CCP[te]), function(v) {
        h <- hr(z$t, z$e, v); data.table(C = cidx(z$t, z$e, v), HR = h[1], p = h[2]) }), idcol = "score")[, `:=`(repeat_id = jobs$r[j], fold = jobs$k[j], n = length(te), events = sum(z$e))] }))
fwrite(res, file.path(OUT, "ex1_folds.tsv"), sep = "\t")
## pooled out-of-fold groups per repeat (each fold split at its own median; Cox stratified by fold)
oof <- rbindlist(lapply(1:R, function(r) { g <- numeric(nrow(cl)); for (k in 1:K) { j <- which(jobs$r == r & jobs$k == k); te <- which(folds[[r]] == k); w <- fits[[j]]$w
        s <- colSums(t(A0[te, names(w), drop = FALSE]) * w); g[te] <- as.integer(s > median(s)) }
    z <- ev60(cl$time, cl$event); a <- summary(coxph(Surv(z$t, z$e) ~ g + strata(folds[[r]])))$coefficients
    data.table(repeat_id = r, HR = exp(a[1, 1]), p = a[1, 5]) }))
fwrite(oof, file.path(OUT, "ex1_oof_hr.tsv"), sep = "\t")
## fold signatures and gene frequency
fs <- rbindlist(lapply(seq_len(nrow(jobs)), function(j) data.table(fit = j, repeat_id = jobs$r[j], fold = jobs$k[j], gene = names(fits[[j]]$w), weight = fits[[j]]$w, sel_freq = fits[[j]]$freq)))
fwrite(fs, file.path(OUT, "ex1_fold_signatures.tsv"), sep = "\t")
gf <- fs[, .(fits = .N, share = .N / nrow(jobs), mean_weight = mean(weight), in_locked = gene[1] %in% SIG$gene), by = gene][order(-fits)]
fwrite(gf, file.path(OUT, "ex1_gene_frequency.tsv"), sep = "\t"); print(head(gf, 20))
## fold signatures in the validation cohorts
VX <- list(Stockholm = D$Stockholm$X, CamCaP = D$CamCaP$X, DKFZ = read_dkfz_tpm())
va <- rbindlist(lapply(VC, function(k) { c2 <- D[[k]]$clin[nonmajor == TRUE]; Xk <- VX[[k]][, c2$sample]; z <- ev60(c2$time, c2$event)
    one <- function(w, tag, j = NA_integer_) { if (!all(names(w) %in% rownames(Xk))) return(data.table(cohort = k, sig = tag, fit = j, missing = paste(setdiff(names(w), rownames(Xk)), collapse = ",")))
        s <- colSums(Xk[names(w), , drop = FALSE] * w); g <- as.integer(s > median(s)); a <- summary(coxph(Surv(z$t, z$e) ~ g))$coefficients
        data.table(cohort = k, sig = tag, fit = j, missing = "", n = length(s), events = sum(z$e), HR = exp(a[1, 1]), lo = exp(a[1, 1] - 1.96 * a[1, 3]), hi = exp(a[1, 1] + 1.96 * a[1, 3]),
                   p = a[1, 5], logrank_p = pchisq(survdiff(Surv(z$t, z$e) ~ g)$chisq, 1, lower.tail = FALSE), C = cidx(z$t, z$e, s)) }
    rbind(one(W, "Locked"), rbindlist(lapply(seq_len(nrow(jobs)), function(j) one(fits[[j]]$w, "CV fold", j))), fill = TRUE) }), fill = TRUE)
fwrite(va, file.path(OUT, "ex1_validation.tsv"), sep = "\t")
## summary
sm <- rbind(res[, .(what = "test fold", C_median = median(C), C_q25 = quantile(C, 0.25), C_q75 = quantile(C, 0.75), HR_median = median(HR, na.rm = TRUE),
                    share_p05 = mean(p < 0.05, na.rm = TRUE)), by = score],
            oof[, .(score = "CV_signature", what = "out-of-fold groups per repeat", C_median = NA_real_, C_q25 = NA_real_, C_q75 = NA_real_, HR_median = median(HR), share_p05 = mean(p < 0.05))],
            va[sig == "CV fold", .(score = paste("CV fold signatures in", cohort[1]), what = "validation", C_median = median(C, na.rm = TRUE), C_q25 = quantile(C, 0.25, na.rm = TRUE),
                                   C_q75 = quantile(C, 0.75, na.rm = TRUE), HR_median = median(HR, na.rm = TRUE), share_p05 = mean(p < 0.05, na.rm = TRUE)), by = cohort][, -1])
fwrite(sm, file.path(OUT, "ex1_summary.tsv"), sep = "\t"); print(sm, digits = 3); print(va[sig == "Locked"], digits = 3)
```

### `scripts/ex2_hrd_phenotype.R`

*79 lines.*


```r
#!/usr/bin/env Rscript
# v11 extension 2: does the signature mark an HR-deficiency-like / genomically unstable phenotype in tumours without an NCCN alteration?
# Non-major tumours of each cohort, each cohort on its own (no pooling). Scores as in the main analyses (signature, GPS, CCP; no z-scores).
#   TCGA   DDR footprints of Knijnenburg et al. 2018 (GDC PanCan-DDR, TCGA_DDR_Data_Resources.xlsx, sheet "DDR footprints"): HRD score
#          (TAI + LST + LOH), its parts, fraction of genome altered / with LOH, aneuploidy score, number of segments, NMF mutational
#          signature 3 (mutSig3, HR-deficiency signature), mutation load, PARPi7 and RPS (expression-based DDR scores, as published).
#   Stockholm, CamCaP  fraction of the genome altered from the copy-number segments of the paper (|segment mean| > 0.2 x platform factor
#          of step 5: Stockholm 0.51, CamCaP 0.24; the same rule with factor 1 on TCGA SNP6 segments for comparison) and number of segments.
#   DKFZ   WGS structural variants (cBioPortal sv_data.txt): number of SVs (TRA / INV / DEL / DUP, without the SCNA records), fraction of
#          the genome in SCNA records; TMB. Samples without any SV record are left missing.
#   All    RPS (Pitroda et al. 2014) computed from expression: -(RIF1 + PARPBP + RAD51 + XRCC5), log2 values.
# Statistics: Spearman rho (two-sided p) of each score and each signature gene with each feature; Wilcoxon p and medians of high vs low
#   signature group (cohort median); Cox (PFI / BCR, 60 months) of the signature group adjusted for each feature (feature as continuous).
# Output: results/ex/ex2_spearman.tsv, ex2_groups.tsv, ex2_cox_adjusted.tsv, ex2_features.tsv; figures/ex/v11/ex2_hrd_rho.png.
Sys.setenv(PRAD_ROOT = "/mnt/raid5/martinliu/PRAD/github/PRAD-nonmajor-signature", PRAD_DATA = "/mnt/raid5/martinliu/PRAD/github/test_run2/data")
setwd(Sys.getenv("PRAD_ROOT")); source("R/00_setup.R")
suppressPackageStartupMessages({ library(survival); library(readxl); library(ggplot2); library(GenomicRanges) })
OUT <- "/mnt/raid5/martinliu/PRAD/results/ex"; FO <- "/mnt/raid5/martinliu/PRAD/figures/ex/v11"; dir.create(FO, recursive = TRUE, showWarnings = FALSE)
PR <- "/mnt/raid5/martinliu/PRAD"
D <- readRDS(file.path(PROC, "analysis_data.rds"))$D
sc <- fread(file.path(PROC, "scores.tsv"))
EX <- list(TCGA = read_tcga_tpm(), Stockholm = D$Stockholm$X, CamCaP = D$CamCaP$X, DKFZ = read_dkfz_tpm())
RPSG <- c("RIF1", "PARPBP", "RAD51", "XRCC5")
## genome-altered fraction from segments
fga <- function(seg, thr) { seg <- seg[chrom %in% c(1:22, paste0("chr", 1:22))]; seg[, len := loc.end - loc.start + 1]
    seg[, .(FGA = sum(len[abs(seg.mean) > thr]) / sum(len), n_segments = .N), by = ID] }
## TCGA DDR footprints
x <- suppressMessages(read_excel(file.path(PR, "data/raw/tcga/ddr_2018/TCGA_DDR_Data_Resources.xlsx"), "DDR footprints", col_names = FALSE))
h <- as.character(unlist(x[4, ])); x <- as.data.table(x[-(1:4), ]); setnames(x, h); x <- x[disease == "PRAD"]
FT <- c("HRD_Score", "HRD_TAI", "HRD_LST", "HRD_LOH", "CNA_frac_altered", "LOH_frac_altered", "aneuploidy_score", "CNA_n_segs", "mutSig3", "mutLoad_nonsilent", "PARPi7", "RPS")
ddr <- x[, c(list(sample = substr(`TCGA sample barcode`, 1, 12)), lapply(.SD, as.numeric)), .SDcols = FT]
ts <- fga(fread(file.path(CB, "prad_tcga_pan_can_atlas_2018", "data_cna_hg19.seg")), 0.2)[substr(ID, 14, 15) == "01"][, sample := substr(ID, 1, 12)]
ddr <- merge(ddr, ts[, .(sample, FGA_seg = FGA)], by = "sample", all = TRUE)
## Stockholm, CamCaP
calls <- fread(file.path(PROC, "nonmajor_validation_calls.tsv"))
cnf <- list(Stockholm = list(f = 0.51, file = "stockholm"), CamCaP = list(f = 0.24, file = "camcap"))
cn <- lapply(names(cnf), function(k) { s <- fga(fread(file.path(Sys.getenv("PRAD_ROOT"), "copy_number", sprintf("%s_segments_paper.tsv", cnf[[k]]$file))), 0.2 * cnf[[k]]$f)
    merge(calls[cohort == k, .(sample, ID)], s, by = "ID")[, .(sample, FGA_seg = FGA, n_segments)] }); names(cn) <- names(cnf)
## DKFZ
sv <- fread(file.path(CB, "prostate_dkfz_2018", "sv_data.txt"))[, pre := sub("[0-9]+$", "", Sv_VariantId)]
dsv <- sv[, .(SV_count = sum(pre != "SCNA"), FGA_scna = sum(Sv_Length[pre == "SCNA"]) / 2.88e9), by = .(sample = SampleId)]
dcs <- fread(file.path(CB, "prostate_dkfz_2018", "data_clinical_sample.txt"), skip = 4)[, .(sample = SAMPLE_ID, TMB = TMB_NONSYNONYMOUS)]
## assemble per cohort
feat <- list(TCGA = ddr, Stockholm = cn$Stockholm, CamCaP = cn$CamCaP, DKFZ = merge(dcs, dsv, by = "sample", all.x = TRUE))
dat <- rbindlist(lapply(CO, function(k) { s <- sc[cohort == k]; X <- EX[[k]]
    g <- as.data.table(t(X[G, s$sample])); rp <- if (all(RPSG %in% rownames(X))) -colSums(X[RPSG, s$sample]) else NA_real_
    d <- cbind(s, g, RPS_expr = rp); d <- merge(d, feat[[k]], by = "sample", all.x = TRUE); d[, cohort := k]
    melt(d, id.vars = c("cohort", "sample", "time", "event", "Signature", "GPS", "CCP", G), variable.name = "feature", value.name = "value", variable.factor = FALSE) }), fill = TRUE)
dat <- dat[!is.na(value)]
fwrite(dat, file.path(OUT, "ex2_features.tsv"), sep = "\t")
msg("features per cohort:"); print(dat[, .(n = .N), by = .(cohort, feature)][, .(features = paste(sprintf("%s(%d)", feature, n), collapse = " ")), by = cohort])
## Spearman
rho <- dat[, rbindlist(lapply(c("Signature", "GPS", "CCP", G), function(f) { r <- suppressWarnings(cor.test(get(f), value, method = "spearman", exact = FALSE))
    data.table(score = f, n = .N, rho = unname(r$estimate), p = r$p.value) })), by = .(cohort, feature)]
fwrite(rho, file.path(OUT, "ex2_spearman.tsv"), sep = "\t")
## high vs low groups
grp <- dat[, { hi <- Signature > median(Signature); .(n_high = sum(hi), n_low = sum(!hi), med_high = median(value[hi]), med_low = median(value[!hi]),
    wilcox_p = suppressWarnings(wilcox.test(value[hi], value[!hi])$p.value)) }, by = .(cohort, feature)]
fwrite(grp, file.path(OUT, "ex2_groups.tsv"), sep = "\t")
## Cox adjusted for each feature (60 months)
cx <- dat[, { t <- pmin(time, TRUNC_M); e <- as.integer(event == 1 & time <= TRUNC_M); hi <- as.integer(Signature > median(Signature))
    a <- summary(coxph(Surv(t, e) ~ hi))$coefficients; b <- tryCatch(summary(coxph(Surv(t, e) ~ hi + value))$coefficients, error = function(z) matrix(NA, 2, 5))
    .(n = .N, events = sum(e), HR = exp(a[1, 1]), p = a[1, 5], adj_HR = exp(b[1, 1]), adj_lo = exp(b[1, 1] - 1.96 * b[1, 3]), adj_hi = exp(b[1, 1] + 1.96 * b[1, 3]), adj_p = b[1, 5],
      feature_p = b[2, 5]) }, by = .(cohort, feature)]
fwrite(cx, file.path(OUT, "ex2_cox_adjusted.tsv"), sep = "\t")
options(width = 200); print(rho[score %in% c("Signature", "GPS", "CCP")][order(cohort, feature)], digits = 2); print(grp, digits = 3); print(cx, digits = 3)
## figure: bubble plot of rho (score / gene x feature), one panel per cohort
FL <- c(HRD_Score = "HRD score", HRD_TAI = "HRD: TAI", HRD_LST = "HRD: LST", HRD_LOH = "HRD: LOH", CNA_frac_altered = "FGA (published)", FGA_seg = "FGA (segments)",
        LOH_frac_altered = "LOH fraction", aneuploidy_score = "Aneuploidy score", CNA_n_segs = "CN segments (published)", n_segments = "CN segments",
        mutSig3 = "Mutational signature 3", mutLoad_nonsilent = "Mutation load", PARPi7 = "PARPi7 (published)", RPS = "RPS (published)", RPS_expr = "RPS (expression)",
        TMB = "TMB", SV_count = "SV count", FGA_scna = "FGA (SCNA, WGS)")
pd <- copy(rho)[, `:=`(feature = factor(FL[feature], rev(unname(FL))), score = factor(fifelse(score == "Signature", "5-gene signature", score), c("5-gene signature", "GPS", "CCP", G_ORDER)),
                       cohort = factor(CNAME[cohort], CNAME[CO]), lp = pmin(-log10(p), 8))]
g <- ggplot(pd, aes(score, feature)) + geom_point(aes(size = abs(rho), colour = rho)) + geom_text(data = pd[p < 0.05], aes(label = "*"), vjust = 0.75, size = 4) +
    facet_wrap(~cohort, nrow = 1, scales = "free_y") + scale_colour_gradient2(low = "#2166AC", mid = "grey92", high = "#B2182B", limits = c(-0.7, 0.7), oob = scales::squish, name = "Spearman rho") +
    scale_size_area(max_size = 7, limits = c(0, 0.75), oob = scales::squish, name = "|rho|") + labs(x = NULL, y = NULL, title = "Genomic instability / HRD features vs scores (non-major tumours, each cohort separately)",
    subtitle = "* p < 0.05 (two-sided Spearman)") + theme_bw(10) + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_blank())
ggsave(file.path(FO, "ex2_hrd_rho.png"), g, width = 15, height = 5.8, dpi = 170)
```

### `scripts/ex3_pathways.R`

*46 lines.*


```r
#!/usr/bin/env Rscript
# v11 extension 3: which biological programmes go with the signature, before and after removing proliferation (CCP), and with each gene.
# Non-major tumours, each cohort on its own. Genes: TCGA, DKFZ log2(TPM + 1) with mean TPM >= 1; Stockholm, CamCaP the HT-12 genes of the
#   gene universe. The 5 signature genes are removed from every ranking.
# Ranking statistic per gene: Spearman rho with the score (signature or one signature gene); "CCP-adjusted" = partial Spearman, i.e. the
#   Pearson correlation of the residuals of the ranks after regressing each on the rank of the CCP score.
# Gene sets: MSigDB Hallmark (msigdbr, human). fgsea (multilevel, minSize 15, maxSize 500, seed 20261128); BH FDR within each ranking.
# Output: results/ex/ex3_gsea.tsv; figures/ex/v11/ex3_hallmark_signature.png, ex3_hallmark_genes.png.
Sys.setenv(PRAD_ROOT = "/mnt/raid5/martinliu/PRAD/github/PRAD-nonmajor-signature", PRAD_DATA = "/mnt/raid5/martinliu/PRAD/github/test_run2/data")
setwd(Sys.getenv("PRAD_ROOT")); source("R/00_setup.R")
suppressPackageStartupMessages({ library(fgsea); library(msigdbr); library(ggplot2); library(parallel) })
OUT <- "/mnt/raid5/martinliu/PRAD/results/ex"; FO <- "/mnt/raid5/martinliu/PRAD/figures/ex/v11"
D <- readRDS(file.path(PROC, "analysis_data.rds"))$D; sc <- fread(file.path(PROC, "scores.tsv"))
EX <- list(TCGA = read_tcga_tpm(), Stockholm = D$Stockholm$X, CamCaP = D$CamCaP$X, DKFZ = read_dkfz_tpm())
hm <- msigdbr(species = "Homo sapiens", collection = "H"); HS <- split(hm$gene_symbol, hm$gs_name); names(HS) <- sub("HALLMARK_", "", names(HS))
msg("msigdbr %s, %d Hallmark sets", as.character(packageVersion("msigdbr")), length(HS))
res <- rbindlist(lapply(CO, function(k) { s <- sc[cohort == k]; X <- EX[[k]][, s$sample]
    if (k %in% c("TCGA", "DKFZ")) X <- X[rowMeans(2^X - 1) >= 1, ]
    X <- X[!is.na(rownames(X)) & rownames(X) != "" & !duplicated(rownames(X)), ]; X <- X[apply(X, 1, sd) > 0 & !(rownames(X) %in% G), ]; R <- t(apply(X, 1, rank))
    rc <- rank(s$CCP); resid <- function(v) residuals(lm(v ~ rc))
    Rr <- t(apply(R, 1, resid))
    tg <- c(list(Signature = s$Signature), lapply(setNames(G_ORDER, G_ORDER), function(g) EX[[k]][g, s$sample]))
    rbindlist(lapply(names(tg), function(f) { v <- rank(tg[[f]])
        r1 <- cor(t(R), v)[, 1]; r2 <- cor(t(Rr), resid(v))[, 1]
        rbindlist(lapply(list(unadjusted = r1, CCP_adjusted = r2), function(r) { set.seed(20261128)
            r <- r[!is.na(r) & !is.na(names(r))]; if (!length(r)) stop(f, " ", k, " empty ranking"); fg <- suppressWarnings(fgsea(HS, sort(r, decreasing = TRUE), minSize = 15, maxSize = 500))
            fg[, .(pathway, NES, pval, padj, size, leading = vapply(leadingEdge, function(z) paste(head(z, 8), collapse = ","), ""))] }), idcol = "adjust")[, `:=`(cohort = k, score = f, n_genes = nrow(X))] })) }))
fwrite(res, file.path(OUT, "ex3_gsea.tsv"), sep = "\t")
## consistency summary: FDR < 0.05 with the same sign in >= 3 of 4 cohorts
cons <- res[, .(n_pos = sum(padj < 0.05 & NES > 0), n_neg = sum(padj < 0.05 & NES < 0)), by = .(score, adjust, pathway)][n_pos >= 3 | n_neg >= 3]
options(width = 200); print(cons[order(score, adjust, -n_pos, -n_neg)], nrows = 300)
## figures
plt <- function(d, file, title, w, h) { d <- copy(d)[, `:=`(cohort = factor(CNAME[cohort], CNAME[CO]), lp = pmin(-log10(padj), 6))]
    od <- d[score == score[1] & adjust == "CCP_adjusted", .(m = mean(NES)), by = pathway][order(m), pathway]; d[, pathway := factor(pathway, od)]
    g <- ggplot(d, aes(cohort, pathway)) + geom_point(aes(size = lp, colour = NES)) + geom_point(data = d[padj < 0.05], shape = 1, aes(size = lp), colour = "black", stroke = 0.4) +
        facet_grid(~ panel) + scale_colour_gradient2(low = "#2166AC", mid = "grey92", high = "#B2182B", limits = c(-3, 3), oob = scales::squish) +
        scale_size_area(max_size = 5, name = "-log10 FDR") + labs(x = NULL, y = NULL, title = title, subtitle = "Black ring: FDR < 0.05. Signature genes removed from the ranking.") +
        theme_bw(8.5) + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"))
    ggsave(file, g, width = w, height = h, dpi = 170) }
d1 <- res[score == "Signature"][, panel := fifelse(adjust == "unadjusted", "Signature: unadjusted", "Signature: CCP-adjusted")][, panel := factor(panel, c("Signature: unadjusted", "Signature: CCP-adjusted"))]
plt(d1, file.path(FO, "ex3_hallmark_signature.png"), "Hallmark GSEA of genes correlated with the 5-gene signature (non-major tumours)", 8.5, 11)
d2 <- res[score != "Signature" & adjust == "CCP_adjusted"][, panel := factor(score, G_ORDER)][, score := "x"]
d2[, score := "x"]; d2 <- rbind(d2, res[score == "Signature" & adjust == "CCP_adjusted"][, panel := "Signature"], fill = TRUE)[, panel := factor(panel, c("Signature", G_ORDER))]
d2[, score := panel[1], by = NULL]
plt(d2, file.path(FO, "ex3_hallmark_genes.png"), "Hallmark GSEA of genes co-expressed with each signature gene, CCP-adjusted (non-major tumours)", 17, 11)
```

### `scripts/ex4_definition_sensitivity.R`

*66 lines.*


```r
#!/usr/bin/env Rscript
# v11 extension 4: sensitivity of the results to the non-major definition. Locked signature, GPS, CCP; high vs low = median of the
# group being analysed; 60 months; each cohort on its own.
# TCGA (training; numbers apparent), tumours with GDC STAR TPM and PFI:
#   D0  current definition (NCCN v5.2026 + tumour-agnostic targets)
#   D1  only alterations visible without copy-number data: deleterious HRR / MMR mutations, MSI-H, TMB >= 10, fusions, BRAF V600E
#       (deep deletions and ERBB2 amplification ignored; what a mutation-only cohort such as DKFZ can see)
#   D2  only deep deletions of the HRR / MMR genes (what a copy-number-only cohort such as Stockholm / CamCaP can see)
#   D3  D0 + PTEN loss counted as major (GISTIC -2 or truncating / hotspot mutation; capivasertib in PTEN-deficient mHSPC)
#   All all tumours (no DNA filter)
# Stockholm, CamCaP: D0; D3 = D0 + PTEN deep deletion (same calibrated threshold and own-mRNA confirmation as step 5); All = every
#   tumour with expression and BCR (no DNA filter). DKFZ: D0; D3 = D0 + truncating / hotspot PTEN mutation (no copy number).
# Output: results/ex/ex4_definition.tsv, ex4_group_sizes.tsv.
Sys.setenv(PRAD_ROOT = "/mnt/raid5/martinliu/PRAD/github/PRAD-nonmajor-signature", PRAD_DATA = "/mnt/raid5/martinliu/PRAD/github/test_run2/data")
setwd(Sys.getenv("PRAD_ROOT")); source("R/00_setup.R")
suppressPackageStartupMessages({ library(survival); library(GenomicRanges); library(TxDb.Hsapiens.UCSC.hg19.knownGene); library(org.Hs.eg.db) })
OUT <- "/mnt/raid5/martinliu/PRAD/results/ex"; TT <- "/mnt/raid5/martinliu/PRAD/github/test_run2/results/tables"
D <- readRDS(file.path(PROC, "analysis_data.rds"))$D
trunc <- c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Nonstop_Mutation", "Translation_Start_Site")
ev <- function(d) { d <- copy(d); truncate_fu(d); d }
eval_grp <- function(d, cohort, def) rbindlist(lapply(c("Signature", "GPS", "CCP"), function(f) { v <- d[[f]]; g <- as.integer(v > median(v))
    a <- summary(coxph(Surv(time, event) ~ g, d))$coefficients
    data.table(cohort = cohort, definition = def, score = f, n = nrow(d), events = sum(d$event), HR = exp(a[1, 1]), lo = exp(a[1, 1] - 1.96 * a[1, 3]),
               hi = exp(a[1, 1] + 1.96 * a[1, 3]), p = a[1, 5], logrank_p = pchisq(survdiff(Surv(time, event) ~ g, d)$chisq, 1, lower.tail = FALSE),
               C = concordance(Surv(d$time, d$event) ~ v, reverse = TRUE)$concordance) }))
res <- list()
## TCGA
XT <- read_tcga_tpm(); ca <- D$TCGA$clin[sample %in% colnames(XT)]
sca <- cbind(ca[, .(sample, time, event)], as.data.table(lapply(scores(XT[, ca$sample]), as.vector))); sca <- ev(sca)
calls <- fread(file.path(TT, "nonmajor_tcga_calls.tsv"))[, sample := substr(sample, 1, 12)]
alt <- fread(file.path(TT, "nonmajor_tcga_alterations.tsv"))[, sample := substr(sample, 1, 12)]
mut_major <- unique(alt[type != "deep_del", sample]); dd_major <- unique(alt[type == "deep_del", sample])
c1 <- calls[, .(sample, d1 = !(sample %in% mut_major | MSI_H | TMB_H | NTRK_RET_fusion | BRAF_V600E), d2 = !(sample %in% dd_major), d0 = nonmajor)]
TD <- file.path(CB, "prad_tcga_pan_can_atlas_2018")
cn <- fread(file.path(TD, "data_cna.txt"))[Hugo_Symbol == "PTEN"]; pc <- melt(cn[, -2], id.vars = "Hugo_Symbol")[value == -2, substr(as.character(variable), 1, 12)]
mu <- fread(file.path(TD, "data_mutations.txt"), select = c("Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode", "Hotspot"))[Hugo_Symbol == "PTEN"]
pm <- mu[Variant_Classification %in% trunc | Hotspot == 1, substr(Tumor_Sample_Barcode, 1, 12)]
c1[, pten := sample %in% c(pc, pm)][, d3 := d0 & !pten]
tc <- merge(sca, c1, by = "sample")
msg("TCGA with TPM + PFI: %d; D0 %d, D1 %d, D2 %d, D3 %d (PTEN loss among D0: %d)", nrow(tc), sum(tc$d0), sum(tc$d1), sum(tc$d2), sum(tc$d3), sum(tc$d0 & tc$pten))
res$TCGA <- rbind(eval_grp(tc[d0 == TRUE], "TCGA", "D0 current"), eval_grp(tc[d1 == TRUE], "TCGA", "D1 mutation-visible only"), eval_grp(tc[d2 == TRUE], "TCGA", "D2 deep-deletion only"),
                  eval_grp(tc[d3 == TRUE], "TCGA", "D3 current + PTEN loss = major"), eval_grp(tc, "TCGA", "All tumours"))
## Stockholm, CamCaP: PTEN deep deletion with the step-5 calibration
calg <- c("PTEN", "NKX3-1", "CHD1", "RB1", "TP53", "CDKN1B", "MAP3K7")
txg <- suppressMessages(genes(TxDb.Hsapiens.UCSC.hg19.knownGene)); txg$symbol <- suppressMessages(mapIds(org.Hs.eg.db, txg$gene_id, "SYMBOL", "ENTREZID"))
gr <- txg[txg$symbol %in% c(NCCN22, calg) & seqnames(txg) %in% paste0("chr", 1:22)]; seqlevels(gr) <- sub("chr", "", seqlevels(gr))
genecn <- function(seg) { s <- GRanges(as.character(seg$chrom), IRanges(seg$loc.start, seg$loc.end), id = seg$ID, v = seg$seg.mean)
    ov <- findOverlaps(gr, s); w <- width(pintersect(gr[queryHits(ov)], s[subjectHits(ov)]))
    data.table(gene = gr$symbol[queryHits(ov)], ID = s$id[subjectHits(ov)], v = s$v[subjectHits(ov)], w = w)[, .(cn = sum(v * w) / sum(w)), by = .(gene, ID)] }
th <- fread(file.path(TT, "nonmajor_validation_deepdel.tsv")); vcall <- fread(file.path(PROC, "nonmajor_validation_calls.tsv"))
for (k in c("Stockholm", "CamCaP")) { f <- file.path(Sys.getenv("PRAD_ROOT"), "copy_number", sprintf("%s_segments_paper.tsv", tolower(k)))
    x <- genecn(fread(f)); cv <- vcall[cohort == k]; o <- readRDS(file.path(PROC, "cohorts", paste0(k, ".rds")))
    ez <- (o$expr["PTEN", ] - mean(o$expr["PTEN", ], na.rm = TRUE)) / sd(o$expr["PTEN", ], na.rm = TRUE)  # own-mRNA confirmation as in step 5
    pd <- merge(x[gene == "PTEN" & cn <= th[cohort == k, threshold]], cv[, .(ID, sample)], by = "ID")[ez[sample] <= -1, sample]
    cl <- D[[k]]$clin; s <- cbind(cl[, .(sample, time, event, nonmajor)], as.data.table(lapply(scores(D[[k]]$X[, cl$sample]), as.vector))); s <- ev(s)
    s[, pten := sample %in% pd]
    msg("%s: all %d, D0 %d, PTEN deep deletion among D0 %d", k, nrow(s), sum(s$nonmajor), sum(s$nonmajor & s$pten))
    res[[k]] <- rbind(eval_grp(s[nonmajor == TRUE], k, "D0 current"), eval_grp(s[nonmajor == TRUE & !pten], k, "D3 current + PTEN loss = major"), eval_grp(s, k, "All tumours")) }
## DKFZ: PTEN mutations
m <- fread(file.path(CB, "prostate_dkfz_2018", "data_mutations.txt"), skip = "Hugo_Symbol")[Hugo_Symbol == "PTEN" & (Variant_Classification %in% trunc | (!is.na(Hotspot) & Hotspot == 1))]
cl <- D$DKFZ$clin; XD <- read_dkfz_tpm(); s <- cbind(cl[, .(sample, time, event)], as.data.table(lapply(scores(XD[, cl$sample]), as.vector))); s <- ev(s)
s[, pten := sample %in% m$Tumor_Sample_Barcode]; msg("DKFZ: D0 %d, PTEN mutation %d", nrow(s), sum(s$pten))
res$DKFZ <- rbind(eval_grp(s, "DKFZ", "D0 current"), eval_grp(s[pten == FALSE], "DKFZ", "D3 current + PTEN loss = major"))
r <- rbindlist(res); fwrite(r, file.path(OUT, "ex4_definition.tsv"), sep = "\t")
options(width = 200); print(r, digits = 3)
```

### `scripts/ex5_belfast_moffitt.R`

*57 lines.*


```r
#!/usr/bin/env Rscript
# v11 extension 5: the locked signature, GPS and CCP in two expression-only cohorts (no DNA data -> non-major status unknown; all tumours
# analysed; in TCGA about 81% of tumours are non-major), each cohort on its own.
#   Belfast  GSE116918: diagnostic BIOPSIES of 248 men treated with radical radiotherapy + ADT (Almac prostate DSA array; processed in
#            scripts/bk5_build_validation.R: sense fully-exonic probesets, highest-mean probeset per gene, values as distributed).
#            Endpoints: biochemical failure (BCR) and METASTASIS. Clinical: biopsy Gleason (<= 6 / 7 / >= 8; 3+4 vs 4+3 not given), cT, PSA.
#   Moffitt  GSE54460: radical prostatectomy FFPE, RNA-seq FPKM (TopHat2) -> TPM within sample over all genes except small-RNA
#            loci (MIR / SNOR / RNU ...; artefacts with ~60% of the FPKM mass), log2(TPM + 1). BCR. Clinical: Grade
#            Group, pT, PSA.
# High vs low = cohort median. Cox HR (95% CI), log-rank p, Harrell's C; multivariable Cox: group + Gleason category / Grade Group +
#   log2 PSA (+ pT3 in Moffitt). Belfast GPS without GSTM2 (not on the array); Belfast CCP 26 / 28 genes.
#   Follow-up truncated at 60 months (main rule); metastasis also with full follow-up (events are late).
# Output: results/ex/ex5_belfast_moffitt.tsv; figures/ex/v11/ex5_km_*.png.
Sys.setenv(PRAD_ROOT = "/mnt/raid5/martinliu/PRAD/github/PRAD-nonmajor-signature", PRAD_DATA = "/mnt/raid5/martinliu/PRAD/github/test_run2/data")
setwd(Sys.getenv("PRAD_ROOT")); source("R/00_setup.R")
suppressPackageStartupMessages({ library(survival); library(survminer); library(ggplot2) })
OUT <- "/mnt/raid5/martinliu/PRAD/results/ex"; FO <- "/mnt/raid5/martinliu/PRAD/figures/ex/v11"; P <- "/mnt/raid5/martinliu/PRAD/data/proc/bulk"
b <- readRDS(file.path(P, "Belfast.rds")); m <- readRDS(file.path(P, "Moffitt.rds"))
m$expr <- m$expr[rowSums(is.na(m$expr)) == 0, ]  # one missing value (MIR4426) -> gene dropped
# about 60% of the FPKM mass is small-RNA artefacts (MIR663A, MIR3687, MIR4461, ...); TPM is computed over the other genes
m$expr <- m$expr[!grepl("^(MIR[0-9]|SNOR|SCARNA|RNU|RN7S|RMRP$|RPPH1$|MTRNR|RNY|VTRNA)", rownames(m$expr)), ]
fp <- 2^m$expr - 1; tpm <- t(t(fp) / colSums(fp)) * 1e6; m$expr <- log2(tpm + 1)
cohorts <- list(Belfast = b, Moffitt = m)
# GPS with a missing gene (GSTM2 is not on the Belfast array): the gene is dropped from its module (weights of the others unchanged)
gps2 <- function(X) { f <- function(g, b) { k <- g %in% rownames(X); colSums(X[g[k], , drop = FALSE] * b[k]) }
    0.735 * f(c("BGN", "COL1A1", "SFRP4"), c(0.527, 0.457, 0.156)) - 0.368 * f(c("FLNC", "GSN", "TPM2", "GSTM2"), c(0.163, 0.504, 0.421, 0.394)) -
    0.352 * f(c("FAM13C", "KLK2", "AZGP1"), c(0.634, 1.079, 0.997)) + 0.095 * X["TPX2", ] }
scores <- function(X) list(Signature = colSums(X[names(W), , drop = FALSE] * W), GPS = gps2(X), CCP = colMeans(X[intersect(CCP, rownames(X)), , drop = FALSE]))
for (k in names(cohorts)) { X <- cohorts[[k]]$expr; msg("%s: %d genes x %d; signature genes missing: %s; GPS genes missing: %s; CCP %d / %d", k, nrow(X), ncol(X),
    paste(setdiff(G, rownames(X)), collapse = ","), paste(setdiff(c("BGN", "COL1A1", "SFRP4", "FLNC", "GSN", "TPM2", "GSTM2", "FAM13C", "KLK2", "AZGP1", "TPX2"), rownames(X)), collapse = ","),
    length(intersect(CCP, rownames(X))), length(CCP)) }
km <- function(d, f, title, file, ylab, tmax) { d <- copy(d); d[, grp := factor(ifelse(get(f) > median(get(f)), "High", "Low"), levels = c("Low", "High"))]
    p <- pchisq(survdiff(Surv(t, e) ~ grp, d)$chisq, 1, lower.tail = FALSE); fit <- surv_fit(Surv(t, e) ~ grp, data = d)
    g <- ggsurvplot(fit, data = d, palette = c("#2166AC", "#D6604D"), legend.labs = c("Low", "High"), legend.title = "", risk.table = TRUE, risk.table.height = 0.27,
                    risk.table.fontsize = 3.2, censor.size = 2.5, xlab = "Months", ylab = ylab, title = title, ggtheme = theme_bw(11), tables.theme = theme_cleantable(),
                    pval = sprintf("log-rank p = %s", formatC(p, format = "g", digits = 2)), pval.size = 3.6, pval.coord = c(0, 0.08), xlim = c(0, tmax), break.time.by = 12)
    png(file, width = 1500, height = 1350, res = 230); print(g); dev.off() }
res <- list()
for (k in names(cohorts)) { o <- cohorts[[k]]; cl <- as.data.table(o$clin); s <- as.data.table(lapply(scores(o$expr[, cl$sample]), as.vector)); d0 <- cbind(cl, s)
    d0[, lpsa := log2(psa + 0.1)]
    if (k == "Belfast") { d0[, gcat := gleason_cat]; adj <- c("gcat", "lpsa"); eps <- list(BCR = c("bcr_time_m", "bcr_event"), Metastasis = c("met_time_m", "met_event")) }
    else { d0[, `:=`(gcat = factor(pmin(grade_group, 4)), pT3 = as.integer(pT %in% c("T3a", "T3b+")))]; adj <- c("gcat", "lpsa", "pT3"); eps <- list(BCR = c("bcr_time_m", "bcr_event")) }
    for (ep in names(eps)) for (tr in c(60, Inf)) { if (ep == "BCR" && is.infinite(tr)) next
        d <- d0[!is.na(get(eps[[ep]][1])) & get(eps[[ep]][1]) > 0]; d[, `:=`(t = pmin(get(eps[[ep]][1]), tr), e = as.integer(get(eps[[ep]][2]) == 1 & get(eps[[ep]][1]) <= tr))]
        for (f in c("Signature", "GPS", "CCP")) { d[, hi := as.integer(get(f) > median(get(f)))]
            a <- summary(coxph(Surv(t, e) ~ hi, d))$coefficients; dc <- d[complete.cases(d[, adj, with = FALSE])]
            mm <- summary(coxph(as.formula(paste("Surv(t, e) ~ hi +", paste(adj, collapse = " + "))), dc))
            res[[paste(k, ep, tr, f)]] <- data.table(cohort = k, endpoint = ep, follow_up = if (is.finite(tr)) "60 months" else "full", score = f, n = nrow(d), events = sum(d$e),
                HR = exp(a[1, 1]), lo = exp(a[1, 1] - 1.96 * a[1, 3]), hi = exp(a[1, 1] + 1.96 * a[1, 3]), p = a[1, 5],
                logrank_p = pchisq(survdiff(Surv(t, e) ~ hi, d)$chisq, 1, lower.tail = FALSE), C = concordance(Surv(t, e) ~ get(f), data = d, reverse = TRUE)$concordance,
                adj = paste(adj, collapse = " + "), n_adj = nrow(dc), events_adj = sum(dc$e), adj_HR = mm$conf.int["hi", 1], adj_lo = mm$conf.int["hi", 3], adj_hi = mm$conf.int["hi", 4], adj_p = mm$coefficients["hi", 5])
            if (f == "Signature") km(d, f, sprintf("5-gene signature  |  %s, %s (%s)", k, ep, if (is.finite(tr)) "60 months" else "full follow-up"),
                                     file.path(FO, sprintf("ex5_km_%s_%s_%s.png", k, ep, if (is.finite(tr)) "60" else "full")), sprintf("%s-free probability", ep), if (is.finite(tr)) tr else 150) } } }
r <- rbindlist(res); fwrite(r, file.path(OUT, "ex5_belfast_moffitt.tsv"), sep = "\t")
options(width = 220); print(r[, .(cohort, endpoint, follow_up, score, n, events, HR = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi), p = signif(p, 2), lr = signif(logrank_p, 2), C = round(C, 3),
                                  adjHR = sprintf("%.2f (%.2f-%.2f)", adj_HR, adj_lo, adj_hi), adj_p = signif(adj_p, 2), n_adj)])
```

### `scripts/ex6_sc_spatial.R`

*79 lines.*


```r
#!/usr/bin/env Rscript
# v11 extension 6 (user permission 2026-11-28 to use the project's own processed scRNA / Visium objects): where are the 5 signature genes
# expressed, and is the signature higher in malignant than in benign epithelium?
# scRNA: data/proc/sc/sc5_primary_annotated.rds (GSE181294, GSE193337, GSE157703; 177,039 cells, 47 samples; celltype_major incl.
#   Malignant_luminal = CNV / marker-confirmed). Per cell type: % cells with > 0 counts, mean log-normalised expression; pseudobulk
#   (sum of counts per sample x cell type, >= 20 cells) -> log2(CPM + 1), median over samples.
#   Malignant vs benign luminal: per tumour sample with >= 20 malignant and >= 20 benign luminal cells, pseudobulk log2(CPM + 1) of each
#   gene and the signature (sum weight x log2(CPM + 1)); paired Wilcoxon over samples. Also malignant luminal of tumour samples vs
#   luminal cells of healthy donors (unpaired, sample level).
# Visium: data/proc/spatial/sp1_visium.rds (GSE278936, Kiviaho 2024; 17 treatment-naive PCa + 4 BPH sections; spot fractions from the
#   NNLS deconvolution of sp1). Spot log2(CPM + 1); signature per spot. Per section (each on its own): Spearman of signature / genes with
#   the epithelial, malignant-luminal, fibroblast, smooth-muscle and immune fractions; summary = median and range over sections.
#   Section level: signature of epithelium-rich spots (epithelial fraction >= 0.5) pooled per section, PCa vs BPH sections (Wilcoxon).
# Output: results/ex/ex6_sc_celltype.tsv, ex6_sc_malignant.tsv, ex6_visium_rho.tsv, ex6_visium_sections.tsv; figures/ex/v11/ex6_*.png.
Sys.setenv(PRAD_ROOT = "/mnt/raid5/martinliu/PRAD/github/PRAD-nonmajor-signature", PRAD_DATA = "/mnt/raid5/martinliu/PRAD/github/test_run2/data")
setwd(Sys.getenv("PRAD_ROOT")); source("R/00_setup.R")
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(ggplot2) })
OUT <- "/mnt/raid5/martinliu/PRAD/results/ex"; FO <- "/mnt/raid5/martinliu/PRAD/figures/ex/v11"; PP <- "/mnt/raid5/martinliu/PRAD/data/proc"
## scRNA
o <- readRDS(file.path(PP, "sc", "sc5_primary_annotated.rds")); md <- as.data.table(o@meta.data, keep.rownames = "cell")
cnt <- LayerData(o, assay = "RNA", layer = "counts"); dat <- LayerData(o, assay = "RNA", layer = "data")
stopifnot(all(G %in% rownames(cnt)))
ct <- md[, .(n_cells = .N), by = celltype_major]
pct <- rbindlist(lapply(G_ORDER, function(g) md[, .(gene = g, pct = 100 * mean(cnt[g, cell] > 0), mean_expr = mean(dat[g, cell])), by = celltype_major]))
md[, key := paste(sample, celltype_major, sep = "|")]
keys <- md[, .N, by = key][N >= 20, key]
A <- sparseMatrix(i = match(md$key[md$key %in% keys], keys), j = which(md$key %in% keys), x = 1, dims = c(length(keys), ncol(cnt)))
pb <- as.matrix(cnt %*% t(A)); colnames(pb) <- keys; lpb <- log2(t(t(pb) / colSums(pb)) * 1e6 + 1)
pbs <- rbindlist(lapply(G_ORDER, function(g) data.table(gene = g, kk = keys, v = lpb[g, ])))[, celltype_major := sub(".*\\|", "", kk)][, .(pb_median_log2cpm = median(v), n_samples = .N), by = .(gene, celltype_major)]
sct <- merge(merge(pct, pbs, by = c("gene", "celltype_major")), ct, by = "celltype_major")
fwrite(sct, file.path(OUT, "ex6_sc_celltype.tsv"), sep = "\t")
sigpb <- colSums(lpb[names(W), ] * W)
sinfo <- unique(md[, .(sample, condition, dataset)])
pk <- data.table(kk = keys, sample = sub("\\|.*", "", keys), celltype_major = sub(".*\\|", "", keys), Signature = sigpb, t(lpb[G_ORDER, ]))
pk <- merge(pk, sinfo, by = "sample")
pm <- dcast(pk[celltype_major %in% c("Malignant_luminal", "Luminal") & condition == "tumor"], sample ~ celltype_major, value.var = c("Signature", G_ORDER))
pm <- pm[complete.cases(pm)]
mal <- rbindlist(lapply(c("Signature", G_ORDER), function(f) { a <- pm[[paste0(f, "_Malignant_luminal")]]; b <- pm[[paste0(f, "_Luminal")]]
    h <- pk[celltype_major == "Luminal" & condition == "healthy", get(f)]; mm <- pk[celltype_major == "Malignant_luminal" & condition == "tumor", get(f)]
    data.table(feature = f, n_paired = length(a), median_malignant = median(a), median_benign_same_tumour = median(b), median_diff = median(a - b), higher_in_malignant = sum(a > b),
               paired_wilcox_p = if (length(a) >= 3) wilcox.test(a, b, paired = TRUE)$p.value else NA_real_, n_healthy_samples = length(h), n_malignant_samples = length(mm),
               median_healthy_luminal = median(h), unpaired_wilcox_p = wilcox.test(mm, h)$p.value) }))
fwrite(mal, file.path(OUT, "ex6_sc_malignant.tsv"), sep = "\t"); fwrite(pk, file.path(OUT, "ex6_sc_pseudobulk.tsv"), sep = "\t")
options(width = 200); print(sct[order(gene, -pb_median_log2cpm)], digits = 3); print(mal, digits = 3)
OD <- c("Malignant_luminal", "Luminal", "Basal", "Club", "Fibroblast", "SMC_Pericyte", "Endothelial", "T", "NK", "B", "Plasma", "Myeloid", "Mast", "pDC")
g <- ggplot(sct[, `:=`(celltype_major = factor(celltype_major, rev(OD)), gene = factor(gene, G_ORDER))], aes(gene, celltype_major)) +
    geom_point(aes(size = pct, colour = pb_median_log2cpm)) + scale_colour_viridis_c(name = "Pseudobulk\nlog2(CPM+1)\nmedian") + scale_size_area(max_size = 9, name = "% cells > 0") +
    labs(x = NULL, y = NULL, title = "Signature genes by cell type", subtitle = "Primary PCa scRNA (GSE181294, GSE193337, GSE157703): 177,039 cells, 47 samples") + theme_bw(10)
ggsave(file.path(FO, "ex6_sc_dotplot.png"), g, width = 7.8, height = 5.6, dpi = 180)
pl <- melt(pm, id.vars = "sample", measure.vars = c("Signature_Luminal", "Signature_Malignant_luminal"))[, variable := factor(fifelse(grepl("Malignant", variable), "Malignant luminal", "Benign luminal"), c("Benign luminal", "Malignant luminal"))]
g <- ggplot(pl, aes(variable, value, group = sample)) + geom_line(colour = "grey60") + geom_point(size = 2, colour = "#c0392b") +
    labs(x = NULL, y = "Signature (pseudobulk log2 CPM)", title = "Malignant vs benign luminal cells of the same tumour sample",
         subtitle = sprintf("%d samples, paired Wilcoxon p = %s", nrow(pm), formatC(mal[feature == "Signature", paired_wilcox_p], format = "g", digits = 2))) + theme_bw(10)
ggsave(file.path(FO, "ex6_sc_malignant_paired.png"), g, width = 4.6, height = 4.6, dpi = 180)
rm(o, cnt, dat); invisible(gc())
## Visium
v <- readRDS(file.path(PP, "spatial", "sp1_visium.rds")); pos <- v$pos; cm <- v$cnt[, pos$spot]
stopifnot(all(G %in% rownames(cm)))
lc <- log2(t(t(as.matrix(cm[G, ])) / pos$umi) * 1e6 + 1)
pos[, Signature := colSums(lc[names(W), ] * W)]; for (g in G) pos[, (g) := lc[g, ]]
pos[, f_immune := f_B + f_T + f_NK + f_Myeloid + f_Plasma + f_Mast]
FR <- c(f_epi = "Epithelial", f_Malignant_luminal = "Malignant luminal", f_fib = "Fibroblast", f_SMC = "Smooth muscle", f_immune = "Immune")
vr <- rbindlist(lapply(c("Signature", G_ORDER), function(f) pos[, rbindlist(lapply(names(FR), function(fr) data.table(fraction = FR[fr], rho = suppressWarnings(cor(get(f), get(fr), method = "spearman")))))
    , by = .(section, group)][, feature := f]))
fwrite(vr, file.path(OUT, "ex6_visium_rho.tsv"), sep = "\t")
print(vr[, .(sections = .N, median_rho = median(rho, na.rm = TRUE), min = min(rho, na.rm = TRUE), max = max(rho, na.rm = TRUE)), by = .(group, feature, fraction)][order(feature, fraction, group)], digits = 2)
er <- pos[f_epi >= 0.5]; secs <- unique(er$section)
vs <- rbindlist(lapply(secs, function(s) { i <- er$spot[er$section == s]; x <- Matrix::rowSums(cm[G, i, drop = FALSE]); u <- sum(er[section == s, umi])
    l <- log2(x / u * 1e6 + 1); data.table(section = s, group = er[section == s, group[1]], n_spots = length(i), Signature = sum(l[names(W)] * W), t(l[G_ORDER])) }))
fwrite(vs, file.path(OUT, "ex6_visium_sections.tsv"), sep = "\t"); print(vs, digits = 3)
print(vs[, lapply(.SD, median), by = group, .SDcols = c("Signature", G_ORDER)], digits = 3)
cat("Wilcoxon PCa vs BPH (epithelium-rich pseudobulk):", sapply(c("Signature", G_ORDER), function(f) signif(wilcox.test(vs[group != "BPH", get(f)], vs[group == "BPH", get(f)])$p.value, 2)), "\n")
g <- ggplot(vr[, `:=`(feature = factor(fifelse(feature == "Signature", "5-gene signature", feature), c("5-gene signature", G_ORDER)), group = fifelse(group == "BPH", "BPH", "PCa"))],
            aes(fraction, rho, colour = group)) + geom_hline(yintercept = 0, colour = "grey60") + geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.6), size = 1.3) +
    facet_wrap(~feature, nrow = 1) + scale_colour_manual(values = c(BPH = "#7f8c8d", PCa = "#c0392b"), name = NULL) +
    labs(x = NULL, y = "Spearman rho within section (spots)", title = "Visium (GSE278936): signature / genes vs spot composition, each section separately") +
    theme_bw(9.5) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(FO, "ex6_visium_rho.png"), g, width = 14, height = 4.4, dpi = 170)
```

### `scripts/ex7_figures.R`

*45 lines.*


```r
#!/usr/bin/env Rscript
# v11 figures for extensions 1, 4 and 5 (from the tables of ex1, ex4, ex5).
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
R <- "/mnt/raid5/martinliu/PRAD/results/ex"; FO <- "/mnt/raid5/martinliu/PRAD/figures/ex/v11"
L <- c("PTER", "SLC16A9", "FEN1", "GHDC", "RPS6KA4")
## ex1 (a) test-fold C
f <- fread(file.path(R, "ex1_folds.tsv"))[, score := factor(c(CV_signature = "Procedure re-run\nin training folds", Locked_signature = "Locked signature\n(apparent)", GPS = "GPS", CCP = "CCP")[score],
    c("Procedure re-run\nin training folds", "Locked signature\n(apparent)", "GPS", "CCP"))]
g <- ggplot(f, aes(score, C)) + geom_hline(yintercept = 0.5, linetype = 2, colour = "grey50") + geom_boxplot(outlier.shape = NA, fill = "grey92") +
    geom_jitter(width = 0.15, size = 1, alpha = 0.6, colour = "#c0392b") + labs(x = NULL, y = "Harrell's C in the test fold (PFI, 60 months)",
    title = "TCGA non-major: nested cross-validation (5-fold x 10 repeats)", subtitle = "Each point = one test fold (77 tumours, about 13 events)") + theme_bw(10)
ggsave(file.path(FO, "ex1_cv_c.png"), g, width = 6.6, height = 4.6, dpi = 180)
## ex1 (b) fold signatures in validation
v <- fread(file.path(R, "ex1_validation.tsv"))[is.na(missing) | missing == ""]
fs <- fread(file.path(R, "ex1_fold_signatures.tsv"))[, .(overlap = sum(gene %in% L)), by = fit]
v <- merge(v, fs, by = "fit", all.x = TRUE)[, cohort := factor(cohort, c("Stockholm", "CamCaP", "DKFZ"))]
g <- ggplot(v[sig == "CV fold"], aes(cohort, HR)) + geom_hline(yintercept = 1, linetype = 2, colour = "grey50") + geom_boxplot(outlier.shape = NA, fill = "grey92", width = 0.5) +
    geom_jitter(aes(colour = factor(overlap)), width = 0.15, size = 1.6) + geom_point(data = v[sig == "Locked"], shape = 23, size = 4, fill = "#f1c40f", colour = "black") +
    scale_y_log10() + scale_colour_viridis_d(name = "Genes shared\nwith the locked\nsignature", end = 0.9) +
    labs(x = NULL, y = "HR high vs low (log scale, 60 months)", title = "The 50 fold signatures in the validation cohorts", subtitle = "Yellow diamond = locked signature") + theme_bw(10)
ggsave(file.path(FO, "ex1_fold_validation.png"), g, width = 6.4, height = 4.6, dpi = 180)
## ex1 (c) gene frequency
gf <- fread(file.path(R, "ex1_gene_frequency.tsv"))[1:15][, gene := factor(gene, rev(gene))]
g <- ggplot(gf, aes(share, gene, fill = in_locked)) + geom_col() + scale_fill_manual(values = c(`TRUE` = "#c0392b", `FALSE` = "grey60"), labels = c(`TRUE` = "in locked signature", `FALSE` = "other"), name = NULL) +
    scale_x_continuous(labels = scales::percent) + labs(x = "Share of the 50 fold signatures", y = NULL, title = "Genes selected when the procedure is re-run on 80% of TCGA") + theme_bw(10)
ggsave(file.path(FO, "ex1_gene_frequency.png"), g, width = 6.4, height = 4.6, dpi = 180)
## forest helper
forest <- function(d, file, title, h) { d <- copy(d)[, `:=`(ne = !is.finite(hi) | hi > 1e3)]
    d[, txt := fifelse(ne, "not estimable", sprintf("%.2f (%.2f-%.2f)  p %s", HR, lo, hi, formatC(p, format = "g", digits = 2)))]
    d[, `:=`(HR2 = fifelse(ne, NA_real_, HR), lo2 = fifelse(ne, NA_real_, pmax(lo, 0.1)), hi2 = fifelse(ne, NA_real_, pmin(hi, 30)))]
    g <- ggplot(d, aes(HR2, lab, colour = score)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
        geom_errorbar(aes(xmin = lo2, xmax = hi2), width = 0.25, orientation = "y", position = position_dodge(0.6), na.rm = TRUE) +
        geom_point(position = position_dodge(0.6), size = 2.2, na.rm = TRUE) + geom_text(aes(x = 40, label = txt), hjust = 0, size = 2.7, position = position_dodge(0.6), show.legend = FALSE) +
        facet_grid(panel ~ ., scales = "free_y", space = "free_y") + scale_x_log10(limits = c(0.1, 3000), breaks = c(0.2, 0.5, 1, 2, 5, 10, 20)) +
        scale_colour_manual(values = c("5-gene signature" = "#c0392b", GPS = "#2980b9", CCP = "#27ae60"), name = NULL) +
        labs(x = "HR high vs low (log scale; CI truncated at 0.1 and 30)", y = NULL, title = title) + theme_bw(9.5) + theme(strip.text.y = element_text(angle = 0), legend.position = "top")
    ggsave(file, g, width = 9.5, height = h, dpi = 180) }
SC <- c(Signature = "5-gene signature", GPS = "GPS", CCP = "CCP")
d4 <- fread(file.path(R, "ex4_definition.tsv"))[, `:=`(score = factor(SC[score], rev(SC)), panel = factor(cohort, c("TCGA", "Stockholm", "CamCaP", "DKFZ")))]
d4[, lab := factor(sprintf("%s (n %d / %d)", definition, n, events), rev(unique(sprintf("%s (n %d / %d)", definition, n, events))))]
forest(d4, file.path(FO, "ex4_definition_forest.png"), "Non-major definition: sensitivity (60 months; TCGA = training, apparent)", 9)
d5 <- fread(file.path(R, "ex5_belfast_moffitt.tsv"))[, `:=`(score = factor(SC[score], rev(SC)), panel = cohort)]
d5[, lab := factor(sprintf("%s, %s (n %d / %d)", endpoint, follow_up, n, events), rev(unique(sprintf("%s, %s (n %d / %d)", endpoint, follow_up, n, events))))]
forest(d5, file.path(FO, "ex5_forest.png"), "Expression-only cohorts (all tumours): Belfast biopsies (RT + ADT), Moffitt prostatectomies", 5)
```

### `scripts/ex8_build_report_v11.py`

*242 lines.*


```python
#!/usr/bin/env python3
"""Report v11 (user request 2026-11-28): v10 + new supplementary section S14 "research extensions" (exploratory; ex1-ex6), separate from
the formal manuscript version (manuscript_flow.html, not touched). Everything else is the saved v10 file (not rebuilt); the version history
becomes S15 and gets the v10 change note.
Output: non-major-risk-PRAD/report_signature_training_validation_v11.html."""
import base64, csv, statistics as st

R = "/mnt/raid5/martinliu/PRAD"
V10 = f"{R}/non-major-risk-PRAD/report_signature_training_validation_v10.html"
OUT = f"{R}/non-major-risk-PRAD/report_signature_training_validation_v11.html"
E = f"{R}/results/ex"; F = f"{R}/figures/ex/v11"
h = open(V10).read()
rd = lambda f: list(csv.DictReader(open(f"{E}/{f}"), delimiter="\t"))
CN = {"TCGA": "TCGA（training）", "Stockholm": "Stockholm", "CamCaP": "CamCaP", "DKFZ": "DKFZ", "Belfast": "Belfast", "Moffitt": "Moffitt"}
SC = {"Signature": "5 基因 signature", "GPS": "GPS", "CCP": "CCP"}


def img(name, alt=""):
    return f'<figure><img src="data:image/png;base64,{base64.b64encode(open(f"{F}/{name}", "rb").read()).decode()}" alt="{alt}"></figure>'


def pv(x):
    x = float(x)
    return f"{x:.3f}" if x >= 0.001 else f"{x:.1e}"


def bold(s, c):
    return f"<b>{s}</b>" if c else s


def hrci(r, a="HR", lo="lo", hi="hi"):
    if float(r[hi]) > 1e3 or r[hi] in ("Inf", "NA", ""):
        return "無法估計"
    return f"{float(r[a]):.2f} ({float(r[lo]):.2f}–{float(r[hi]):.2f})"


def sub(old, new):
    global h
    assert h.count(old) == 1, old
    h = h.replace(old, new)


## E1 nested CV
fo = rd("ex1_folds.tsv"); oof = rd("ex1_oof_hr.tsv"); gf = rd("ex1_gene_frequency.tsv"); va = rd("ex1_validation.tsv")
q = lambda v, p: st.quantiles(v, n=4)[0 if p == 25 else 2]
SL = {"CV_signature": "流程在 training fold 重跑（誠實估計）", "Locked_signature": "鎖定的 signature（以全部 TCGA 訓練，表面值）", "GPS": "GPS", "CCP": "CCP"}
e1 = ""
for s in SL:
    c = [float(r["C"]) for r in fo if r["score"] == s]; hr = [float(r["HR"]) for r in fo if r["score"] == s and r["HR"] not in ("NA", "")]
    pp = [float(r["p"]) for r in fo if r["score"] == s and r["p"] not in ("NA", "")]
    e1 += f'<tr><td>{SL[s]}</td><td class="n">{st.median(c):.3f} ({q(c, 25):.3f}–{q(c, 75):.3f})</td><td class="n">{st.median(hr):.2f}</td><td class="n">{100 * sum(x < 0.05 for x in pp) / len(pp):.0f}%</td></tr>'
oh = [float(r["HR"]) for r in oof]; op = [float(r["p"]) for r in oof]
e1v = ""
for c in ["Stockholm", "CamCaP", "DKFZ"]:
    hr = [float(r["HR"]) for r in va if r["cohort"] == c and r["sig"] == "CV fold"]; pp = [float(r["p"]) for r in va if r["cohort"] == c and r["sig"] == "CV fold"]
    L = [r for r in va if r["cohort"] == c and r["sig"] == "Locked"][0]
    e1v += (f'<tr><td>{c}</td><td class="n">{L["n"]}／{L["events"]}</td><td class="n">{float(L["HR"]):.2f}（p {pv(L["p"])}）</td><td class="n">{st.median(hr):.2f} ({q(hr, 25):.2f}–{q(hr, 75):.2f})</td>'
            f'<td class="n">{sum(x > 1 for x in hr)}／50</td><td class="n">{sum(x < 0.05 for x in pp)}／50</td><td class="n">{sum(x >= float(L["HR"]) for x in hr)}／50</td></tr>')
gtab = "".join(f'<tr><td>{r["gene"]}{" <span class=tag>鎖定</span>" if r["in_locked"] == "TRUE" else ""}</td><td class="n">{r["fits"]}／50</td><td class="n">{float(r["mean_weight"]):+.2f}</td></tr>' for r in gf[:12])
E1 = f"""<h3 id="s14-1">S14.1 訓練流程的誠實表現與穩定性（nested cross-validation）</h3>
<p>問題：TCGA 的數字是表面值（signature 在 TCGA 訓練），高估多少？選出的基因有多依賴這一次的訓練樣本？</p>
<ul>
<li><b>方法：</b>TCGA non-major 385 人（PFI）分成 5 份、重複 10 次，共 50 次。每次用 4/5 的病人從頭重跑鎖定時的整套流程：基因過濾、Cox 篩選前 500、500 次 stability selection、ridge 權重。剩下的 1/5（約 77 人、13 個事件）當測試組。每次有自己的 seed，可完全重現。</li>
<li>測試組評估（60 個月）：連續分數的 Harrell's C；測試組中位數切分的 HR。同一測試組也算鎖定 signature（表面值）、GPS、CCP 作對照。</li>
<li>每個 fold 訓練出的 signature 另外套用到三個 validation cohort（各自中位數切分，60 個月）。</li>
</ul>
<div class="km">{img("ex1_cv_c.png", "CV C-index")}{img("ex1_fold_validation.png", "Fold signatures in validation")}{img("ex1_gene_frequency.png", "Gene frequency")}</div>
<div class="tw"><table><tr><th>分數（TCGA 測試組）</th><th class="n">C 中位數（IQR）</th><th class="n">HR 中位數</th><th class="n">p &lt; 0.05 的 fold</th></tr>{e1}</table></div>
<p class="sub">合併每次重複的 out-of-fold 高低組（各 fold 用自己的中位數，Cox 依 fold 分層）：HR 中位數 {st.median(oh):.2f}（範圍 {min(oh):.2f}–{max(oh):.2f}），10 次中 {sum(x < 0.05 for x in op)} 次 p &lt; 0.05。</p>
<div class="tw"><table><tr><th>Validation</th><th class="n">n／事件</th><th class="n">鎖定 signature HR</th><th class="n">50 個 fold signature HR 中位數（IQR）</th><th class="n">HR &gt; 1</th><th class="n">p &lt; 0.05</th><th class="n">HR ≥ 鎖定版</th></tr>{e1v}</table></div>
<div class="tw"><table><tr><th>基因（50 次中被選入的次數，前 12）</th><th class="n">次數</th><th class="n">平均權重</th></tr>{gtab}</table></div>
<ul>
<li><b>TCGA 的表面值高估很多：</b>同一批測試組上，鎖定 signature 的 C 中位數 0.79，但流程重跑後的誠實 C 只有 0.63，和 GPS（0.64）、CCP（0.63）相當。主要結果中 TCGA 的 HR 4.28、C 0.78 不能當作 signature 優於 GPS／CCP 的證據；誠實的 TCGA HR 約 2.2。</li>
<li><b>基因不穩定：</b>50 次中沒有一次選出和鎖定版完全相同的 5 個基因；最常見的 PTER、FEN1 也只有約一半被選入。FMOD、PPP2R5B、NASP、TMEM38A 等常替補進來。</li>
<li><b>但預後訊號穩定：</b>50 個 fold signature 在三個 validation cohort 幾乎都是 HR &gt; 1，和鎖定版共用 1 個基因或 4 個基因的組合表現相近。鎖定版在 Stockholm 屬於較好的一端（50 個中只有 5 個 HR 更高），在 DKFZ 屬於較差的一端（45 個 HR 更高）。</li>
<li><b>解讀：</b>流程抓到的是一個穩定的預後程序，具體由哪 5 個基因代表有相當的隨機性。這支持 signature 有生物學訊號，但「這 5 個基因」本身的特殊性要保守描述。</li>
</ul>"""

## E2 HRD
rho = rd("ex2_spearman.tsv"); cx = rd("ex2_cox_adjusted.tsv")
FL = {"HRD_Score": "HRD score（TAI + LST + LOH）", "FGA_seg": "FGA（segment 計算）", "LOH_frac_altered": "LOH 比例", "aneuploidy_score": "Aneuploidy score", "mutLoad_nonsilent": "突變負擔",
      "mutSig3": "突變 signature 3（HRD）", "PARPi7": "PARPi7（表現量）", "RPS": "RPS（表現量；低 = 修復缺陷）", "TMB": "TMB", "SV_count": "SV 數目（WGS）", "FGA_scna": "FGA（WGS SCNA）", "n_segments": "CN segment 數"}
ORD = [("TCGA", ["HRD_Score", "FGA_seg", "LOH_frac_altered", "aneuploidy_score", "mutLoad_nonsilent", "mutSig3", "PARPi7", "RPS"]), ("Stockholm", ["FGA_seg"]), ("CamCaP", ["FGA_seg"]), ("DKFZ", ["TMB", "SV_count", "FGA_scna"])]
def rc(c, f, s):
    r = [x for x in rho if x["cohort"] == c and x["feature"] == f and x["score"] == s][0]
    return f'<td class="n">{bold(f"{float(r[chr(114)+"ho"]):+.2f}", float(r["p"]) < 0.05)} <span class="sub2">{pv(r["p"])}</span></td>'
e2 = ""
for c, fs in ORD:
    for i, f in enumerate(fs):
        n = [x for x in rho if x["cohort"] == c and x["feature"] == f][0]["n"]
        e2 += f'<tr><td>{CN[c] if i == 0 else ""}</td><td>{FL[f]}</td><td class="n">{n}</td>{rc(c, f, "Signature")}{rc(c, f, "GPS")}{rc(c, f, "CCP")}{rc(c, f, "FEN1")}</tr>'
def cr(c, f):
    r = [x for x in cx if x["cohort"] == c and x["feature"] == f][0]
    return f'<tr><td>{CN[c]}</td><td>{FL[f]}</td><td class="n">{r["n"]}／{r["events"]}</td><td class="n">{float(r["HR"]):.2f}</td><td class="n">{hrci(r, "adj_HR", "adj_lo", "adj_hi")}</td><td class="n">{pv(r["adj_p"])}</td><td class="n">{pv(r["feature_p"])}</td></tr>'
e2c = "".join(cr(c, f) for c, f in [("TCGA", "HRD_Score"), ("TCGA", "FGA_seg"), ("Stockholm", "FGA_seg"), ("CamCaP", "FGA_seg"), ("DKFZ", "TMB"), ("DKFZ", "SV_count")])
E2 = f"""<h3 id="s14-2">S14.2 Signature 是否反映類 HRD（BRCAness）或基因體不穩定表型</h3>
<p>問題：FEN1 參與 DNA 修復，而 non-major 的定義是「沒有可偵測的 HRR 變異」。高風險組是否有 HRD 表型卻沒有 HRR 變異？</p>
<ul>
<li><b>資料：</b>TCGA 用 Knijnenburg et al. 2018（GDC PanCan-DDR）的 DDR footprint：HRD score 與其組成、FGA、LOH、aneuploidy、突變 signature 3、PARPi7、RPS。Stockholm／CamCaP 用 paper 的 segment 計算 FGA，門檻為 0.2 × 平台係數（0.51、0.24，同 non-major 判定）。DKFZ 用 WGS 的 SV 數目、SCNA 長度與 TMB。</li>
<li><b>統計：</b>每個 cohort 分開做 Spearman；高低組做 Wilcoxon；Cox 校正各特徵（60 個月）。</li>
</ul>
{img("ex2_hrd_rho.png", "HRD features")}
<div class="tw"><table><tr><th>Cohort</th><th>特徵</th><th class="n">n</th><th class="n">Signature rho</th><th class="n">GPS rho</th><th class="n">CCP rho</th><th class="n">FEN1 rho</th></tr>{e2}</table></div>
<p class="sub">粗體 = p &lt; 0.05；灰字為 p。</p>
<div class="tw"><table><tr><th>Cohort</th><th>校正的特徵</th><th class="n">n／事件</th><th class="n">未校正 HR</th><th class="n">校正後 HR（95% CI）</th><th class="n">p</th><th class="n">特徵本身 p</th></tr>{e2c}</table></div>
<ul>
<li><b>不是特定的 HRD 表型：</b>signature 與突變 signature 3、PARPi7 無關（rho −0.06、0.03）。與 HRD score、FGA、LOH、aneuploidy 有弱到中度正相關（TCGA rho 0.22–0.33），但比 GPS（0.40–0.57）與 CCP（0.36–0.51）都弱。這代表一般性的基因體不穩定，不是 BRCAness。</li>
<li>validation 中相關更弱：Stockholm FGA rho 0.22（p 0.048），CamCaP 無相關，DKFZ 與 TMB rho 0.23、與 SV 數 0.23（p 0.053）。</li>
<li><b>預後訊號不是由不穩定性解釋：</b>TCGA 校正 HRD score 後 HR 5.33 → 4.77（有 HRD score 的 364 人），校正 FGA 後 4.28 → 4.04；Stockholm 校正 FGA 後 2.62 → 2.19（p 0.042）。</li>
<li>限制：TCGA 是 WES，每個腫瘤突變少，signature 3 的估計不可靠；陣列 cohort 只能算 FGA，沒有 LOH。「高風險組可能對 PARP inhibitor 有反應」這個假說目前沒有支持證據。</li>
</ul>"""

## E3 pathways
gs = rd("ex3_gsea.tsv")
def cons(score, adj):
    out = {}
    for r in gs:
        if r["score"] == score and r["adjust"] == adj and r["padj"] not in ("", "NA") and float(r["padj"]) < 0.05:
            k = r["pathway"]; out.setdefault(k, [0, 0]); out[k][0 if float(r["NES"]) > 0 else 1] += 1
    return sorted([(k, v) for k, v in out.items() if max(v) >= 3], key=lambda kv: (-max(kv[1]), kv[0]))
e3 = ""
for s in ["Signature", "FEN1", "RPS6KA4", "PTER", "GHDC", "SLC16A9"]:
    for adj, lab in [("unadjusted", "未校正"), ("CCP_adjusted", "校正 CCP")]:
        c = cons(s, adj)
        up = "、".join(f"{k}（{v[0]}）" for k, v in c if v[0] >= 3) or "—"; dn = "、".join(f"{k}（{v[1]}）" for k, v in c if v[1] >= 3) or "—"
        e3 += f'<tr><td>{"5 基因 signature" if s == "Signature" else s}</td><td>{lab}</td><td>{up}</td><td>{dn}</td></tr>'
E3 = f"""<h3 id="s14-3">S14.3 校正增殖後的生物學程序，以及每個基因的共表現</h3>
<ul>
<li><b>方法：</b>non-major 腫瘤，每個 cohort 分開。每個基因與 signature（或單一 signature 基因）的 Spearman rho 作排序；「校正 CCP」為 partial Spearman（ranks 對 CCP rank 迴歸後的殘差相關）。排序中移除 5 個 signature 基因。MSigDB Hallmark（msigdbr 26.1.1），fgsea，BH FDR。</li>
<li>表中只列在 4 個 cohort 中至少 3 個 FDR &lt; 0.05 且方向相同的 Hallmark，括號為 cohort 數。</li>
</ul>
<div class="tw"><table><tr><th>分數／基因</th><th>校正</th><th>正相關（≥ 3 cohort）</th><th>負相關（≥ 3 cohort）</th></tr>{e3}</table></div>
{img("ex3_hallmark_signature.png", "Hallmark signature")}
{img("ex3_hallmark_genes.png", "Hallmark per gene")}
<ul>
<li><b>Signature 未校正時</b>與 E2F targets、G2M checkpoint（4/4）、MYC targets 正相關：部分反映增殖。</li>
<li><b>校正 CCP 後</b>增殖程序消失，剩下 MYC targets V2 正相關（4/4）與 androgen response 負相關（3/4）。高風險 = MYC 活性高、AR 訊號低，與增殖無關。這是可以延伸的生物學假說：AR 低／MYC 高的 luminal 狀態常被認為與去分化、治療抗性有關。</li>
<li><b>各基因：</b>FEN1 與 mTORC1、unfolded protein response、MYC、E2F 相關（校正 CCP 後仍成立）。SLC16A9 與 androgen response 正相關、與 MYC targets 負相關，所以它的負權重對應「AR 低」。GHDC 與 xenobiotic metabolism 正相關，與 E2F、G2M、MYC targets V1 及 TGF-β 負相關；校正 CCP 後 E2F／G2M 的負相關仍在，代表 GHDC 低的腫瘤增殖偏高，且這部分 CCP 沒有完全捕捉到。RPS6KA4 與 apical junction 正相關、與 MYC targets V1 及 oxidative phosphorylation 負相關。PTER 沒有一致的程序。</li>
</ul>"""

## E4 definition
d4 = rd("ex4_definition.tsv")
e4 = "".join(f'<tr><td>{CN[r["cohort"]] if i == 0 or d4[i - 1]["cohort"] != r["cohort"] else ""}</td><td>{r["definition"] if r["score"] == "Signature" else ""}</td><td>{SC[r["score"]]}</td><td class="n">{r["n"]}／{r["events"]}</td>'
             f'<td class="n">{bold(hrci(r), float(r["p"]) < 0.05)}</td><td class="n">{pv(r["p"])}</td><td class="n">{float(r["C"]):.3f}</td></tr>' for i, r in enumerate(d4))
E4 = f"""<h3 id="s14-4">S14.4 Non-major 定義的敏感度分析</h3>
<ul>
<li><b>TCGA：</b>D0 = 目前的定義；D1 = 只看沒有拷貝數資料也看得到的變異（突變、MSI、TMB、融合、BRAF），模擬 DKFZ；D2 = 只看 HRR／MMR 深度缺失，模擬 Stockholm／CamCaP；D3 = D0 再把 PTEN 缺失（GISTIC −2 或截短／熱點突變）也算 major，對應 capivasertib；All = 不篩選。</li>
<li><b>Stockholm／CamCaP：</b>D3 = 再排除 PTEN 深度缺失（同一校正門檻，並以自身 mRNA 確認）；All = 有表現量與 BCR 的全部腫瘤。DKFZ：D3 = 再排除 PTEN 截短／熱點突變。DKFZ 沒有 PTEN 突變，所以 D3 = D0；也沒有拷貝數資料。</li>
<li>Signature、GPS、CCP 各自在該組的中位數切分，60 個月。TCGA 為 training，數字是表面值。</li>
</ul>
{img("ex4_definition_forest.png", "Definition sensitivity")}
<div class="tw"><table><tr><th>Cohort</th><th>定義</th><th>分數</th><th class="n">n／事件</th><th class="n">HR（95% CI）</th><th class="n">p</th><th class="n">C</th></tr>{e4}</table></div>
<ul>
<li><b>TCGA：</b>四種定義下 signature HR 3.74–4.67，結論不受定義影響。排除 PTEN 缺失（75 人）後仍是 4.11；全部腫瘤 3.79。</li>
<li><b>Stockholm：</b>排除 PTEN 深度缺失（8 人）後 HR 不變（2.64）；全部腫瘤 HR 3.26，比 non-major 更強。</li>
<li><b>CamCaP：</b>排除 PTEN 深度缺失（10 人）後 HR 2.44 → 1.86；全部腫瘤 1.64，此時只有 CCP 顯著（2.73，p 0.046）。</li>
<li><b>對研究問題的意義：</b>signature 的表現在 non-major 與全部腫瘤之間差異不大，沒有證據顯示它「專屬於」non-major 族群。它比較像一般性的預後 signature，只是在 non-major 族群中訓練出來的。這一點對 paper 的定位很重要，建議討論。</li>
</ul>"""

## E5 Belfast / Moffitt
d5 = rd("ex5_belfast_moffitt.tsv")
e5 = "".join(f'<tr><td>{r["cohort"]}</td><td>{"BCR" if r["endpoint"] == "BCR" else "轉移"}，{"60 個月" if r["follow_up"] == "60 months" else "完整追蹤"}</td><td>{SC[r["score"]]}</td><td class="n">{r["n"]}／{r["events"]}</td>'
             f'<td class="n">{bold(hrci(r), float(r["p"]) < 0.05 and float(r["hi"]) < 1e3)}</td><td class="n">{pv(r["logrank_p"])}</td><td class="n">{float(r["C"]):.3f}</td>'
             f'<td class="n">{hrci(r, "adj_HR", "adj_lo", "adj_hi")}</td><td class="n">{pv(r["adj_p"]) if float(r["adj_hi"]) < 1e3 else "—"}</td></tr>' for r in d5)
E5 = f"""<h3 id="s14-5">S14.5 更臨床的終點與切片檢體：Belfast 與 Moffitt</h3>
<ul>
<li><b>Belfast（GSE116918）：</b>248 位接受根治性放射治療 + ADT 病人的<b>診斷切片</b>，Almac prostate DSA 晶片，有 BCR 與<b>轉移</b>終點。校正：切片 Gleason（≤ 6／7／≥ 8，未區分 3+4 與 4+3）＋ log2 PSA。GPS 少 GSTM2（晶片上沒有），CCP 26／28 個基因。</li>
<li><b>Moffitt（GSE54460）：</b>根治性攝護腺切除 FFPE，RNA-seq FPKM 轉 TPM。約 60% 的 FPKM 來自小 RNA 假訊號（MIR663A 等），所以 TPM 排除小 RNA 位點後計算。BCR；校正 Grade Group ＋ log2 PSA ＋ pT3。</li>
<li>兩者都只有表現量，無法判定 non-major，因此分析全部腫瘤；依 TCGA，約 81% 應為 non-major。每個 cohort 分開，中位數切分；60 個月，轉移另列完整追蹤（事件發生較晚）。</li>
</ul>
<div class="km">{img("ex5_km_Belfast_BCR_60.png", "Belfast BCR")}{img("ex5_km_Belfast_Metastasis_full.png", "Belfast metastasis")}{img("ex5_km_Moffitt_BCR_60.png", "Moffitt BCR")}</div>
{img("ex5_forest.png", "Belfast Moffitt forest")}
<div class="tw"><table><tr><th>Cohort</th><th>終點</th><th>分數</th><th class="n">n／事件</th><th class="n">HR（95% CI）</th><th class="n">log-rank p</th><th class="n">C</th><th class="n">校正後 HR</th><th class="n">校正後 p</th></tr>{e5}</table></div>
<ul>
<li><b>Signature 在兩個 cohort 都無效：</b>Belfast BCR HR 0.99、轉移 HR 1.51（p 0.34）；Moffitt BCR HR 1.09。GPS 在兩者都有效（Belfast 轉移 HR 6.87；Moffitt BCR 2.19），CCP 在 Belfast 轉移與 Moffitt 也有效。Belfast 轉移 60 個月的 8 個事件全在 GPS 高風險組，HR 無法估計。</li>
<li><b>可能原因（無法區分）：</b>(1) 平台：Belfast 晶片上 PTER 中位數只有 2.3（接近背景），FEN1 與 CCP 的相關只有 0.17（其他 cohort 0.55–0.62），分數幾乎只由 FEN1 決定（rho 0.80），基因量測品質可疑。Moffitt 是低深度 FFPE（部分樣本約一千萬 reads）。(2) 檢體與治療：Belfast 是切片、放療 + ADT。(3) 族群包含約 19% major 腫瘤。(4) Signature 本身的可移植性不足，這也和 S14.1 的基因不穩定一致。</li>
<li>這是誠實的負面結果：在不同平台、切片、放療情境下，目前沒有證據支持 signature 可用。GPS 在這兩個 cohort 的表現明顯較穩。</li>
</ul>"""

## E6 sc / spatial
sct = rd("ex6_sc_celltype.tsv"); mal = rd("ex6_sc_malignant.tsv"); vs = rd("ex6_visium_sections.tsv"); vr = rd("ex6_visium_rho.tsv")
CT = ["Malignant_luminal", "Luminal", "Basal", "Club", "Fibroblast", "SMC_Pericyte", "Endothelial", "Myeloid", "T", "Plasma"]
G5 = ["FEN1", "RPS6KA4", "PTER", "GHDC", "SLC16A9"]
def cell(ct, g):
    r = [x for x in sct if x["celltype_major"] == ct and x["gene"] == g][0]
    return f'<td class="n">{float(r["pct"]):.0f}% <span class="sub2">{float(r["pb_median_log2cpm"]):.1f}</span></td>'
e6a = "".join(f'<tr><td>{ct}</td><td class="n">{[x for x in sct if x["celltype_major"] == ct][0]["n_cells"]}</td>{"".join(cell(ct, g) for g in G5)}</tr>' for ct in CT)
e6b = "".join(f'<tr><td>{"5 基因 signature" if r["feature"] == "Signature" else r["feature"]}</td><td class="n">{float(r["median_malignant"]):.2f}</td><td class="n">{float(r["median_benign_same_tumour"]):.2f}</td>'
              f'<td class="n">{r["higher_in_malignant"]}／{r["n_paired"]}</td><td class="n">{pv(r["paired_wilcox_p"])}</td><td class="n">{float(r["median_healthy_luminal"]):.2f}</td><td class="n">{bold(pv(r["unpaired_wilcox_p"]), float(r["unpaired_wilcox_p"]) < 0.05)}</td></tr>' for r in mal)
def med(group, k):
    v = [float(r[k]) for r in vs if (r["group"] == "BPH") == (group == "BPH")]
    return st.median(v)
e6c = "".join(f'<tr><td>{"5 基因 signature" if k == "Signature" else k}</td><td class="n">{med("PCa", k):.2f}</td><td class="n">{med("BPH", k):.2f}</td></tr>' for k in ["Signature"] + G5)
npca = sum(r["group"] != "BPH" for r in vs); nbph = sum(r["group"] == "BPH" for r in vs)
sv = [float(r["rho"]) for r in vr if r["feature"] == "Signature" and r["group"] != "BPH" and r["rho"] not in ("NA", "")]
E6 = f"""<h3 id="s14-6">S14.6 單細胞與空間轉錄體：基因在哪裡表現（使用本專案已處理的 scRNA／Visium，使用者 2026-11-28 同意）</h3>
<ul>
<li><b>scRNA：</b>原發攝護腺癌（GSE181294、GSE193337、GSE157703），共 177,039 個細胞、47 個樣本，已註解細胞類型。Malignant luminal 由 CNV 與標記確認。每種細胞類型計算有表現的細胞比例，以及 pseudobulk（樣本 × 細胞類型，≥ 20 個細胞）log2(CPM+1) 的樣本中位數。</li>
<li>惡性 vs 良性 luminal：同一腫瘤樣本內配對比較（兩者都 ≥ 20 個細胞）；另與健康捐贈者的 luminal 細胞比較（樣本層級）。</li>
<li><b>Visium：</b>GSE278936（Kiviaho 2024），17 個未治療攝護腺癌切片與 4 個 BPH 切片；spot 的細胞比例來自先前的 NNLS 去卷積。每張切片分開計算 spot 層級的 Spearman；切片層級則把上皮比例 ≥ 0.5 的 spot 合成 pseudobulk 計算 signature。</li>
</ul>
<div class="km">{img("ex6_sc_dotplot.png", "scRNA dot plot")}{img("ex6_sc_malignant_paired.png", "Malignant vs benign")}{img("ex6_visium_rho.png", "Visium")}</div>
<div class="tw"><table><tr><th>細胞類型</th><th class="n">細胞數</th>{"".join(f'<th class="n">{g}</th>' for g in G5)}</tr>{e6a}</table></div>
<p class="sub">每格為有表現（count &gt; 0）的細胞比例；灰字為 pseudobulk log2(CPM+1) 的樣本中位數。</p>
<div class="tw"><table><tr><th>特徵</th><th class="n">惡性 luminal（中位數）</th><th class="n">同腫瘤良性 luminal</th><th class="n">惡性較高</th><th class="n">配對 Wilcoxon p</th><th class="n">健康 luminal</th><th class="n">惡性 vs 健康 p</th></tr>{e6b}</table></div>
<div class="tw"><table><tr><th>Visium 上皮 pseudobulk</th><th class="n">PCa 切片中位數（{npca}）</th><th class="n">BPH 切片中位數（{nbph}）</th></tr>{e6c}</table></div>
<ul>
<li><b>五個基因都以惡性 luminal 細胞表現最多：</b>有表現的細胞比例 FEN1 19%、RPS6KA4 24%、PTER 31%、GHDC 36%、SLC16A9 10%，除了 RPS6KA4 在 pDC（只有 176 個細胞，25%）之外，都高於其他細胞類型。這和先前 bulk 的 purity 相關分析一致：訊號主要來自腫瘤上皮。</li>
<li>例外：RPS6KA4 在 myeloid、plasma、pDC 的 pseudobulk 量也高，代表 bulk 中部分 RPS6KA4 來自免疫細胞。SLC16A9 只在上皮（尤其良性 luminal）與 SMC 表現。</li>
<li><b>惡性 vs 良性：</b>signature 在惡性 luminal 高於健康捐贈者的 luminal（p 0.008），RPS6KA4 也是（p 0.024）。同一腫瘤內的配對比較只有 7 個樣本，7 個中 5 個惡性較高，但不顯著（p 0.16）。</li>
<li><b>Visium：</b>spot 層級 signature 與各細胞比例的相關都很弱（PCa 切片中與上皮比例 rho 中位數 {st.median([float(r["rho"]) for r in vr if r["feature"] == "Signature" and r["group"] != "BPH" and r["fraction"] == "Epithelial"]):+.2f}，signature 的所有組合 |rho| ≤ 0.13）。Visium 的 spot 很稀疏，5 個中低表現基因在單一 spot 的量測雜訊大。切片層級：PCa 上皮的 signature 中位數高於 BPH（−0.43 vs −0.97，p 0.12），FEN1 顯著較高（p 0.039）。</li>
<li>結論：signature 是腫瘤上皮的訊號，不是 TME 組成的代理；空間解析度下無法再細分。</li>
</ul>"""

S14 = f"""<h2 id="s14" class="sec-s">S14. 延伸研究分析（第十一版新增；探索性，不屬於正式 manuscript）</h2>
<div class="note">這一節是研究上的延伸，與正式 manuscript 版（<code>manuscript_flow.html</code>）分開，未修改它。輸入資料與主要分析相同（公開程式碼的流程輸出，已驗證與原分析一致）。每個 cohort 分開，不合併；不使用 z-score，唯一例外是 S14.4 的 PTEN mRNA 確認，與 non-major 判定相同。MSKCC 與 CPC-GENE 依 s27 的決定維持排除。</div>
<div class="card"><b>重點</b><ul>
<li><b>TCGA 的表現被高估：</b>誠實 C 0.63，與 GPS／CCP 相當（S14.1）。</li>
<li><b>基因組合不穩定，但預後訊號穩定：</b>50 個重跑的 signature 在 validation 幾乎都 HR &gt; 1（S14.1）。</li>
<li><b>不是 BRCAness：</b>只與一般性基因體不穩定弱相關，比 GPS／CCP 弱，預後效果不由它解釋（S14.2）。</li>
<li><b>校正增殖後是「MYC 高、AR 低」的程序</b>（S14.3）。</li>
<li><b>不專屬於 non-major：</b>換定義或用全部腫瘤，結果相近（S14.4）。</li>
<li><b>Belfast 切片（轉移終點）與 Moffitt 無效，GPS 有效</b>（S14.5）。</li>
<li><b>五個基因主要在惡性 luminal 細胞表現</b>（S14.6）。</li>
</ul></div>
<p class="sub">細胞實驗（FEN1、RPS6KA4 knockdown 與藥物反應）需要 wet lab，未做。</p>
{E1}{E2}{E3}{E4}{E5}{E6}
<p class="sub">程式：<code>scripts/ex1_nested_cv_stability.R</code>、<code>ex2_hrd_phenotype.R</code>、<code>ex3_pathways.R</code>、<code>ex4_definition_sensitivity.R</code>、<code>ex5_belfast_moffitt.R</code>、<code>ex6_sc_spatial.R</code>、<code>ex7_figures.R</code>、<code>ex8_build_report_v11.py</code>；結果 <code>results/ex/</code>，圖 <code>figures/ex/v11/</code>。新下載：GDC PanCan-DDR <code>TCGA_DDR_Data_Resources.xlsx</code>（file 5dd5a767-8f9f-4579-abee-b1306a4d0ad2）。</p>
"""
sub('<h2 id="s14">S14. 版本變更紀錄（第二版至第九版）</h2>',
    S14 + '<h2 id="s15">S15. 版本變更紀錄（第二版至第十版）</h2>\n<div class="note"><b>第十版的變更：</b>新增 Supplementary S13：signature 加入 GPS／CCP（及臨床因子）後的額外預後資訊（每個 cohort 分開；巢狀 Cox、LR test、C-index 變化與 bootstrap CI）。</div>')
sub('<li><a href="#s14">S14. 版本變更紀錄</a></li>', '<li><a href="#s14">S14. 延伸研究分析（探索性）</a></li><li><a href="#s15">S15. 版本變更紀錄</a></li>')
sub("<title>5-Gene Signature Report v10</title>", "<title>5-Gene Signature Report v11</title>")
sub("training 與 validation 報告（第十版）</h1>", "training 與 validation 報告（第十一版）</h1>")
sub("Non-major risk PRAD biomarker exploration · 2026-11-27 ·", "Non-major risk PRAD biomarker exploration · 2026-11-28 ·")
a = h.index('<div class="note"><b>第十版的變更：</b>'); e = h.index("</div>", a) + 6
h = h[:a] + '<div class="note"><b>第十一版的變更：</b>新增 Supplementary S14「延伸研究分析」（探索性，與正式 manuscript 分開）：nested CV 與基因穩定性、類 HRD 表型、校正增殖後的路徑、non-major 定義敏感度、Belfast／Moffitt（切片、轉移終點）、scRNA／Visium。其餘內容與第十版相同（取自已存檔的第十版檔案，未重新產生）；版本變更紀錄改為 S15。S2–S11 內文中的「第 n 節」為第七版編號，即 S(n+2)。</div>' + h[e:]
sub("<code>scripts/ml26_build_report_v10.py</code>（本報告，以已存檔的第九版為底）",
    "<code>scripts/ml26_build_report_v10.py</code>（第十版，以已存檔的第九版為底）、<code>scripts/ex1</code>–<code>ex7</code>（S14）、<code>scripts/ex8_build_report_v11.py</code>（本報告，以已存檔的第十版為底）")
open(OUT, "w").write(h)
print(OUT, len(h))
```

### `scripts/ex9_sc_malignant_main.R`

*42 lines.*


```r
#!/usr/bin/env Rscript
# v12 main result 6 (user request 2026-11-28): the signature in malignant vs benign luminal cells (project's processed primary PCa scRNA,
# data/proc/sc/sc5_primary_annotated.rds; permission 2026-11-28). Uses the pseudobulk table of ex6 (sum of counts per sample x cell type,
# >= 20 cells, log2(CPM + 1); depth-normalised). Signature = sum(weight x log2(CPM + 1)), no z-scores.
# Comparisons (sample level, malignant luminal = CNV / marker-confirmed cells of tumour samples):
#   A  same patient: luminal cells of the adjacent-normal sample (paired Wilcoxon)
#   B  same tumour sample: benign luminal cells (paired Wilcoxon)
#   C  healthy donors' luminal cells (unpaired Wilcoxon)
# Per-cell detection rates are NOT used: malignant luminal cells have ~5.7x the UMI per cell of the other types (median 17,784 vs ~3,100),
# so detection is depth-confounded.
# Output: results/ex/ex9_sc_malignant.tsv; figures/ex/v12/ex9_sc_malignant.png.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
OUT <- "/mnt/raid5/martinliu/PRAD/results/ex"; FO <- "/mnt/raid5/martinliu/PRAD/figures/ex/v12"; dir.create(FO, recursive = TRUE, showWarnings = FALSE)
G5 <- c("FEN1", "RPS6KA4", "PTER", "GHDC", "SLC16A9"); FE <- c("Signature", G5)
x <- fread(file.path(OUT, "ex6_sc_pseudobulk.tsv"))
x[, patient := sub("^SCG-(PCA[0-9]+)-.*", "\\1", sub("^(GSE193337_P[0-9])[nt]$", "\\1", sample))]
m <- x[celltype_major == "Malignant_luminal" & condition == "tumor"]
A <- merge(m, x[celltype_major == "Luminal" & condition == "adjacent_normal"], by = "patient", suffixes = c(".m", ".b"))
B <- merge(m, x[celltype_major == "Luminal" & condition == "tumor"], by = "sample", suffixes = c(".m", ".b"))
C <- x[celltype_major == "Luminal" & condition == "healthy"]
res <- rbindlist(lapply(FE, function(f) rbind(
    data.table(comparison = "A same patient, adjacent normal", feature = f, n_malignant = nrow(A), n_benign = nrow(A), med_malignant = median(A[[paste0(f, ".m")]]), med_benign = median(A[[paste0(f, ".b")]]),
               higher = sum(A[[paste0(f, ".m")]] > A[[paste0(f, ".b")]]), p = wilcox.test(A[[paste0(f, ".m")]], A[[paste0(f, ".b")]], paired = TRUE)$p.value),
    data.table(comparison = "B same tumour sample", feature = f, n_malignant = nrow(B), n_benign = nrow(B), med_malignant = median(B[[paste0(f, ".m")]]), med_benign = median(B[[paste0(f, ".b")]]),
               higher = sum(B[[paste0(f, ".m")]] > B[[paste0(f, ".b")]]), p = wilcox.test(B[[paste0(f, ".m")]], B[[paste0(f, ".b")]], paired = TRUE)$p.value),
    data.table(comparison = "C healthy donors", feature = f, n_malignant = nrow(m), n_benign = nrow(C), med_malignant = median(m[[f]]), med_benign = median(C[[f]]),
               higher = NA_integer_, p = wilcox.test(m[[f]], C[[f]])$p.value))))
fwrite(res, file.path(OUT, "ex9_sc_malignant.tsv"), sep = "\t"); print(res, digits = 3)
cat("A patients:", paste(A$patient, A$dataset.m), "\nB samples:", paste(B$sample), "\n")
pl <- rbind(A[, .(panel = sprintf("A. Same patient: adjacent-normal luminal\n(%d patients, paired p = %s)", nrow(A), formatC(res[comparison %like% "^A" & feature == "Signature", p], format = "g", digits = 2)),
                  id = patient, benign = Signature.b, malignant = Signature.m, dataset = dataset.m)],
            B[, .(panel = sprintf("B. Same tumour sample: benign luminal\n(%d samples, paired p = %s)", nrow(B), formatC(res[comparison %like% "^B" & feature == "Signature", p], format = "g", digits = 2)),
                  id = sample, benign = Signature.b, malignant = Signature.m, dataset = dataset.m)])
pl <- melt(pl, id.vars = c("panel", "id", "dataset"), variable.name = "cells", value.name = "Signature")[, cells := factor(fifelse(cells == "malignant", "Malignant\nluminal", "Benign\nluminal"), c("Benign\nluminal", "Malignant\nluminal"))]
pc <- rbind(m[, .(cells = "Malignant\nluminal", Signature, dataset, id = sample)], C[, .(cells = "Healthy donor\nluminal", Signature, dataset, id = sample)])[, cells := factor(cells, c("Healthy donor\nluminal", "Malignant\nluminal"))]
pc[, panel := sprintf("C. Healthy donors' luminal\n(%d vs %d samples, p = %s)", nrow(C), nrow(m), formatC(res[comparison %like% "^C" & feature == "Signature", p], format = "g", digits = 2))]
g <- ggplot(pl, aes(cells, Signature)) + geom_line(aes(group = id), colour = "grey60") + geom_point(aes(shape = dataset), size = 2.4, colour = "#c0392b") +
    geom_boxplot(data = pc, outlier.shape = NA, fill = "grey93", width = 0.5) + geom_jitter(data = pc, aes(shape = dataset), width = 0.1, size = 2.2, colour = "#c0392b") +
    facet_wrap(~panel, nrow = 1, scales = "free_x") + labs(x = NULL, y = "5-gene signature (pseudobulk log2 CPM)", shape = "Dataset",
    title = "5-gene signature in malignant vs benign luminal cells (primary PCa scRNA)", subtitle = "One point = one sample's pseudobulk (>= 20 cells); Wilcoxon tests") + theme_bw(10.5) + theme(legend.position = "bottom")
ggsave(file.path(FO, "ex9_sc_malignant.png"), g, width = 11, height = 4.9, dpi = 180)
```

### `scripts/ex10_build_report_v12.py`

*67 lines.*


```python
#!/usr/bin/env python3
"""Report v12 (user request 2026-11-28): v11 + main result 6 "signature higher in malignant than benign luminal cells" (ex9, scRNA,
depth-normalised pseudobulk). The saved v11 file is the base (not rebuilt, not changed). S14.6's per-cell detection statement of v11 is
corrected in the change note and in main result 6 (malignant cells have ~5.7x more UMI per cell).
Output: non-major-risk-PRAD/report_signature_training_validation_v12.html."""
import base64, csv

R = "/mnt/raid5/martinliu/PRAD"
V11 = f"{R}/non-major-risk-PRAD/report_signature_training_validation_v11.html"
OUT = f"{R}/non-major-risk-PRAD/report_signature_training_validation_v12.html"
h = open(V11).read()
rs = list(csv.DictReader(open(f"{R}/results/ex/ex9_sc_malignant.tsv"), delimiter="\t"))


def img(path, alt=""):
    return f'<figure><img src="data:image/png;base64,{base64.b64encode(open(path, "rb").read()).decode()}" alt="{alt}"></figure>'


def sub(old, new):
    global h
    assert h.count(old) == 1, old
    h = h.replace(old, new)


def pv(x):
    x = float(x)
    return f"{x:.3f}" if x >= 0.001 else f"{x:.1e}"


CMP = [("A same patient, adjacent normal", "同一病人的相鄰正常組織"), ("B same tumour sample", "同一腫瘤樣本內的良性細胞"), ("C healthy donors", "健康捐贈者")]
row = lambda f, c: [r for r in rs if r["feature"] == f and r["comparison"] == c][0]
def cell(f, c):
    r = row(f, c); hi = f'，{r["higher"]}／{r["n_malignant"]} 較高' if r["higher"] not in ("", "NA") else ""
    s = f'{float(r["med_malignant"]):.2f} vs {float(r["med_benign"]):.2f}<br><span class="sub2">p {pv(r["p"])}{hi}</span>'
    return f'<td class="n">{"<b>" + s + "</b>" if float(r["p"]) < 0.05 else s}</td>'
FE = ["Signature", "FEN1", "RPS6KA4", "PTER", "GHDC", "SLC16A9"]
W = {"FEN1": "+0.533", "RPS6KA4": "+0.527", "PTER": "−0.400", "GHDC": "−0.377", "SLC16A9": "−0.314"}
tab = "".join(f'<tr><td>{"5 基因 signature" if f == "Signature" else f"{f}（權重 {W[f]}）"}</td>{"".join(cell(f, c) for c, _ in CMP)}</tr>' for f in FE)
nA = row("Signature", CMP[0][0])["n_malignant"]; nB = row("Signature", CMP[1][0])["n_malignant"]; nCm = row("Signature", CMP[2][0])["n_malignant"]; nCb = row("Signature", CMP[2][0])["n_benign"]
M6 = f"""<h2 id="m6">6. 單細胞層級：signature 在惡性 luminal 細胞高於良性 luminal 細胞（第十二版新增）</h2>
<p>資料：本專案已處理的原發攝護腺癌 scRNA（GSE181294、GSE193337、GSE157703；177,039 個細胞、47 個樣本，已註解細胞類型）。惡性 luminal 細胞由 CNV 與攝護腺癌標記確認。每個樣本 × 細胞類型（≥ 20 個細胞）把 counts 加總成 pseudobulk，換成 log2(CPM + 1)，已校正每個細胞的測序深度。Signature = Σ 權重 × log2(CPM + 1)，與 bulk 相同的鎖定權重，未做 z-score。以樣本為單位做 Wilcoxon 檢定。</p>
{img(f"{R}/figures/ex/v12/ex9_sc_malignant.png", "Malignant vs benign luminal")}
<div class="tw"><table><tr><th>特徵</th>{"".join(f'<th class="n">{lab}<br><span class="sub2">惡性 vs 良性中位數</span></th>' for _, lab in CMP)}</tr>{tab}</table></div>
<p class="sub">A：同一病人的惡性 luminal 與相鄰正常組織的 luminal 細胞，{nA} 位病人，配對 Wilcoxon。B：同一腫瘤樣本內的惡性與良性 luminal 細胞，{nB} 個樣本，配對。C：惡性 luminal（{nCm} 個樣本）與健康捐贈者 luminal（{nCb} 個樣本），不配對。粗體 = p &lt; 0.05。</p>
<ul>
<li><b>Signature 在惡性 luminal 細胞較高：</b>與同一病人的相鄰正常 luminal 細胞相比，{nA} 位病人全部較高（p 0.016，n = 7 時配對 Wilcoxon 可達到的最小 p）；與健康捐贈者相比也較高（p 0.008）。同一腫瘤樣本內的良性 luminal 細胞相比，{nB} 個中 5 個較高，未達顯著（p 0.16）。腫瘤內「良性」細胞可能混有未被辨識出的腫瘤細胞，或受腫瘤環境影響。</li>
<li><b>方向與權重一致：</b>差異主要來自正權重的 RPS6KA4 在惡性細胞較高（同病人 6／7，p 0.078；對健康 p 0.024），以及負權重的 SLC16A9 在惡性細胞較低（同病人 6／7 較低，p 0.031）。FEN1、PTER、GHDC 個別差異不明顯。也就是說，是組合分數區分惡性與良性細胞，不是每個基因都在惡性細胞較高。</li>
<li><b>意義：</b>signature 的訊號來自腫瘤上皮細胞本身，而且在惡性轉變時升高，不是正常上皮或 TME 細胞組成的代理。</li>
<li><b>限制：</b>樣本數小（7–8 位病人，兩個資料集）。惡性 luminal 細胞只在 8 個腫瘤樣本中有 ≥ 20 個。健康捐贈者的資料只來自 GSE181294。</li>
<li><b>對第十一版 S14.6 的更正：</b>S14.6 寫「五個基因有表現的細胞比例以惡性 luminal 最高」，這主要是測序深度造成的。惡性 luminal 細胞每個細胞的 UMI 中位數是 17,784，其他細胞類型約 1,800–4,200，所以以單一細胞是否偵測到為準的比例不能比較。校正深度後（pseudobulk CPM），這五個基因並非都在惡性細胞最高。本節只採用已校正深度的 pseudobulk 比較。</li>
</ul>
<p class="sub">程式：<code>scripts/ex6_sc_spatial.R</code>（pseudobulk）、<code>scripts/ex9_sc_malignant_main.R</code>（本節）；結果 <code>results/ex/ex9_sc_malignant.tsv</code>。</p>
"""
sub('<h2 class="sec-s" style="font-size:1.4rem">Supplementary</h2>', M6 + '<h2 class="sec-s" style="font-size:1.4rem">Supplementary</h2>')
sub('<li><a href="#m4">Validation cohorts：與其他方法比較</a></li><li><a href="#m5">藥物反應分析</a></li></ol>',
    '<li><a href="#m4">Validation cohorts：與其他方法比較</a></li><li><a href="#m5">藥物反應分析</a></li><li><a href="#m6">單細胞：惡性 vs 良性 luminal 細胞</a></li></ol>')
sub("<title>5-Gene Signature Report v11</title>", "<title>5-Gene Signature Report v12</title>")
sub("training 與 validation 報告（第十一版）</h1>", "training 與 validation 報告（第十二版）</h1>")
a = h.index('<div class="note"><b>第十一版的變更：</b>'); e = h.index("</div>", a) + 6
v11note = h[a:e]
h = h[:a] + '<div class="note"><b>第十二版的變更：</b>新增主要結果第 6 節：單細胞層級，signature 在惡性 luminal 細胞高於同一病人相鄰正常組織與健康捐贈者的 luminal 細胞（以已校正深度的 pseudobulk 計算）。同時更正第十一版 S14.6 中「有表現的細胞比例以惡性 luminal 最高」的說法：這受測序深度影響，見第 6 節。其餘內容與第十一版相同（取自已存檔的第十一版檔案，未重新產生）。S2–S11 內文中的「第 n 節」為第七版編號，即 S(n+2)。</div>' + h[e:]
sub('<h2 id="s15">S15. 版本變更紀錄（第二版至第十版）</h2>', '<h2 id="s15">S15. 版本變更紀錄（第二版至第十一版）</h2>\n' + v11note)
sub("<code>scripts/ex8_build_report_v11.py</code>（本報告，以已存檔的第十版為底）",
    "<code>scripts/ex8_build_report_v11.py</code>（第十一版，以已存檔的第十版為底）、<code>scripts/ex9_sc_malignant_main.R</code>（主要結果 6）、<code>scripts/ex10_build_report_v12.py</code>（本報告，以已存檔的第十一版為底）")
open(OUT, "w").write(h)
print(OUT, len(h))
```

### `scripts/sc1_load_qc.R`

*92 lines.*


```r
#!/usr/bin/env Rscript
# Load primary-tumour scRNA sets (GSE181294, GSE193337, GSE157703) -> per-sample QC (MAD) + scDblFinder -> one Seurat object.
# GSE181294: excludes Slide-seq (GSM6133917-28) and PCA24 N-CplusD / N-Rocky (dissociation-protocol replicates, absent from author annotation).
# GSE193337: only the 8 10x scRNA samples (bulk Ion Proton TEC/NEC files are skipped).
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(data.table); library(scDblFinder); library(SingleCellExperiment) })
set.seed(1)
G <- "/mnt/raid5/martinliu/PRAD/data/raw/geo"; OUT <- "/mnt/raid5/martinliu/PRAD/data/proc/sc"
mats <- list(); meta <- list()

## GSE181294
ph <- fread(file.path(G, "pheno/GSE181294_pheno.tsv"))
ano <- fread(file.path(G, "GSE181294/suppl/GSE181294_scRNAseq.ano.csv.gz"), header = TRUE); setnames(ano, c("cell", "author_label", "sample"))
for (f in list.files(file.path(G, "GSE181294/suppl/GSE181294_RAW"), "count.csv.gz$", full.names = TRUE)) {
    gsm_id <- sub("_.*", "", basename(f)); p <- ph[gsm == gsm_id]
    if (grepl("PCA24", p$title)) next
    d <- fread(f, header = TRUE); g <- d[[1]]; m <- as(as.matrix(d[, -1]), "dgCMatrix"); rownames(m) <- g
    s <- p$title; colnames(m) <- paste0(s, "_", sub("^[^_]+_", "", colnames(m)))
    mats[[s]] <- m
    meta[[s]] <- data.table(sample = s, dataset = "GSE181294", gsm = gsm_id,
        patient = sub("^SCG-(PCA[0-9]+)-.*", "\\1", s),
        condition = c(Healthy = "healthy", Normal = "adjacent_normal", Tumor = "tumor")[p$`condition:ch1`],
        gleason = p$`gleason:ch1`, grade = p$`grade:ch1`, age = p$`age:ch1`)
}
## GSE193337
ph <- fread(file.path(G, "pheno/GSE193337_pheno.tsv"))
for (b in sub("_barcodes.tsv.gz$", "", list.files(file.path(G, "GSE193337/suppl/GSE193337_RAW"), "_barcodes.tsv.gz$"))) {
    dir <- file.path(G, "GSE193337/suppl/GSE193337_RAW")
    m <- ReadMtx(mtx = file.path(dir, paste0(b, "_matrix.mtx.gz")), cells = file.path(dir, paste0(b, "_barcodes.tsv.gz")),
                 features = file.path(dir, paste0(b, "_features.tsv.gz")))
    gsm_id <- sub("_.*", "", b); s <- paste0("GSE193337_", sub("^[^_]+_", "", b)); p <- ph[gsm == gsm_id]
    colnames(m) <- paste0(s, "_", colnames(m)); mats[[s]] <- m
    meta[[s]] <- data.table(sample = s, dataset = "GSE193337", gsm = gsm_id, patient = paste0("GSE193337_", sub("^(P[0-9]+).*", "\\1", sub("^[^_]+_", "", b))),
        condition = ifelse(grepl("n$", b), "adjacent_normal", "tumor"), gleason = NA_character_, grade = NA_character_, age = NA_character_,
        disease_state = p$`disease state:ch1`, histology = p$source_name_ch1)
}
## GSE157703
ph <- fread(file.path(G, "pheno/GSE157703_pheno.tsv"))
for (f in list.files(file.path(G, "GSE157703/suppl/GSE157703_RAW"), "txt.gz$", full.names = TRUE)) {
    gsm_id <- sub("_.*", "", basename(f)); p <- ph[gsm == gsm_id]
    # header line has one field fewer than data rows (no rowname column), which fread misdetects
    h <- scan(gzfile(f), what = "", nlines = 1, quiet = TRUE)
    d <- fread(f, skip = 1, header = FALSE); stopifnot(ncol(d) == length(h) + 1)
    g <- d[[1]]; m <- as(as.matrix(d[, -1]), "dgCMatrix"); rownames(m) <- g; colnames(m) <- h
    s <- paste0("GSE157703_", p$title); colnames(m) <- paste0(s, "_", colnames(m)); mats[[s]] <- m
    meta[[s]] <- data.table(sample = s, dataset = "GSE157703", gsm = gsm_id, patient = s, condition = "tumor",
        gleason = sub(".*score of ([0-9]+) \\((.*)\\)", "\\2=\\1", p$`tumor stage:ch1`), grade = "low_grade", age = NA_character_)
}
meta <- rbindlist(meta, fill = TRUE)

## gene space: drop duplicated symbols within a sample; keep genes shared by all datasets
mats <- lapply(mats, function(m) m[!duplicated(rownames(m)), ])
common <- Reduce(intersect, lapply(split(names(mats), meta[match(names(mats), sample)]$dataset), function(ss) Reduce(union, lapply(mats[ss], rownames))))
message("common genes across datasets: ", length(common))

## per-sample QC
qc <- list(); keep_cells <- list()
mad_hi <- function(x, k = 3) median(x) + k * mad(x)
for (s in names(mats)) {
    m <- mats[[s]]
    n_count <- colSums(m); n_feat <- colSums(m > 0); mt <- colSums(m[grepl("^MT-", rownames(m)), , drop = FALSE]) / pmax(n_count, 1) * 100
    lo_feat <- max(200, expm1(median(log1p(n_feat)) - 3 * mad(log1p(n_feat))))
    hi_count <- expm1(mad_hi(log1p(n_count)))
    hi_mt <- min(25, max(10, mad_hi(mt)))
    pass <- n_feat >= lo_feat & n_count <= hi_count & mt <= hi_mt
    sce <- SingleCellExperiment(list(counts = m[, pass]))
    dbl <- scDblFinder(sce, verbose = FALSE)$scDblFinder.class
    singlet <- colnames(sce)[dbl == "singlet"]
    keep_cells[[s]] <- singlet
    qc[[s]] <- data.table(sample = s, n_raw = ncol(m), thr_min_genes = round(lo_feat), thr_max_umi = round(hi_count), thr_max_mt = round(hi_mt, 1),
        n_fail_qc = sum(!pass), n_doublet = sum(dbl == "doublet"), n_keep = length(singlet),
        median_genes_keep = median(n_feat[singlet]), median_umi_keep = median(n_count[singlet]), median_mt_keep = round(median(mt[singlet]), 2))
    message(s, ": ", ncol(m), " -> ", length(singlet))
}
qc <- merge(meta, rbindlist(qc), by = "sample")
fwrite(qc, "/mnt/raid5/martinliu/PRAD/results/sc/sc1_qc_per_sample.tsv", sep = "\t")

## build one Seurat object (common genes, filtered cells), keep author labels for GSE181294
counts <- do.call(cbind, lapply(names(mats), function(s) {
    m <- mats[[s]][intersect(common, rownames(mats[[s]])), keep_cells[[s]], drop = FALSE]
    miss <- setdiff(common, rownames(m))
    if (length(miss)) m <- rbind(m, Matrix(0, length(miss), ncol(m), dimnames = list(miss, colnames(m)), sparse = TRUE))
    m[common, ]
}))
cm <- data.table(cell = colnames(counts), sample = rep(names(mats), vapply(keep_cells, length, 1L)[names(mats)]))
cm <- cbind(cm, meta[match(cm$sample, meta$sample), -"sample"])
cm[ano, author_label := i.author_label, on = .(cell)]
stopifnot(identical(cm$cell, colnames(counts)), !anyDuplicated(cm$cell))
obj <- CreateSeuratObject(counts, meta.data = data.frame(cm[, -"cell"], row.names = cm$cell), min.cells = 0)
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
saveRDS(obj, file.path(OUT, "sc1_primary_filtered.rds"))
message("final: ", ncol(obj), " cells x ", nrow(obj), " genes; author label matched: ", sum(!is.na(obj$author_label)))
```

### `scripts/sc2_integrate_annotate.R`

*67 lines.*


```r
#!/usr/bin/env Rscript
# Normalize, per-sample HVG, PCA, Harmony (by sample), UMAP, clustering; broad lineage annotation by canonical marker module scores.
suppressPackageStartupMessages({ library(Seurat); library(harmony); library(data.table); library(ggplot2); library(presto) })
set.seed(1)
OUT <- "/mnt/raid5/martinliu/PRAD/data/proc/sc"; RES <- "/mnt/raid5/martinliu/PRAD/results/sc"; FIG <- "/mnt/raid5/martinliu/PRAD/figures/sc"
obj <- readRDS(file.path(OUT, "sc1_primary_filtered.rds"))
obj[["RNA"]] <- split(obj[["RNA"]], f = obj$sample)
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = 3000, verbose = FALSE)
hv <- VariableFeatures(obj); hv <- hv[!grepl("^(MT-|RPL|RPS|HB[AB])", hv)]
obj <- JoinLayers(obj)
obj <- ScaleData(obj, features = hv, verbose = FALSE)
obj <- RunPCA(obj, features = hv, npcs = 50, verbose = FALSE)
obj <- RunHarmony(obj, group.by.vars = "sample", reduction = "pca", reduction.save = "harmony", verbose = FALSE)
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:30, verbose = FALSE)
obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:30, verbose = FALSE)
for (r in c(0.3, 0.6, 1.0)) obj <- FindClusters(obj, resolution = r, verbose = FALSE)

markers <- list(
    Luminal = c("KLK3", "KLK2", "AR", "NKX3-1", "ACPP", "MSMB"),
    Basal = c("KRT5", "KRT15", "TP63", "KRT14"),
    Club = c("SCGB1A1", "PIGR", "MMP7", "LCN2"),
    Hillock = c("KRT13", "KRT4", "SPRR3"),
    Epithelial = c("EPCAM", "KRT8", "KRT18", "CLDN4"),
    T_cell = c("CD3D", "CD3E", "CD2", "IL7R", "CD8A"),
    NK = c("NKG7", "GNLY", "KLRD1", "KLRF1"),
    B_cell = c("MS4A1", "CD79A", "CD19", "BANK1"),
    Plasma = c("MZB1", "JCHAIN", "IGHG1", "SDC1"),
    Myeloid = c("LYZ", "CD68", "CD14", "C1QA", "FCGR3A"),
    pDC = c("LILRA4", "IL3RA", "CLEC4C"),
    Mast = c("TPSAB1", "CPA3", "KIT", "MS4A2"),
    Endothelial = c("PECAM1", "VWF", "CDH5", "PLVAP"),
    Fibroblast = c("DCN", "LUM", "COL1A1", "PDGFRA"),
    SMC_Pericyte = c("ACTA2", "MYH11", "RGS5", "TAGLN"),
    Cycling = c("MKI67", "TOP2A"))
markers <- lapply(markers, intersect, rownames(obj))
obj <- AddModuleScore(obj, features = markers, name = "ms_", seed = 1)
ms_cols <- paste0("ms_", seq_along(markers)); names(ms_cols) <- names(markers)
cl <- "RNA_snn_res.1"
sc <- as.data.table(obj@meta.data)[, c(cl, ms_cols), with = FALSE]
cl_score <- sc[, lapply(.SD, mean), by = cl, .SDcols = ms_cols]
setnames(cl_score, ms_cols, names(markers))
lin <- names(markers)[setdiff(seq_along(markers), which(names(markers) %in% c("Cycling", "Epithelial")))]
cl_score[, top := lin[max.col(as.matrix(.SD))], .SDcols = lin]
cl_score[, second := apply(as.matrix(.SD), 1, function(v) lin[order(-v)[2]]), .SDcols = lin]
cl_score[, top_margin := apply(as.matrix(.SD), 1, function(v) diff(sort(v, decreasing = TRUE)[2:1])), .SDcols = lin]
obj$lineage_auto <- cl_score$top[match(obj[[cl]][, 1], cl_score[[cl]])]

# cluster composition and author-label agreement
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
comp <- md[, .(n = .N, n_samples = uniqueN(sample), frac_GSE181294 = mean(dataset == "GSE181294"),
               frac_tumor = mean(condition == "tumor"), med_genes = median(nFeature_RNA), med_mt = median(percent.mt),
               top_author = names(sort(table(author_label), decreasing = TRUE))[1],
               frac_top_author = max(table(author_label)) / max(1, sum(!is.na(author_label)))), by = cl]
comp <- merge(comp, cl_score[, c(cl, "top", "second", "top_margin"), with = FALSE], by = cl)
fwrite(comp[order(as.integer(as.character(get(cl))))], file.path(RES, "sc2_cluster_summary_res1.tsv"), sep = "\t")
fwrite(md[!is.na(author_label), .N, by = .(lineage_auto, author_label)][order(author_label, -N)], file.path(RES, "sc2_auto_vs_author.tsv"), sep = "\t")
mk <- as.data.table(wilcoxauc(obj, group_by = cl))[padj < 0.05 & logFC > 0.25][order(group, -auc)][, head(.SD, 25), by = group]
fwrite(mk, file.path(RES, "sc2_cluster_markers_res1.tsv"), sep = "\t")

saveRDS(obj, file.path(OUT, "sc2_primary_integrated.rds"))
p <- DimPlot(obj, group.by = c(cl, "lineage_auto", "dataset", "condition"), ncol = 2, raster = TRUE, label = TRUE, repel = TRUE) & NoLegend()
ggsave(file.path(FIG, "sc2_umap_overview.png"), p, width = 14, height = 12, dpi = 120)
p <- DotPlot(obj, features = unique(unlist(lapply(markers, head, 3))), group.by = cl) + RotatedAxis()
ggsave(file.path(FIG, "sc2_dotplot_markers_res1.png"), p, width = 18, height = 12, dpi = 110)
message("DONE: ", ncol(obj), " cells; clusters res1: ", length(unique(obj[[cl]][, 1])))
```

### `scripts/sc3_clean_export_cnv.R`

*42 lines.*


```r
#!/usr/bin/env Rscript
# Clean clusters (drop c23/c25, split c22 into pDC/plasma, flag c13 stress), set major lineage,
# export epithelial cells + per-dataset non-epithelial reference cells (raw counts) for infercnvpy.
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(data.table) })
set.seed(1)
OUT <- "/mnt/raid5/martinliu/PRAD/data/proc/sc"
obj <- readRDS(file.path(OUT, "sc2_primary_integrated.rds"))
cl <- as.character(obj$RNA_snn_res.1)
obj <- obj[, !cl %in% c("23", "25")]; cl <- as.character(obj$RNA_snn_res.1)

lineage <- c(`0` = "T", `1` = "T", `2` = "T", `3` = "T", `5` = "T", `7` = "T", `13` = "T", `24` = "T", `11` = "NK",
             `6` = "B", `22` = "pDC_or_plasma", `9` = "Myeloid", `16` = "Myeloid", `18` = "Myeloid", `12` = "Mast",
             `4` = "Endothelial", `21` = "Endothelial", `15` = "SMC_Pericyte", `17` = "SMC_Pericyte", `20` = "Fibroblast",
             `8` = "Luminal", `19` = "Luminal", `10` = "Basal", `14` = "Club")
stopifnot(all(cl %in% names(lineage)))
obj$lineage <- unname(lineage[cl])
obj$stress_cluster <- cl == "13"
# c22: per-cell call by pDC vs plasma module score
obj <- AddModuleScore(obj, list(pDC = c("LILRA4", "IL3RA", "CLEC4C", "PLD4", "GZMB"), plasma = c("MZB1", "JCHAIN", "IGKC", "IGHG1", "DERL3")), name = "c22ms_", seed = 1)
i22 <- obj$lineage == "pDC_or_plasma"
obj$lineage[i22] <- ifelse(obj$c22ms_1[i22] > obj$c22ms_2[i22], "pDC", "Plasma")
obj$c22ms_1 <- NULL; obj$c22ms_2 <- NULL
obj$compartment <- ifelse(obj$lineage %in% c("Luminal", "Basal", "Club"), "Epithelial",
                    ifelse(obj$lineage %in% c("Endothelial", "SMC_Pericyte", "Fibroblast"), "Stromal", "Immune"))
print(table(obj$lineage, obj$dataset))
saveRDS(obj, file.path(OUT, "sc3_primary_clean.rds"))

## export for infercnvpy
epi <- colnames(obj)[obj$compartment == "Epithelial"]
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
ref_pool <- md[lineage %in% c("T", "Myeloid", "Endothelial", "Fibroblast", "SMC_Pericyte") & !stress_cluster]
ref <- ref_pool[, .SD[sample(.N, min(.N, 600))], by = .(dataset, lineage)]$cell
cells <- c(epi, ref)
m <- LayerData(obj, assay = "RNA", layer = "counts")[, cells]
d <- file.path(OUT, "cnv_input"); dir.create(d, showWarnings = FALSE)
writeMM(m, file.path(d, "counts.mtx"))
fwrite(data.table(gene = rownames(m)), file.path(d, "genes.tsv"), col.names = FALSE)
o <- md[match(cells, cell), .(cell, sample, dataset, patient, condition, grade, lineage, cluster = RNA_snn_res.1)]
o[, cnv_ref_group := ifelse(cell %in% ref, paste0("ref_", dataset, "_", lineage), "query")]
fwrite(o, file.path(d, "obs.tsv"), sep = "\t")
message("exported ", length(epi), " epithelial + ", length(ref), " reference cells")
```

### `scripts/sc4_infercnv.py`

*63 lines.*


```python
#!/usr/bin/env python3
"""infercnvpy per dataset: epithelial query cells vs that dataset's own immune/stromal reference cells.
Outputs per-cell CNV score, CNV-space leiden cluster, reference-based threshold, chromosome heatmaps."""
import gzip, re, sys
import numpy as np, pandas as pd, scanpy as sc, infercnvpy as cnv
from scipy import io, sparse
import matplotlib; matplotlib.use("Agg")

D = "/mnt/raid5/martinliu/PRAD/data/proc/sc/cnv_input"
RES = "/mnt/raid5/martinliu/PRAD/results/sc/cnv"; FIG = "/mnt/raid5/martinliu/PRAD/figures/sc/cnv"
GTF = "/mnt/raid5/martinliu/hypoxia/data/raw/ref/hg38/gencode.v44.annotation.gtf.gz"
sc.settings.figdir = FIG

X = io.mmread(f"{D}/counts.mtx").T.tocsr()
genes = pd.read_csv(f"{D}/genes.tsv", header=None)[0].values
obs = pd.read_csv(f"{D}/obs.tsv", sep="\t").set_index("cell")
ad = sc.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))

rows = []
with gzip.open(GTF, "rt") as fh:
    for line in fh:
        if line.startswith("#"): continue
        f = line.split("\t", 9)
        if f[2] != "gene": continue
        name = re.search(r'gene_name "([^"]+)"', f[8]).group(1)
        rows.append((name, f[0], int(f[3]), int(f[4])))
pos = pd.DataFrame(rows, columns=["gene", "chromosome", "start", "end"])
pos = pos[pos.chromosome.isin([f"chr{i}" for i in list(range(1, 23)) + ["X"]])].drop_duplicates("gene", keep=False).set_index("gene")
ad = ad[:, ad.var_names.isin(pos.index)].copy()
ad.var = ad.var.join(pos)
print(f"genes with position: {ad.n_vars}", flush=True)

sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)
out = []
for ds in sorted(ad.obs.dataset.unique()):
    a = ad[ad.obs.dataset == ds].copy()
    refs = sorted(c for c in a.obs.cnv_ref_group.unique() if c != "query")
    cnv.tl.infercnv(a, reference_key="cnv_ref_group", reference_cat=refs, window_size=250, n_jobs=16)
    cnv.tl.pca(a); cnv.pp.neighbors(a); cnv.tl.leiden(a, resolution=0.5)
    m = a.obsm["X_cnv"]; m = m.toarray() if sparse.issparse(m) else m
    a.obs["cnv_score_cell"] = np.sqrt(np.mean(m ** 2, axis=1))
    is_ref = a.obs.cnv_ref_group != "query"
    thr = np.quantile(a.obs.cnv_score_cell[is_ref], 0.99)
    a.obs["cnv_ref_q99"] = thr
    a.obs["cnv_high"] = a.obs.cnv_score_cell > thr
    # cluster-level CNV score (more robust than single cells)
    a.obs["cnv_leiden"] = ds + "_" + a.obs.cnv_leiden.astype(str)
    a.obs["cnv_leiden_mean"] = a.obs.groupby("cnv_leiden", observed=True).cnv_score_cell.transform("mean")
    a.obs["cnv_leiden_frac_ref"] = a.obs.assign(r=is_ref).groupby("cnv_leiden", observed=True).r.transform("mean")
    out.append(a.obs)
    a.obs["group"] = np.where(is_ref, "reference", a.obs.condition + "_" + a.obs.lineage)
    cnv.pl.chromosome_heatmap(a, groupby="group", show=False, save=f"_{ds}_by_group.png")
    cnv.pl.chromosome_heatmap(a[~is_ref.values], groupby="sample", show=False, save=f"_{ds}_epithelial_by_sample.png")
    cnv.pl.chromosome_heatmap(a, groupby="cnv_leiden", show=False, save=f"_{ds}_by_cnvleiden.png")
    print(ds, "cells", a.n_obs, "ref q99", round(thr, 4), "query cnv_high frac", round(a.obs.cnv_high[~is_ref].mean(), 3), flush=True)
res = pd.concat(out)
res.to_csv(f"{RES}/sc4_cnv_per_cell.tsv", sep="\t")
q = res[res.cnv_ref_group == "query"]
q.groupby(["dataset", "condition", "lineage"]).agg(n=("cnv_high", "size"), frac_cnv_high=("cnv_high", "mean"), med_score=("cnv_score_cell", "median")).to_csv(f"{RES}/sc4_cnv_summary_by_group.tsv", sep="\t")
q.groupby(["dataset", "sample", "condition"]).agg(n=("cnv_high", "size"), frac_cnv_high=("cnv_high", "mean"), med_score=("cnv_score_cell", "median")).to_csv(f"{RES}/sc4_cnv_summary_by_sample.tsv", sep="\t")
res.groupby("cnv_leiden").agg(n=("cnv_high", "size"), frac_ref=("cnv_leiden_frac_ref", "first"), mean_score=("cnv_leiden_mean", "first"), frac_tumor=("condition", lambda s: (s == "tumor").mean()), top_sample=("sample", lambda s: s.value_counts().index[0]), frac_top_sample=("sample", lambda s: s.value_counts(normalize=True).iloc[0])).to_csv(f"{RES}/sc4_cnv_leiden_summary.tsv", sep="\t")
print("DONE", flush=True)
```

### `scripts/sc5_malignant_call.R`

*43 lines.*


```r
#!/usr/bin/env Rscript
# Malignant luminal call: PCa marker score, validated against CNV-confirmed clones (positives) vs benign luminal cells (negatives).
suppressPackageStartupMessages({ library(Seurat); library(data.table); library(UCell); library(ggplot2) })
set.seed(1)
OUT <- "/mnt/raid5/martinliu/PRAD/data/proc/sc"; RES <- "/mnt/raid5/martinliu/PRAD/results/sc"; FIG <- "/mnt/raid5/martinliu/PRAD/figures/sc"
obj <- readRDS(file.path(OUT, "sc3_primary_clean.rds"))
cnv <- fread(file.path(RES, "cnv/sc4_cnv_per_cell.tsv"))
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
md <- merge(md, cnv[, .(cell, cnv_score_cell, cnv_high, cnv_leiden)], by = "cell", all.x = TRUE, sort = FALSE)[match(colnames(obj), cell)]

pca_up <- intersect(c("AMACR", "GOLM1", "PCA3", "TDRD1", "DLX1", "HPN", "OR51E2", "ERG", "CRISP3", "SPON2", "TRPM8", "PLA2G7", "SIM2", "GCNT1"), rownames(obj))
benign_lum <- intersect(c("MSMB", "KRT15", "CD38", "LTF", "ANPEP", "SLC14A1"), rownames(obj))
message("PCa genes used: ", paste(pca_up, collapse = ","), " | benign genes: ", paste(benign_lum, collapse = ","))
obj <- AddModuleScore_UCell(obj, features = list(pca_up = pca_up, benign = benign_lum), ncores = 16)
md[, pca_score := obj$pca_up_UCell][, benign_score := obj$benign_UCell][, tumor_minus_benign := pca_score - benign_score]

# positives: CNV-confirmed clones; PCA11-T luminal cells with cnv_high
md[, cnv_clone := cnv_leiden %in% c("GSE193337_5", "GSE193337_7") | (sample == "SCG-PCA11-T-LG" & lineage == "Luminal" & cnv_high %in% TRUE)]
md[, truth := fifelse(cnv_clone & lineage == "Luminal", "pos", fifelse(lineage == "Luminal" & condition %in% c("healthy", "adjacent_normal"), "neg", NA_character_))]
auc <- function(x, y) { r <- rank(c(x, y)); (sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2) / (length(x) * length(y)) }
ev <- md[!is.na(truth)]
for (v in c("pca_score", "tumor_minus_benign", "cnv_score_cell"))
    message(sprintf("AUC %-20s pos=%d neg=%d : %.3f", v, sum(ev$truth == "pos"), sum(ev$truth == "neg"), auc(ev[truth == "pos"][[v]], ev[truth == "neg"][[v]])))
# per-dataset threshold = 95th percentile of benign luminal cells (tumor_minus_benign)
thr <- md[lineage == "Luminal" & condition %in% c("healthy", "adjacent_normal"), .(thr = quantile(tumor_minus_benign, 0.95)), by = dataset]
thr <- rbind(thr, data.table(dataset = "GSE157703", thr = median(thr$thr)))  # no benign cells in GSE157703
md[thr, thr := i.thr, on = "dataset"]
md[, malignant := lineage == "Luminal" & condition == "tumor" & (tumor_minus_benign > thr | cnv_clone)]
message("sensitivity on CNV clones: ", round(md[truth == "pos", mean(tumor_minus_benign > thr | FALSE)], 3),
        " | false-positive rate on benign luminal: ", round(md[truth == "neg", mean(tumor_minus_benign > thr)], 3))
summ <- md[lineage == "Luminal" & condition == "tumor", .(n_luminal = .N, n_malignant = sum(malignant), frac = round(mean(malignant), 3),
          n_cnv_clone = sum(cnv_clone), author_tumor = sum(author_label %in% "Tumor"), author_tumor_called = sum(author_label %in% "Tumor" & malignant)), by = .(dataset, sample, grade)]
print(summ[order(dataset, sample)])
fwrite(summ, file.path(RES, "sc5_malignant_by_sample.tsv"), sep = "\t")
obj$pca_score <- md$pca_score; obj$benign_score <- md$benign_score; obj$tumor_minus_benign <- md$tumor_minus_benign
obj$cnv_score <- md$cnv_score_cell; obj$cnv_clone <- md$cnv_clone; obj$malignant <- md$malignant
obj$celltype_major <- ifelse(obj$malignant, "Malignant_luminal", obj$lineage)
saveRDS(obj, file.path(OUT, "sc5_primary_annotated.rds"))
fwrite(md[, .(cell, sample, dataset, condition, lineage, pca_score, benign_score, tumor_minus_benign, cnv_score_cell, cnv_clone, malignant)], file.path(RES, "sc5_epithelial_scores.tsv.gz"), sep = "\t")
p <- ggplot(md[lineage == "Luminal"], aes(condition, tumor_minus_benign, fill = condition)) + geom_violin(scale = "width") + facet_wrap(~dataset) + theme_bw()
ggsave(file.path(FIG, "sc5_luminal_tumor_score.png"), p, width = 10, height = 4, dpi = 120)
print(table(obj$celltype_major, obj$condition))
```

### `scripts/sp1_visium_preprocess.R`

*87 lines.*


```r
#!/usr/bin/env Rscript
# GSE278936 (Kiviaho 2024) fresh-frozen Visium: 17 treatment-naive PCa (TRNA) + 4 BPH sections.
# Per spot: QC (>= 500 UMI, >= 250 genes), log CPM, NNLS deconvolution, signature scores, and inferCNV-style copy-number profile.
# Deconvolution (no RCTD available): non-negative least squares on marker genes against an scRNA pseudo-bulk reference
#   (gn1 major types; Fibroblast/SMC_Pericyte replaced by st1 mesenchymal subtypes, all conditions pooled). Markers: top 25 genes per
#   type by log2 ratio to the highest other type (CPM >= 20). Linear mixing on CPM scale (genes scaled by reference mean); fractions =
#   NNLS weights normalised to sum 1 (transcript fractions, not cell counts).
# Scores (mean log1p CPM of genes, then z within section): CAF12, AR (Hallmark androgen response minus CAF12), SPP1-TAM, EPI.
# CNV (as inferCNV): genes with mean CPM >= 10 over all spots, ordered by hg19 position; log1p CPM minus the per-gene mean of
#   epithelial-rich spots (epithelial fraction >= 0.5) pooled over BPH sections; clipped at +-3; 101-gene moving average within
#   chromosome; each spot centred on its own median. Regional scores: 10q23 (chr10 84-95 Mb, PTEN gene itself excluded so the score is
#   independent of PTEN mRNA), 8p21 (chr8 20-28 Mb, NKX3-1 region, positive control), chr10 rest (10p + 10q distal, local control).
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(quadprog); library(Seurat); library(msigdbr)
    library(GenomicRanges); library(TxDb.Hsapiens.UCSC.hg19.knownGene); library(org.Hs.eg.db) })
R <- "/mnt/raid5/martinliu/PRAD/data/raw/spatial/GSE278936/raw"; P <- "/mnt/raid5/martinliu/PRAD/data/proc"; RES <- "/mnt/raid5/martinliu/PRAD/results"
OUT <- file.path(P, "spatial"); dir.create(OUT, showWarnings = FALSE); dir.create(file.path(RES, "spatial"), showWarnings = FALSE)
caf <- c("POSTN", "COL11A1", "CTHRC1", "MMP11", "FAP", "COMP", "SULF1", "INHBA", "THBS2", "COL10A1", "ASPN", "COL1A1")
secs <- unique(sub("_(barcodes|features|matrix|scalefactors|tissue).*", "", list.files(R)))
secs <- secs[grepl("_(TRNA|BPH)_", secs)]; cat("sections:", length(secs), "\n")

## read
rd <- function(s) { m <- readMM(file.path(R, paste0(s, "_matrix.mtx.gz"))); f <- fread(file.path(R, paste0(s, "_features.tsv.gz")), header = FALSE)
    b <- fread(file.path(R, paste0(s, "_barcodes.tsv.gz")), header = FALSE)$V1; rownames(m) <- make.unique(f$V2); colnames(m) <- paste(s, b, sep = "|")
    pos <- fread(file.path(R, paste0(s, "_tissue_positions_list.csv.gz")), header = FALSE, col.names = c("bc", "in_tissue", "row", "col", "py", "px"))
    pos <- pos[in_tissue == 1][, spot := paste(s, bc, sep = "|")]; m <- as(m[, intersect(colnames(m), pos$spot)], "CsparseMatrix")
    list(m = m, pos = pos[match(colnames(m), spot)]) }
X <- lapply(setNames(secs, secs), rd)
genes <- Reduce(intersect, lapply(X, function(x) rownames(x$m)))
cnt <- do.call(cbind, lapply(X, function(x) x$m[genes, ])); pos <- rbindlist(lapply(names(X), function(s) X[[s]]$pos[, section := s]))
pos[, `:=`(umi = colSums(cnt), ngene = colSums(cnt > 0))]
keep <- pos$umi >= 500 & pos$ngene >= 250; cat(sprintf("spots in tissue %d, after QC %d\n", nrow(pos), sum(keep)))
cnt <- cnt[, keep]; pos <- pos[keep]; pos[, group := fifelse(grepl("_BPH_", section), "BPH", "TRNA")]
cpm <- t(t(cnt) / colSums(cnt)) * 1e6; lg <- cpm; lg@x <- log1p(lg@x)

## reference
g1 <- fread(file.path(RES, "sc/gn1_mean_cpm_by_celltype.tsv.gz"))
mes <- readRDS(file.path(P, "sc/st1_mes.rds")); mes <- subset(mes, cells = colnames(mes)[!mes$subtype %in% c("lowQ", "doublet_T", "Schwann")])
mc <- GetAssayData(mes, assay = "RNA", layer = "counts")
mref <- sapply(split(colnames(mes), mes$subtype), function(cl) { s <- rowSums(mc[, cl, drop = FALSE]); s / sum(s) * 1e6 })
ref <- as.matrix(g1[, !c("gene", "Fibroblast", "SMC_Pericyte"), with = FALSE]); rownames(ref) <- g1$gene
cg <- Reduce(intersect, list(rownames(ref), rownames(mref), genes)); ref <- cbind(ref[cg, ], mref[cg, ])
mk <- unique(unlist(lapply(colnames(ref), function(k) { o <- apply(ref[, colnames(ref) != k, drop = FALSE], 1, max)
    r <- log2((ref[, k] + 1) / (o + 1)); r <- r[ref[, k] >= 20]; names(sort(r, decreasing = TRUE))[1:min(25, length(r))] })))
cat(sprintf("reference: %d types, %d marker genes\n", ncol(ref), length(mk)))
gs <- rowMeans(ref[mk, ]); A <- ref[mk, ] / gs; Y <- as.matrix(cpm[mk, ]) / gs  # linear mixing on CPM scale, genes scaled by reference mean
D <- crossprod(A) + diag(1e-6, ncol(A)); Am <- diag(ncol(A))
W <- t(apply(Y, 2, function(y) solve.QP(D, crossprod(A, y), Am, rep(0, ncol(A)))$solution)); colnames(W) <- colnames(ref)
Fr <- W / rowSums(W); Fr[!is.finite(Fr)] <- 0
pos <- cbind(pos, as.data.table(Fr)[, setnames(.SD, paste0("f_", names(.SD)))])
pos[, `:=`(f_epi = f_Luminal + f_Malignant_luminal + f_Basal + f_Club, f_SMC = f_vSMC + f_SMC_stromal, f_fib = f_Fib_APOD + f_Fib_PI16 + f_Myofib_CCL19 + f_Infl_CCL2_IL6)]

## scores
hm <- as.data.table(tryCatch(msigdbr(species = "Homo sapiens", collection = "H"), error = function(e) msigdbr(species = "Homo sapiens", category = "H")))
ar <- setdiff(hm[gs_name == "HALLMARK_ANDROGEN_RESPONSE", gene_symbol], caf)
sigs <- list(CAF12 = caf, AR = ar, TAM_SPP1 = c("SPP1", "APOE", "TREM2", "GPNMB", "CD9"), EPI = c("EPCAM", "KRT8", "KRT18", "CDH1", "CLDN4", "KRT19"),
             vSMC_sig = c("MYH11", "ACTG2", "CNN1", "DES", "SYNPO2", "LMOD1"))
for (k in names(sigs)) { g <- intersect(sigs[[k]], rownames(lg)); pos[, (k) := colMeans(as.matrix(lg[g, ]))] }
pos[, (paste0(names(sigs), "_z")) := lapply(.SD, function(v) as.vector(scale(v))), by = section, .SDcols = names(sigs)]
pos[, `:=`(PTEN_lg = lg["PTEN", ], SPP1_lg = lg["SPP1", ])]

## CNV
txg <- suppressMessages(genes(TxDb.Hsapiens.UCSC.hg19.knownGene)); txg$symbol <- suppressMessages(mapIds(org.Hs.eg.db, txg$gene_id, "SYMBOL", "ENTREZID"))
gp <- data.table(gene = txg$symbol, chr = sub("^chr", "", as.character(seqnames(txg))), start = start(txg))[!is.na(gene) & chr %in% as.character(1:22)][!duplicated(gene)]
gp[, chr := as.integer(chr)]; cg <- gp[gene %in% rownames(cpm)][order(chr, start)]
cg <- cg[gene %in% names(which(Matrix::rowMeans(cpm[cg$gene, ]) >= 10))]
cat(sprintf("CNV genes: %d\n", nrow(cg)))
refspots <- pos[group == "BPH" & f_epi >= 0.5, spot]; cat(sprintf("CNV reference: %d epithelial-rich BPH spots\n", length(refspots)))
E <- as.matrix(lg[cg$gene, ]); E <- pmin(pmax(E - rowMeans(E[, refspots]), -3), 3)
ma <- function(v, k = 101) { n <- length(v); if (n < k) return(rep(mean(v), n)); f <- stats::filter(v, rep(1 / k, k), sides = 2)
    h <- (k - 1) / 2; f[1:h] <- f[h + 1]; f[(n - h + 1):n] <- f[n - h]; as.numeric(f) }
S <- matrix(NA_real_, nrow(E), ncol(E), dimnames = dimnames(E))
for (ch in unique(cg$chr)) { i <- which(cg$chr == ch); S[i, ] <- apply(E[i, , drop = FALSE], 2, ma) }
S <- sweep(S, 2, apply(S, 2, median))
reg <- function(ch, a, b, excl = NULL) { i <- which(cg$chr == ch & cg$start >= a * 1e6 & cg$start <= b * 1e6 & !cg$gene %in% excl); colMeans(S[i, , drop = FALSE]) }
pos[, `:=`(cnv_10q23 = reg(10, 84, 95, "PTEN"), cnv_8p21 = reg(8, 20, 28), cnv_10ctrl = (reg(10, 0, 40) + reg(10, 100, 136)) / 2)]
saveRDS(list(S = S, genes = cg), file.path(OUT, "sp1_cnv_smoothed.rds"))
saveRDS(list(cnt = cnt, pos = pos), file.path(OUT, "sp1_visium.rds"))
fwrite(pos, file.path(RES, "spatial/sp1_spots.tsv.gz"), sep = "\t")

## quick checks
cat("\nmedian fractions by group:\n"); print(pos[, lapply(.SD, function(v) round(median(v), 3)), by = group, .SDcols = c("f_epi", "f_Malignant_luminal", "f_fib", "f_SMC", "f_Endothelial", "f_Myeloid")])
ep <- pos[f_epi >= 0.5 & group == "TRNA"]
cat(sprintf("\nepithelial-rich TRNA spots: %d; cor(10q23 CNV, PTEN mRNA) = %.2f; cor(10q23, 10 control) = %.2f\n", nrow(ep),
    cor(ep$cnv_10q23, ep$PTEN_lg), cor(ep$cnv_10q23, ep$cnv_10ctrl)))
print(ep[, .(n = .N, cnv_10q23 = round(median(cnv_10q23), 3), q10_10q23 = round(quantile(cnv_10q23, 0.1), 3), cnv_8p21 = round(median(cnv_8p21), 3),
             PTEN = round(median(PTEN_lg), 2), r_cnv_pten = round(cor(cnv_10q23, PTEN_lg), 2), malig = round(median(f_Malignant_luminal), 2)), by = section])
```
