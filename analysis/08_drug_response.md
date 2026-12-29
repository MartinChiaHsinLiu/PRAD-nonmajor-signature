# 08. Candidate drugs for high-risk patients

Corresponds to v12 **Section 5** ("藥物反應分析") and **Supplementary S9** ("High-risk 病人的候選藥物").

## Underlying predictions

- `tm8_oncopredict.R`: **oncoPredict** (ridge regression `calcPhenotype`) predicted drug sensitivity for every non-major tumour
  of TCGA/Stockholm/CamCaP/DKFZ, trained on the oncoPredict reference panels (OSF `c6tfx`, `DataFiles.zip`):
  **GDSC2** (805 cell lines, RMA log2 expression, IC50) and **CTRP2** (829 cell lines, log2(TPM+1), AUC). `batchCorrect = "eb"`
  (ComBat) homogenises training and test expression.
- `tm9_drug_compare.R`: high- vs low-risk comparison of every predicted drug (Cliff's delta, Wilcoxon, GG-adjusted rank
  regression), per cohort, with a signed-Stouffer combination across the 3 validation cohorts and BH FDR within each training
  panel (GDSC2 / CTRP2).

## The ranked candidate list (S9)

- `dr1_drug_rank.R`: first ranking rule (significance + high-risk-group response percentile among the training cell lines).
- `dr3_per_cohort_rank.R`: **every cohort analysed separately** (not combined) — the rule actually used for selection.
- `dr4_heatmap.R`: heatmap of Cliff's delta for every drug significant in >= 2 cohorts.
- `dr5_core_drugs.R`: **the final candidate list** — drugs passing in >= 3 of the 4 cohorts, all in the same direction
  (high-risk predicted *more* sensitive), ranked by the signed Stouffer p-value over all 4 cohorts. This is the script v12 S9
  and S15 cite directly ("程式 scripts/dr5_core_drugs.R，結果 results/drug/dr5_core_drugs.tsv").
- `dr2_build_report.py` / `dr6_core_section.py`: the companion HTML report builders
  (`non-major-risk-PRAD/report_drug_ranking_highrisk.html`, cited in S9 as the source of the full per-cohort detail).

## Result (S9)

15 drugs pass (1 GDSC2, 14 CTRP2): microtubule agents (vincristine, paclitaxel, docetaxel), spindle/cell-cycle inhibitors
(SB-743921/KIF11, BI 2536 and rigosertib/PLK1, dinaciclib/CDK), and a DNA crosslinker (mitomycin-C). Of these, only
**docetaxel** (rank 15) is current NCCN-guideline prostate-cancer therapy (mHSPC triplet, mCRPC) — and it is the *only* one of
the 15 that stops being consistent after Grade-Group adjustment. The pattern is consistent with these drugs tracking general
proliferation rather than a high-risk-specific vulnerability (discussed in S9's "判讀").


---

## Source code

### `scripts/tm8_oncopredict.R`

*47 lines.*


```r
#!/usr/bin/env Rscript
# Aim 2 item 1: predicted drug sensitivity (oncoPredict 1.2 calcPhenotype, ridge regression) for the non-major tumours of TCGA, Stockholm,
# CamCaP and DKFZ, trained on the oncoPredict training sets (OSF c6tfx, DataFiles.zip):
#   GDSC2: RMA log2 expression of 805 cell lines, phenotype = IC50 (exp of the distributed ln IC50, as in the oncoPredict vignette);
#   CTRP2: log2(TPM + 1) of 829 cell lines (TPM distributed un-logged), phenotype = AUC as distributed.
# Test input = the frozen scale (tm_expr_log2.rds: log2(TPM + 1) for TCGA / DKFZ, log2 Illumina values for Stockholm / CamCaP).
# Settings as in the oncoPredict vignette: batchCorrect = "eb" (ComBat between training and test, the method's own homogenisation),
# powerTransformPhenotype = TRUE, removeLowVaryingGenes = 0.2 (from homogenised data), minNumSamples = 10, selection = 1.
# Each cohort x training set x drug chunk runs in its own single-threaded process (OPENBLAS_NUM_THREADS = 1; 8 multi-threaded runs
# oversubscribed the 24 cores and stalled): Rscript tm8_oncopredict.R <cohort> <GDSC2|CTRP2> <chunk> <n_chunks>
#   -> results/tme/oncopredict/chunks/<cohort>_<set>_<chunk>.tsv. The drugs are split into n_chunks column blocks; ComBat and the gene
#   filter are deterministic, so each chunk sees the same homogenised data as a single run would.
# No arguments: launches 8 x 3 = 24 processes; "combine": merges the chunks into results/tme/oncopredict/<cohort>_<set>.tsv
#   (sample x drug, higher = more resistant).
suppressPackageStartupMessages({ library(data.table) })
R <- "/mnt/raid5/martinliu/PRAD"; TR <- file.path(R, "data/raw/oncopredict/DataFiles/DataFiles/Training Data")
OD <- file.path(R, "results/tme/oncopredict"); dir.create(OD, showWarnings = FALSE)
CD <- file.path(OD, "chunks"); dir.create(CD, showWarnings = FALSE); NCH <- 3
a <- commandArgs(TRUE)
if (length(a) == 0) {
    me <- normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
    for (k in c("TCGA", "Stockholm", "CamCaP", "DKFZ")) for (s in c("GDSC2", "CTRP2")) for (i in seq_len(NCH)) {
        lg <- file.path(CD, sprintf("%s_%s_%d.log", k, s, i))
        system2("/usr/local/bin/Rscript", c("--max-ppsize=500000", me, k, s, i, NCH), stdout = lg, stderr = lg, wait = FALSE,
                env = c("OPENBLAS_NUM_THREADS=1", "OMP_NUM_THREADS=1", "MKL_NUM_THREADS=1")) }
    quit("no")
}
if (a[1] == "combine") {
    for (k in c("TCGA", "Stockholm", "CamCaP", "DKFZ")) for (s in c("GDSC2", "CTRP2")) {
        f <- file.path(CD, sprintf("%s_%s_%d.tsv", k, s, seq_len(NCH))); if (!all(file.exists(f))) { message(k, " ", s, ": missing chunks"); next }
        o <- Reduce(function(x, y) merge(x, y, by = "sample", sort = FALSE), lapply(f, fread))
        fwrite(o, file.path(OD, sprintf("%s_%s.tsv", k, s)), sep = "\t"); message(sprintf("%s %s: %d samples x %d drugs", k, s, nrow(o), ncol(o) - 1)) }
    quit("no")
}
suppressPackageStartupMessages(library(oncoPredict))
k <- a[1]; s <- a[2]; ch <- as.integer(a[3]); nch <- as.integer(a[4]); x <- readRDS(file.path(R, "data/proc/ml/tm_expr_log2.rds"))[[k]]
if (s == "GDSC2") { te <- readRDS(file.path(TR, "GDSC2_Expr (RMA Normalized and Log Transformed).rds")); tp <- exp(readRDS(file.path(TR, "GDSC2_Res.rds")))
} else { te <- log2(readRDS(file.path(TR, "CTRP2_Expr (TPM, not log transformed).rds")) + 1); tp <- readRDS(file.path(TR, "CTRP2_Res.rds")) }
tp <- as.matrix(tp)[, sort(rep_len(seq_len(nch), ncol(tp))) == ch, drop = FALSE]
t0 <- Sys.time()
o <- calcPhenotype(trainingExprData = te, trainingPtype = tp, testExprData = x, batchCorrect = "eb", powerTransformPhenotype = TRUE,
              removeLowVaryingGenes = 0.2, minNumSamples = 10, printOutput = FALSE, removeLowVaringGenesFrom = "homogenizeData", selection = 1)
if (is.list(o) && !is.matrix(o)) o <- o$DrugPredictions  # oncoPredict 1.2 returns the sample x drug matrix (folder = FALSE writes no file)
o <- data.table(sample = rownames(o), o)
fwrite(o, file.path(CD, sprintf("%s_%s_%d.tsv", k, s, ch)), sep = "\t")
message(sprintf("%s %s chunk %d: %d samples x %d drugs, %.1f min", k, s, ch, nrow(o), ncol(o) - 1, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
```

### `scripts/tm9_drug_compare.R`

*39 lines.*


```r
#!/usr/bin/env Rscript
# Aim 2 item 1 (comparison): predicted drug response (tm8 oncoPredict; GDSC2 IC50, CTRP2 AUC; higher = more resistant), high- vs low-risk
# (frozen signature groups, high = score > cohort median). Statistics as in tm3: Cliff's delta (negative = high-risk predicted more
# sensitive), Wilcoxon p, Grade-Group-adjusted rank-regression p; validation = signed Stouffer over Stockholm, CamCaP, DKFZ; BH FDR
# within each training set. Consistent = TCGA FDR < 0.05 and validation FDR < 0.05 with the same sign (unadjusted; _adj after GG).
# Output: results/tme/tm9_drug_per_cohort.tsv, results/tme/tm9_drug_summary.tsv.
suppressPackageStartupMessages({ library(data.table) })
R <- "/mnt/raid5/martinliu/PRAD"; OUT <- file.path(R, "results/tme"); OD <- file.path(OUT, "oncopredict")
g <- fread(file.path(R, "results/ml/ml12_scores_all.tsv"))[cohort %in% c("TCGA", "Stockholm", "CamCaP", "DKFZ")]
g[, high := as.integer(Signature > median(Signature)), by = cohort]
D <- readRDS(file.path(R, "data/proc/ml/ml0_data.rds"))$D
cl <- rbindlist(lapply(unique(g$cohort), function(k) D[[k]]$clin[, .(cohort = k, sample, gg)])); g <- merge(g, cl, by = c("cohort", "sample"))
f <- rbindlist(lapply(list.files(OD, "\\.tsv$", full.names = TRUE), function(p) { b <- strsplit(sub("\\.tsv$", "", basename(p)), "_")[[1]]
    melt(fread(p), id.vars = "sample", variable.name = "drug", value.name = "value")[, `:=`(cohort = b[1], set = b[2])] }))
f[, sample := as.character(sample)]; f <- merge(f, g[, .(cohort, sample, high, gg)], by = c("cohort", "sample"))
cliff <- function(x, y) { r <- rank(c(x, y)); n1 <- length(x); n2 <- length(y); 2 * ((sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)) - 1 }
per <- f[, { x <- value[high == 1]; y <- value[high == 0]
    if (sum(!is.na(value)) < 20 || sd(value, na.rm = TRUE) == 0) NULL else {
    rk <- rank(value); gg5 <- factor(pmin(gg, 5)); ok <- !is.na(gg5); ap <- summary(lm(rk[ok] ~ high[ok] + gg5[ok]))$coefficients[2, ]
    .(n = .N, med_high = median(x), med_low = median(y), cliff = cliff(x, y), p = wilcox.test(x, y)$p.value, adj_t = ap[[3]], adj_p = ap[[4]]) } },
    by = .(set, cohort, drug)]
fwrite(per, file.path(OUT, "tm9_drug_per_cohort.tsv"), sep = "\t")
stouffer <- function(p, s, n) { z <- qnorm(p / 2, lower.tail = FALSE) * sign(s); Z <- sum(sqrt(n) * z) / sqrt(sum(n)); c(Z, 2 * pnorm(-abs(Z))) }
tc <- per[cohort == "TCGA", .(set, drug, tcga_cliff = cliff, tcga_p = p, tcga_adj_t = adj_t, tcga_adj_p = adj_p)]
va <- per[cohort != "TCGA", { a <- stouffer(p, cliff, n); b <- stouffer(adj_p, adj_t, n)
    .(val_k = .N, val_cliff = sum(n * cliff) / sum(n), val_p = a[2], val_adj_Z = b[1], val_adj_p = b[2], val_n_same_sign = sum(sign(cliff) == sign(sum(n * cliff)))) },
    by = .(set, drug)]
res <- merge(tc, va[val_k == 3], by = c("set", "drug"))
res[, `:=`(tcga_fdr = p.adjust(tcga_p, "BH"), tcga_adj_fdr = p.adjust(tcga_adj_p, "BH"), val_fdr = p.adjust(val_p, "BH"), val_adj_fdr = p.adjust(val_adj_p, "BH")), by = set]
res[, consistent := tcga_fdr < 0.05 & val_fdr < 0.05 & sign(tcga_cliff) == sign(val_cliff)]
res[, consistent_adj := tcga_adj_fdr < 0.05 & val_adj_fdr < 0.05 & sign(tcga_adj_t) == sign(val_adj_Z)]
res[, high_risk := fifelse(tcga_cliff < 0, "more sensitive", "more resistant")]
setorder(res, set, -consistent_adj, -consistent, tcga_cliff); fwrite(res, file.path(OUT, "tm9_drug_summary.tsv"), sep = "\t")
print(res[, .(drugs = .N, consistent = sum(consistent), consistent_adj = sum(consistent_adj), sens = sum(consistent_adj & tcga_cliff < 0),
              resist = sum(consistent_adj & tcga_cliff > 0)), by = set])
options(width = 220)
for (s in unique(res$set)) print(res[set == s & consistent_adj == TRUE & tcga_cliff < 0][order(tcga_cliff)][1:min(.N, 30),
    .(set, drug, tcga_cliff = round(tcga_cliff, 2), val_cliff = round(val_cliff, 2), same = val_n_same_sign, adj_tcga = signif(tcga_adj_fdr, 2), adj_val = signif(val_adj_fdr, 2))])
```

### `scripts/dr1_drug_rank.R`

*81 lines.*


```r
#!/usr/bin/env Rscript
# Drug ranking for high-risk patients (user request 2026-11-17). Uses the existing oncoPredict predictions (tm8: GDSC2 IC50 in uM, CTRP2 AUC;
# higher = more resistant; values back-transformed to the training scale by oncoPredict) and the high- vs low-risk comparison (tm9:
# frozen 5-gene signature, high = score > cohort median, non-major tumours of TCGA, Stockholm, CamCaP, DKFZ).
# Ranking rule (user's choices):
#   step 1, significance: consistent WITHOUT Grade Group adjustment = TCGA FDR < 0.05 and validation (signed Stouffer over Stockholm,
#     CamCaP, DKFZ) FDR < 0.05, same direction, high-risk predicted MORE sensitive (Cliff's delta < 0); BH FDR within each training set.
#   step 2, sensitivity of the high-risk group: per cohort, the median predicted response of the high-risk tumours is placed in the
#     distribution of the MEASURED responses of the training cell lines for that drug (cell lines with expression and response, as
#     used by calcPhenotype); percentile = % of cell lines with a lower (more sensitive) response. Lower = more sensitive than more
#     cell lines; comparable across drugs. Ranking value = mean percentile over the 4 cohorts (each cohort is homogenised to the cell
#     lines separately by ComBat inside oncoPredict); per-cohort percentiles and the low-risk percentile are reported.
#   Annotation (target, MOA, clinical phase): GLDS Harmonized_Compound_Data_v1.0 (oncoPredict DataFiles).
# Output: results/drug/dr1_drug_rank.tsv (all drugs passing step 1, both sets), dr1_drug_rank_merged.tsv (one row per compound),
#   figures/drug/dr1_top_drugs.png.
suppressPackageStartupMessages({ library(data.table); library(readxl); library(ggplot2) })
R <- "/mnt/raid5/martinliu/PRAD"; OD <- file.path(R, "results/tme/oncopredict"); OUT <- file.path(R, "results/drug"); FG <- file.path(R, "figures/drug")
dir.create(OUT, showWarnings = FALSE); dir.create(FG, showWarnings = FALSE)
TR <- file.path(R, "data/raw/oncopredict/DataFiles/DataFiles/Training Data"); GL <- file.path(R, "data/raw/oncopredict/DataFiles/DataFiles/GLDS")
CO <- c("TCGA", "Stockholm", "CamCaP", "DKFZ")
sm <- fread(file.path(R, "results/tme/tm9_drug_summary.tsv"))
## risk groups (as tm9)
g <- fread(file.path(R, "results/ml/ml12_scores_all.tsv"))[cohort %in% CO]; g[, high := as.integer(Signature > median(Signature)), by = cohort]
## training cell-line responses (as tm8) restricted to lines with expression
cell <- list(GDSC2 = { e <- colnames(readRDS(file.path(TR, "GDSC2_Expr (RMA Normalized and Log Transformed).rds"))); r <- exp(as.matrix(readRDS(file.path(TR, "GDSC2_Res.rds")))); r[intersect(rownames(r), e), ] },
             CTRP2 = { e <- colnames(readRDS(file.path(TR, "CTRP2_Expr (TPM, not log transformed).rds"))); r <- as.matrix(readRDS(file.path(TR, "CTRP2_Res.rds"))); r[intersect(rownames(r), e), ] })
pct <- function(v, ref) { ref <- ref[!is.na(ref)]; 100 * mean(ref < v) }
pc <- rbindlist(lapply(names(cell), function(s) rbindlist(lapply(CO, function(k) {
    x <- melt(fread(file.path(OD, sprintf("%s_%s.tsv", k, s))), id.vars = "sample", variable.name = "drug", value.name = "pred")
    x <- merge(x[, sample := as.character(sample)], g[cohort == k, .(sample, high)], by = "sample")
    x[, .(set = s, cohort = k, n_cells = sum(!is.na(cell[[s]][, as.character(drug[1])])), med_high = median(pred[high == 1]), med_low = median(pred[high == 0]),
          pct_high = pct(median(pred[high == 1]), cell[[s]][, as.character(drug[1])]), pct_low = pct(median(pred[high == 0]), cell[[s]][, as.character(drug[1])])), by = drug] }))))
pc[, drug := as.character(drug)]
fwrite(pc, file.path(OUT, "dr1_percentiles_all.tsv"), sep = "\t")
w <- dcast(pc, set + drug ~ cohort, value.var = "pct_high"); setnames(w, CO, paste0("pct_high_", CO))
w2 <- pc[, .(n_cells = n_cells[1], pct_high_mean = mean(pct_high), pct_low_mean = mean(pct_low), med_high_TCGA = med_high[cohort == "TCGA"],
             med_low_TCGA = med_low[cohort == "TCGA"]), by = .(set, drug)]
## annotation
an <- as.data.table(read_excel(file.path(GL, "CTRPv2/Harmonized_Compound_Data_v1.0.xlsx")))[Dataset %in% c("CTRPv2", "GDSC2_v8.2")]
nm <- function(x) gsub("[^a-z0-9]", "", tolower(x))
an[, `:=`(set = fifelse(Dataset == "CTRPv2", "CTRP2", "GDSC2"), key = nm(Compound_Name_in_Dataset))]
an <- an[!duplicated(an[, .(set, key)]), .(set, key, compound = Harmonized_Compound_Name, targets = gsub(":\\|:", ";", Compound_Molecular_Targets),
                                           moa = Compound_MOA, phase = Compound_Clinical_Phase)]
## step 1 + step 2
res <- merge(sm[consistent == TRUE & tcga_cliff < 0, .(set, drug, tcga_cliff, val_cliff, val_n_same_sign, tcga_fdr, val_fdr, consistent_adj)], w2, by = c("set", "drug"))
res <- merge(res, w, by = c("set", "drug"))
res[, name := sub("_[0-9]+$", "", drug)][, key := nm(name)]
res <- merge(res, an, by = c("set", "key"), all.x = TRUE)
mi <- match(paste(res$set, sub("^x", "", res$key)), paste(an$set, sub("^x", "", an$key)))  # make.names adds a leading X
for (v in c("compound", "targets", "moa", "phase")) set(res, j = v, value = fcoalesce(res[[v]], an[[v]][mi]))
res[, display := fifelse(is.na(compound) | grepl("^[0-9]+$", compound), name, compound)]
setorder(res, set, pct_high_mean); res[, rank_in_set := seq_len(.N), by = set]
fwrite(res[, -"key"], file.path(OUT, "dr1_drug_rank.tsv"), sep = "\t")
## one row per compound across sets (best = lowest mean percentile; both sets listed)
res[, ckey := nm(display)]
mg <- res[, .(display = display[which.min(pct_high_mean)], sets = paste(sort(unique(set)), collapse = "+"), best_pct_high = min(pct_high_mean),
              pct_GDSC2 = if (any(set == "GDSC2")) min(pct_high_mean[set == "GDSC2"]) else NA_real_, pct_CTRP2 = if (any(set == "CTRP2")) min(pct_high_mean[set == "CTRP2"]) else NA_real_,
              cliff_min = min(tcga_cliff), adj_also = any(consistent_adj), targets = targets[which.min(pct_high_mean)], moa = moa[which.min(pct_high_mean)],
              phase = phase[which.min(pct_high_mean)]), by = ckey]
setorder(mg, best_pct_high); mg[, rank := seq_len(.N)]
fwrite(mg[, -"ckey"], file.path(OUT, "dr1_drug_rank_merged.tsv"), sep = "\t")
## figure: top 25 per set, percentile in high vs low (mean of 4 cohorts) and per cohort
top <- res[rank_in_set <= 25]
top[, lab := sprintf("%s%s", display, fifelse(!is.na(phase) & phase == "Launched", " *", ""))]
pl <- melt(top[, c("set", "lab", "rank_in_set", paste0("pct_high_", CO)), with = FALSE], id.vars = c("set", "lab", "rank_in_set"), variable.name = "cohort", value.name = "pct")
pl[, cohort := sub("pct_high_", "", cohort)]
top[, lab := factor(lab, levels = unique(top[order(set, -rank_in_set), lab]))]; pl[, lab := factor(lab, levels = levels(top$lab))]
p1 <- ggplot(top, aes(y = lab)) + geom_segment(aes(x = pct_high_mean, xend = pct_low_mean, yend = lab), colour = "grey70") +
    geom_point(data = pl, aes(x = pct, shape = cohort), colour = "#c0392b", alpha = 0.45, size = 1.6) +
    geom_point(aes(x = pct_low_mean), colour = "#2166AC", size = 2.4) + geom_point(aes(x = pct_high_mean), colour = "#c0392b", size = 2.8) +
    facet_wrap(~ set, scales = "free_y") + scale_x_continuous(limits = c(0, 100)) +
    labs(x = "Percentile among training cell lines (lower = more sensitive)\nred = high-risk (mean of 4 cohorts; open shapes = each cohort), blue = low-risk",
         y = NULL, shape = NULL, caption = "* launched drug (GLDS harmonized annotation)") + theme_bw(10) + theme(legend.position = "top")
ggsave(file.path(FG, "dr1_top_drugs.png"), p1, width = 12, height = 7.5, dpi = 170)
options(width = 230)
print(res[, .N, by = set])
for (s in c("GDSC2", "CTRP2")) print(res[set == s][1:min(.N, 25), .(rank_in_set, display, pct = round(pct_high_mean, 1), low = round(pct_low_mean, 1),
    T = round(pct_high_TCGA), S = round(pct_high_Stockholm), C = round(pct_high_CamCaP), D = round(pct_high_DKFZ), cliff = round(tcga_cliff, 2), adj = consistent_adj,
    moa = substr(moa, 1, 30), phase)])
print(mg[1:30, .(rank, display, sets, best = round(best_pct_high, 1), g = round(pct_GDSC2, 1), c = round(pct_CTRP2, 1), adj_also, moa = substr(moa, 1, 30), phase)])
```

### `scripts/dr2_build_report.py`

*161 lines.*


```python
#!/usr/bin/env python3
"""Report: oncoPredict drug ranking for high-risk patients; every cohort analysed on its own (dr3, main) and the earlier
combined-test ranking (dr1, kept as a secondary section). Output: non-major-risk-PRAD/report_drug_ranking_highrisk.html."""
import base64, csv, re

R = "/mnt/raid5/martinliu/PRAD"
OUT = f"{R}/non-major-risk-PRAD/report_drug_ranking_highrisk.html"
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
CSS = re.search(r"<style>.*?</style>", open(f"{R}/non-major-risk-PRAD/research_log.html").read(), re.S).group(0)
CSS = CSS.replace("</style>", "figure{margin:10px 0;background:#fff;border:1px solid var(--line);border-radius:8px;padding:4px}"
                  "figure img{width:100%;height:auto;display:block}details{margin:8px 0}summary{cursor:pointer;color:var(--accent)}</style>")
res = rd(f"{R}/results/drug/dr1_drug_rank.tsv")
allp = rd(f"{R}/results/drug/dr1_percentiles_all.tsv")
summ = rd(f"{R}/results/tme/tm9_drug_summary.tsv")
CO = ["TCGA", "Stockholm", "CamCaP", "DKFZ"]
f1 = lambda x: "" if x in ("", "NA") else f"{float(x):.1f}"
clean = lambda x: "" if x in ("", "NA") else x.replace(":|:", "; ").strip()


def table(head, rows):
    h = "".join(f"<th>{c}</th>" for c in head)
    b = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows)
    return f'<div class="tw"><table><tr>{h}</tr>{b}</table></div>'


def rows(sub):
    return [[r["rank_in_set"], f'<b>{r["display"]}</b>', f1(r["pct_high_mean"]), f1(r["pct_low_mean"]),
             " / ".join(f1(r[f"pct_high_{k}"]) for k in CO), f'{float(r["tcga_cliff"]):+.2f} / {float(r["val_cliff"]):+.2f}',
             "是" if r["consistent_adj"] == "TRUE" else "否", clean(r["targets"])[:60], clean(r["moa"])[:70], clean(r["phase"])] for r in sub]


HEAD = ["排名", "藥物", "high-risk 百分位（4 cohort 平均）", "low-risk 百分位", "high-risk 百分位：TCGA / Stockholm / CamCaP / DKFZ", "Cliff's δ：TCGA / validation",
        "校正 GG 後仍一致", "標的", "作用機轉", "臨床階段"]
G = [r for r in res if r["set"] == "GDSC2"]; C = [r for r in res if r["set"] == "CTRP2"]
L = [r for r in res if r["phase"] == "Launched"]
n_set = {s: sum(1 for r in summ if r["set"] == s) for s in ("GDSC2", "CTRP2")}
n_sens = {s: sum(1 for r in summ if r["set"] == s and r["consistent"] == "TRUE" and float(r["tcga_cliff"]) < 0) for s in ("GDSC2", "CTRP2")}
n_res = {s: sum(1 for r in summ if r["set"] == s and r["consistent"] == "TRUE" and float(r["tcga_cliff"]) > 0) for s in ("GDSC2", "CTRP2")}
ph = [float(r["pct_high_mean"]) for r in res]
pa = sorted(float(r["pct_high"]) for r in allp if r["cohort"] == "TCGA")
img = base64.b64encode(open(f"{R}/figures/drug/dr1_top_drugs.png", "rb").read()).decode()
launched = table(["藥物", "訓練集", "集內排名", "high-risk 百分位", "low-risk 百分位", "校正 GG 後仍一致", "作用機轉"],
                 [[f'<b>{r["display"]}</b>', r["set"], f'{r["rank_in_set"]} / {len(G) if r["set"] == "GDSC2" else len(C)}', f1(r["pct_high_mean"]), f1(r["pct_low_mean"]),
                   "是" if r["consistent_adj"] == "TRUE" else "否", clean(r["moa"])[:70]] for r in sorted(L, key=lambda r: float(r["pct_high_mean"]))])
## per-cohort analysis (dr3)
cnt = {(r["set"], r["cohort"]): r for r in rd(f"{R}/results/drug/dr3_counts.tsv")}
pr = rd(f"{R}/results/drug/dr3_per_cohort_rank.tsv")
xc = rd(f"{R}/results/drug/dr3_cross_cohort.tsv")
ok = lambda v: "●" if v == "TRUE" else "–"
cnt_tab = table(["訓練集", "藥物數"] + [f"{k}<br>high-risk 較敏感 / 較抗藥" for k in CO],
                [[s, cnt[(s, "TCGA")]["drugs"]] + [f'<b>{cnt[(s, k)]["high_more_sensitive"]}</b> / {cnt[(s, k)]["high_more_resistant"]}' for k in CO] for s in ("GDSC2", "CTRP2")])


def xrows(sub):
    return [[f'<b>{r["display"]}</b>', r["set"], r["n_pass"]] + [f'{ok(r["pass_" + k])} {f1(r["pct_high_" + k])}' for k in CO] + [clean(r["moa"])[:60], clean(r["phase"])] for r in sub]


XH = ["藥物", "訓練集", "顯著 cohort 數"] + [f"{k}：顯著／high-risk 百分位" for k in CO] + ["作用機轉", "臨床階段"]
x3 = [r for r in xc if int(r["n_pass"]) >= 3]; x2 = [r for r in xc if int(r["n_pass"]) == 2]
x2.sort(key=lambda r: (r["set"], -int(r["n_pass_val"]), sum(float(r["pct_high_" + k]) for k in CO)))
x3.sort(key=lambda r: (r["set"], sum(float(r["pct_high_" + k]) for k in CO)))
PH = ["排名", "藥物", "high-risk 百分位", "low-risk 百分位", "Cliff's δ", "FDR", "標的", "作用機轉", "臨床階段"]


def prow(sub):
    return [[r["rank"], f'<b>{r["display"]}</b>', f1(r["pct_high"]), f1(r["pct_low"]), f'{float(r["cliff"]):+.2f}', f'{float(r["fdr"]):.1e}' if float(r["fdr"]) < 0.001 else f'{float(r["fdr"]):.3f}',
             clean(r["targets"])[:50], clean(r["moa"])[:60], clean(r["phase"])] for r in sub]


def cohort_block(k):
    out = f"<h3>{k}</h3>"
    for s in ("GDSC2", "CTRP2"):
        sub = [r for r in pr if r["cohort"] == k and r["set"] == s]
        out += f"<h4>{s}：{len(sub)} 個藥物通過</h4>"
        if not sub:
            out += "<p>沒有藥物通過。</p>"; continue
        out += table(PH, prow(sub[:20]))
        if len(sub) > 20:
            out += f"<details><summary>顯示其餘 {len(sub) - 20} 個</summary>{table(PH, prow(sub[20:]))}</details>"
    return out


import sys
sys.path.insert(0, f"{R}/scripts")
import dr6_core_section
CORE = dr6_core_section.build(title="2. 主要結果：在 3 個以上 cohort 都顯示 high-risk 較敏感的藥物")


def hm(st):
    return f'<figure><img src="data:image/png;base64,{base64.b64encode(open(f"{R}/figures/drug/dr4_heatmap_{st}.png", "rb").read()).decode()}" alt="Heatmap {st}"></figure>'


html = f"""<!doctype html>
<html lang="zh-Hant"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>High-Risk Drug Ranking</title>{CSS}</head><body><main>
<h1>High-risk 病人的候選藥物排序（oncoPredict）</h1>
<p class="sub">Non-major risk PRAD · 2026-11-17 · 定版 5 基因 signature 分組（各 cohort 中位數）· 每個 cohort（TCGA、Stockholm、CamCaP、DKFZ）分開分析</p>
<div class="kpis">
{"".join(f'<div class="kpi"><b>{cnt[("GDSC2", k)]["high_more_sensitive"]} / {cnt[("CTRP2", k)]["high_more_sensitive"]}</b><span>{k}：high-risk 顯著較敏感的藥物（GDSC2 / CTRP2）</span></div>' for k in CO)}
</div>

<h2>1. 方法</h2>
<ul>
<li><b>預測值：</b>沿用 Aim 2 已完成的 oncoPredict 1.2 預測（<code>scripts/tm8_oncopredict.R</code>），未重新計算；每個 cohort 各自與細胞株做 ComBat 對齊後預測。訓練資料：GDSC2（805 株、198 藥，IC50 µM）與 CTRP2（829 株、545 藥，AUC）；設定同 oncoPredict vignette（ridge regression、batchCorrect = eb、power transform 後轉回原尺度）。數值越高 = 越抗藥。</li>
<li><b>分組：</b>定版 5 基因 signature，各 cohort 以中位數分 high-risk 與 low-risk。</li>
<li><b>每個 cohort 分開分析（第 2–5 節）：</b>
<br>步驟 1：該 cohort 內 high-risk vs low-risk 的 Wilcoxon 檢定（未校正 GG，使用者指定），BH FDR 在 cohort × 訓練集內計算，FDR &lt; 0.05 且 high-risk 預測較敏感（Cliff's δ &lt; 0）。
<br>步驟 2：該 cohort high-risk 腫瘤預測值的中位數，放到該藥在訓練細胞株<b>實測</b>反應的分布中，計算百分位（有多少百分比的細胞株更敏感）。百分位越低越好，不同藥物之間可比較（使用者指定）。</li>
<li><b>主要結果（第 2 節）：</b>至少 3 個 cohort 顯著且都是 high-risk 較敏感、沒有 cohort 反向顯著的藥物，依 4 個 cohort 的 signed Stouffer p 排序（使用者指定）。</li>
<li><b>跨 cohort 概覽（第 4 節）：</b>只列出每個藥物在哪些 cohort 通過步驟 1，不計算合併統計量。</li>
<li><b>前一版（第 6 節）：</b>步驟 1 用 TCGA 加上 3 個 validation cohort 的 signed Stouffer 合併檢定（各 cohort 先分開檢定，再合併 p 值）；步驟 2 用 4 個 cohort 百分位的平均。保留供參考。</li>
<li><b>藥物註解：</b>標的、作用機轉、臨床階段取自 oncoPredict DataFiles 內的 GLDS Harmonized_Compound_Data_v1.0。原始檔的作用機轉文字缺少 “inhibitor” 等字（例如 “of BCL2”），此處照原文呈現。</li>
<li>程式：<code>scripts/dr3_per_cohort_rank.R</code>（各 cohort）、<code>scripts/dr4_heatmap.R</code>（熱圖）、<code>scripts/dr5_core_drugs.R</code>、<code>scripts/dr6_core_section.py</code>（主要結果）、<code>scripts/dr1_drug_rank.R</code>（百分位與前一版排序）、<code>scripts/dr2_build_report.py</code>（本報告）；結果 <code>results/drug/</code>。</li>
</ul>

{CORE}
<h2>3. 各 cohort 通過步驟 1 的藥物數</h2>
{cnt_tab}
<p>四個 cohort 差異很大：TCGA 與 DKFZ 有很多藥物顯著，Stockholm 幾乎沒有（GDSC2 0 個、CTRP2 2 個），CamCaP 介於中間。<b>沒有任何藥物在 4 個 cohort 都通過。</b></p>

<h2>4. 跨 cohort 概覽</h2>
<h3>熱圖：在 2 個以上 cohort 顯著的藥物</h3>
<p>顏色 = Cliff's δ（high-risk vs low-risk 的預測 IC50／AUC）：紅色 = high-risk 預測較敏感，藍色 = low-risk 較敏感，顏色越深差異越大；* = 該 cohort FDR &lt; 0.05（Wilcoxon，cohort 內 BH）。只放在 2 個以上 cohort 顯著（任一方向）的藥物，依 4 個 cohort 平均 δ 排列；† = 已上市藥物。Stockholm 幾乎沒有顯著格子，照實呈現。（<code>scripts/dr4_heatmap.R</code>）</p>
{hm("GDSC2")}
<details><summary>CTRP2 熱圖（212 個藥物，圖很長，點開顯示）</summary>{hm("CTRP2")}</details>
<h3>在 3 個 cohort 通過（{len(x3)} 個）</h3>
{table(XH, xrows(x3))}
<p>● = 該 cohort 通過步驟 1；數字為該 cohort 的 high-risk 百分位。表內依訓練集，再依 4 個 cohort 百分位總和排列（只是呈現順序）。</p>
<details><summary>在 2 個 cohort 通過（{len(x2)} 個）</summary>{table(XH, xrows(x2))}</details>

<h2>5. 各 cohort 的排序</h2>
<p>每個 cohort、每個訓練集各自排序（先通過步驟 1，再依 high-risk 百分位由低到高）。列出前 20 名，其餘可展開。</p>
{"".join(cohort_block(k) for k in CO)}

<h2>6. 前一版：TCGA + validation 合併檢定的排序</h2>
<div class="kpis">
<div class="kpi"><b>{n_sens["GDSC2"]} / {n_set["GDSC2"]}</b><span>GDSC2：通過（high-risk 較敏感）</span></div>
<div class="kpi"><b>{n_sens["CTRP2"]} / {n_set["CTRP2"]}</b><span>CTRP2：通過（high-risk 較敏感）</span></div>
</div>
<figure><img src="data:image/png;base64,{img}" alt="Top drugs"></figure>
<h3>GDSC2（{len(G)} 個）</h3>
{table(HEAD, rows(G))}
<h3>CTRP2（{len(C)} 個）</h3>
{table(HEAD, rows(C[:40]))}
<details><summary>顯示其餘 {len(C) - 40} 個</summary>{table(HEAD, rows(C[40:]))}</details>
<h3>已上市藥物</h3>
{launched}

<h2>7. 判讀與限制</h2>
<ul>
<li><b>cohort 間一致性低：</b>沒有藥物在 4 個 cohort 都顯著；Stockholm 幾乎沒有顯著藥物（與 Aim 2 差異表現分析中 Stockholm 只有 2 個基因顯著一致）。在 3 個 cohort 通過的已上市藥物只有 docetaxel、paclitaxel、vincristine、mitomycin-C，都是增殖／微管或 DNA 損傷類。</li>
<li><b>TCGA 的結果不一定能推廣：</b>例如 olaparib、talazoparib、axitinib 在 GDSC2 只在 TCGA 通過（olaparib、axitinib 在 CTRP2 則只在 DKFZ 通過，兩個訓練集不一致）。TCGA 的樣本數最多（385），檢定力也最高。</li>
<li><b>百分位的差距很小：</b>oncoPredict 先用 ComBat 把腫瘤表現量對齊到細胞株，再用 ridge regression 預測，預測值會往細胞株中間值收縮，腫瘤預測中位數多半落在細胞株分布中間（通過步驟 1 的藥物 high-risk 百分位為 29–72）。排序只代表相對順序，不代表臨床上的敏感度差距；預測力弱的藥物會靠近 50 而排後。</li>
<li><b>主題仍是增殖：</b>入選藥物以 DNA 複製／細胞週期／微管為主，可能反映 high-risk 腫瘤增殖較快，而不是 high-risk 特有的弱點。</li>
<li>CTRP2 排名前面的有不少是篩選用化合物（BRD-K…、ML…、CIL…），沒有臨床開發。</li>
<li>這些都是由細胞株模型推估的預測值，沒有病人用藥資料驗證；細胞株以非攝護腺癌為主；病人資料是原發腫瘤，而這些藥物若用在臨床，多半是轉移性疾病。</li>
</ul>
</main></body></html>"""
open(OUT, "w").write(html)
print(OUT, len(html))
```

### `scripts/dr3_per_cohort_rank.R`

*41 lines.*


```r
#!/usr/bin/env Rscript
# Drug ranking, every cohort analysed on its own (user request 2026-11-17: validation cohorts must be analysed individually, not combined).
# Per cohort (TCGA, Stockholm, CamCaP, DKFZ) and training set (GDSC2, CTRP2), same two steps as dr1:
#   step 1: high- vs low-risk Wilcoxon (tm9 per-cohort results; no GG adjustment, as chosen for dr1), BH FDR within cohort x set,
#     FDR < 0.05 and high-risk predicted more sensitive (Cliff's delta < 0);
#   step 2: rank by the percentile of that cohort's high-risk median prediction among the training cell lines' measured responses (dr1).
# Cross-cohort overview: per drug, the cohorts in which it passes step 1 (no combined statistic).
# Output: results/drug/dr3_per_cohort_rank.tsv, dr3_cross_cohort.tsv, dr3_counts.tsv.
suppressPackageStartupMessages({ library(data.table) })
R <- "/mnt/raid5/martinliu/PRAD"; OUT <- file.path(R, "results/drug"); CO <- c("TCGA", "Stockholm", "CamCaP", "DKFZ")
x <- fread(file.path(R, "results/tme/tm9_drug_per_cohort.tsv"))[, drug := as.character(drug)]
x[, fdr := p.adjust(p, "BH"), by = .(set, cohort)]
pc <- fread(file.path(OUT, "dr1_percentiles_all.tsv"))
x <- merge(x, pc[, .(set, cohort, drug, n_cells, pct_high, pct_low)], by = c("set", "cohort", "drug"))
## annotation as in dr1 (display name, targets, MOA, phase): take from dr1 where the drug passed there, else rebuild from the GLDS table
suppressPackageStartupMessages(library(readxl))
an <- as.data.table(read_excel(file.path(R, "data/raw/oncopredict/DataFiles/DataFiles/GLDS/CTRPv2/Harmonized_Compound_Data_v1.0.xlsx")))[Dataset %in% c("CTRPv2", "GDSC2_v8.2")]
nm <- function(v) gsub("[^a-z0-9]", "", tolower(v))
an[, `:=`(set = fifelse(Dataset == "CTRPv2", "CTRP2", "GDSC2"), key = sub("^x", "", nm(Compound_Name_in_Dataset)))]
an <- an[!duplicated(an[, .(set, key)])]
x[, key := sub("^x", "", nm(sub("_[0-9]+$", "", drug)))]
mi <- match(paste(x$set, x$key), paste(an$set, an$key))
x[, `:=`(compound = an$Harmonized_Compound_Name[mi], targets = gsub(":\\|:", "; ", an$Compound_Molecular_Targets[mi]),
         moa = gsub(":\\|:", "; ", an$Compound_MOA[mi]), phase = an$Compound_Clinical_Phase[mi])]
x[, display := fifelse(is.na(compound) | grepl("^[0-9]+$", compound), sub("_[0-9]+$", "", drug), compound)]
x[, pass := fdr < 0.05 & cliff < 0]
cnt <- x[, .(drugs = .N, high_more_sensitive = sum(pass), high_more_resistant = sum(fdr < 0.05 & cliff > 0)), by = .(set, cohort)]
fwrite(cnt, file.path(OUT, "dr3_counts.tsv"), sep = "\t")
rk <- x[pass == TRUE][order(set, cohort, pct_high)][, rank := seq_len(.N), by = .(set, cohort)]
fwrite(rk[, .(set, cohort, rank, drug, display, pct_high, pct_low, cliff, p, fdr, med_high, med_low, n, targets, moa, phase)], file.path(OUT, "dr3_per_cohort_rank.tsv"), sep = "\t")
## cross-cohort overview (descriptive)
w <- dcast(x, set + drug + display + moa + phase ~ cohort, value.var = c("pass", "pct_high", "cliff"))
w[, n_pass := rowSums(.SD), .SDcols = paste0("pass_", CO)]
w[, n_pass_val := rowSums(.SD), .SDcols = paste0("pass_", CO[-1])]
w[, cohorts_pass := apply(.SD, 1, function(r) paste(CO[as.logical(r)], collapse = "+")), .SDcols = paste0("pass_", CO)]
w <- w[n_pass > 0]; setorder(w, set, -n_pass, -n_pass_val)
fwrite(w, file.path(OUT, "dr3_cross_cohort.tsv"), sep = "\t")
options(width = 220); print(dcast(cnt, set ~ cohort, value.var = "high_more_sensitive")); print(w[, .N, by = .(set, n_pass)][order(set, -n_pass)])
print(w[n_pass >= 3, .(set, display, cohorts_pass, T = round(pct_high_TCGA, 1), S = round(pct_high_Stockholm, 1), C = round(pct_high_CamCaP, 1), D = round(pct_high_DKFZ, 1), phase)])
for (k in CO) for (s in c("GDSC2", "CTRP2")) { cat("\n", k, s, "\n"); print(rk[cohort == k & set == s][1:min(.N, 10), .(rank, display, pct = round(pct_high, 1), low = round(pct_low, 1), cliff = round(cliff, 2), fdr = signif(fdr, 2), phase)]) }
```

### `scripts/dr4_heatmap.R`

*47 lines.*


```r
#!/usr/bin/env Rscript
# Heatmap of predicted drug-response differences, high- vs low-risk, every cohort on its own (user request 2026-11-17).
# Rows = drugs significant (Wilcoxon BH FDR < 0.05 within cohort x training set, either direction; tm9 per-cohort tests, no GG adjustment)
# in >= 2 of the 4 cohorts; columns = TCGA, Stockholm, CamCaP, DKFZ. Colour = Cliff's delta (high vs low predicted IC50 / AUC):
# red = high-risk predicted more sensitive (delta < 0), blue = low-risk more sensitive; "*" = FDR < 0.05 in that cohort.
# Rows ordered by the mean delta over the 4 cohorts. One heatmap per training set (GDSC2, CTRP2).
# Output: figures/drug/dr4_heatmap_<set>.png, results/drug/dr4_heatmap_drugs.tsv.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(readxl) })
R <- "/mnt/raid5/martinliu/PRAD"; CO <- c("TCGA", "Stockholm", "CamCaP", "DKFZ")
x <- fread(file.path(R, "results/tme/tm9_drug_per_cohort.tsv"))[, drug := as.character(drug)]
x[, fdr := p.adjust(p, "BH"), by = .(set, cohort)]
## display names (GLDS harmonized annotation, as dr3)
an <- as.data.table(read_excel(file.path(R, "data/raw/oncopredict/DataFiles/DataFiles/GLDS/CTRPv2/Harmonized_Compound_Data_v1.0.xlsx")))[Dataset %in% c("CTRPv2", "GDSC2_v8.2")]
nm <- function(v) gsub("[^a-z0-9]", "", tolower(v))
an[, `:=`(set = fifelse(Dataset == "CTRPv2", "CTRP2", "GDSC2"), key = sub("^x", "", nm(Compound_Name_in_Dataset)))]; an <- an[!duplicated(an[, .(set, key)])]
x[, key := sub("^x", "", nm(sub("_[0-9]+$", "", drug)))]
mi <- match(paste(x$set, x$key), paste(an$set, an$key))
x[, `:=`(compound = an$Harmonized_Compound_Name[mi], phase = an$Compound_Clinical_Phase[mi])]
x[, display := fifelse(is.na(compound) | grepl("^[0-9]+$", compound), sub("_[0-9]+$", "", drug), compound)]
x[, display := fifelse(!is.na(phase) & phase == "Launched", paste0(display, " †"), display)]
sel <- x[, .(n_sig = sum(fdr < 0.05), mean_cliff = mean(cliff)), by = .(set, drug)][n_sig >= 2]
d <- merge(x, sel, by = c("set", "drug"))
u <- unique(d[, .(set, drug, display)])[, display := make.unique(display), by = set]  # same compound listed twice in a set
d <- merge(d[, -"display"], u, by = c("set", "drug"))
fwrite(dcast(d, set + drug + display + n_sig + mean_cliff ~ cohort, value.var = c("cliff", "fdr"))[order(set, mean_cliff)],
       file.path(R, "results/drug/dr4_heatmap_drugs.tsv"), sep = "\t")
lim <- max(abs(d$cliff))
for (s in c("GDSC2", "CTRP2")) {
    e <- d[set == s]; lv <- unique(e[order(-mean_cliff), display])
    e[, `:=`(display = factor(display, lv), cohort = factor(cohort, CO), star = fifelse(fdr < 0.05, "*", ""))]
    nr <- length(lv)
    p <- ggplot(e, aes(cohort, display, fill = cliff)) + geom_tile(colour = "white", linewidth = 0.4) +
        geom_text(aes(label = star), size = 4.2, vjust = 0.75) +
        scale_fill_gradient2(low = "#b2182b", mid = "white", high = "#2166ac", midpoint = 0, limits = c(-lim, lim),
                             name = "Cliff's δ\n(high vs low risk)\n\nred: high-risk\nmore sensitive\nblue: low-risk\nmore sensitive") +
        scale_x_discrete(position = "top") +
        labs(x = NULL, y = NULL, title = sprintf("%s: drugs significant in ≥ 2 cohorts (n = %d)", s, nr),
             caption = sprintf("* FDR < 0.05 (Wilcoxon, BH within cohort); † launched drug. oncoPredict %s; rows by mean δ.",
                               if (s == "GDSC2") "IC50" else "AUC")) +
        theme_minimal(10) + theme(panel.grid = element_blank(), axis.text.x = element_text(face = "bold", size = 10),
                                  axis.text.y = element_text(size = if (nr > 80) 6.5 else 8.5), plot.title = element_text(face = "bold"), plot.caption = element_text(hjust = 0, size = 7.5), plot.caption.position = "plot",
                                  plot.title.position = "plot")
    ggsave(file.path(R, sprintf("figures/drug/dr4_heatmap_%s.png", s)), p, width = 6.2, height = max(4, 1.6 + nr * if (nr > 80) 0.115 else 0.19), dpi = 180, limitsize = FALSE)
}
print(sel[, .N, by = .(set, n_sig)][order(set, -n_sig)])
print(d[, .(sig = sum(fdr < 0.05), red = sum(fdr < 0.05 & cliff < 0), blue = sum(fdr < 0.05 & cliff > 0)), by = .(set, cohort)])
```

### `scripts/dr5_core_drugs.R`

*52 lines.*


```r
#!/usr/bin/env Rscript
# Main drug result (user request 2026-11-17): drugs that pass in at least three cohorts, all in the same direction with high-risk predicted MORE
# sensitive (per-cohort Wilcoxon BH FDR < 0.05 and Cliff's delta < 0; tm9 tests, no GG adjustment; dr3 rule), ranked by the signed Stouffer
# p-value over all four cohorts (TCGA, Stockholm, CamCaP, DKFZ; weights sqrt(n), as tm9) - smallest first. Heatmap of Cliff's delta
# (red = high-risk more sensitive) with "*" for FDR < 0.05 per cohort, rows in ranking order.
# Also reported: Stouffer p over the three validation cohorts only (tm9 val_p) and the high-risk cell-line percentile per cohort (dr1).
# Output: results/drug/dr5_core_drugs.tsv, figures/drug/dr5_core_heatmap.png.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(readxl) })
R <- "/mnt/raid5/martinliu/PRAD"; CO <- c("TCGA", "Stockholm", "CamCaP", "DKFZ")
x <- fread(file.path(R, "results/tme/tm9_drug_per_cohort.tsv"))[, drug := as.character(drug)]
x[, fdr := p.adjust(p, "BH"), by = .(set, cohort)]
sel <- x[, .(n_pass = sum(fdr < 0.05 & cliff < 0), n_opp = sum(fdr < 0.05 & cliff > 0)), by = .(set, drug)][n_pass >= 3 & n_opp == 0]
stouffer <- function(p, s, n) { z <- qnorm(p / 2, lower.tail = FALSE) * sign(s); Z <- sum(sqrt(n) * z) / sqrt(sum(n)); c(Z, 2 * pnorm(-abs(Z))) }
st <- x[sel, on = .(set, drug)][, { a <- stouffer(p, cliff, n); .(stouffer_Z = a[1], stouffer_p = a[2],
        cohorts_pass = paste(cohort[fdr < 0.05 & cliff < 0], collapse = "+")) }, by = .(set, drug)]
sm <- fread(file.path(R, "results/tme/tm9_drug_summary.tsv"))[, .(set, drug = as.character(drug), val_stouffer_p = val_p, consistent, consistent_adj)]
pc <- dcast(fread(file.path(R, "results/drug/dr1_percentiles_all.tsv"))[, drug := as.character(drug)], set + drug ~ cohort, value.var = "pct_high")
setnames(pc, CO, paste0("pct_high_", CO))
res <- Reduce(function(a, b) merge(a, b, by = c("set", "drug"), all.x = TRUE), list(st, sm, pc))
## annotation (as dr3 / dr4)
an <- as.data.table(read_excel(file.path(R, "data/raw/oncopredict/DataFiles/DataFiles/GLDS/CTRPv2/Harmonized_Compound_Data_v1.0.xlsx")))[Dataset %in% c("CTRPv2", "GDSC2_v8.2")]
nm <- function(v) gsub("[^a-z0-9]", "", tolower(v))
an[, `:=`(set = fifelse(Dataset == "CTRPv2", "CTRP2", "GDSC2"), key = sub("^x", "", nm(Compound_Name_in_Dataset)))]; an <- an[!duplicated(an[, .(set, key)])]
mi <- match(paste(res$set, sub("^x", "", nm(sub("_[0-9]+$", "", res$drug)))), paste(an$set, an$key))
res[, `:=`(compound = an$Harmonized_Compound_Name[mi], targets = gsub(":\\|:", "; ", an$Compound_Molecular_Targets[mi]),
           moa = gsub(":\\|:", "; ", an$Compound_MOA[mi]), phase = an$Compound_Clinical_Phase[mi])]
res[, display := fifelse(is.na(compound) | grepl("^[0-9]+$", compound), sub("_[0-9]+$", "", drug), compound)]
setorder(res, stouffer_p); res[, rank := seq_len(.N)]
fwrite(res, file.path(R, "results/drug/dr5_core_drugs.tsv"), sep = "\t")
## heatmap
h <- merge(x, res[, .(set, drug, rank, display, phase, stouffer_p)], by = c("set", "drug"))
h[, lab := sprintf("%d. %s%s (%s)", rank, display, fifelse(!is.na(phase) & phase == "Launched", " †", ""), set)]
h[, `:=`(lab = factor(lab, unique(h[order(-rank), lab])), cohort = factor(cohort, CO), star = fifelse(fdr < 0.05, "*", ""))]
pl <- unique(h[, .(lab, ptxt = formatC(stouffer_p, format = "e", digits = 1))])
lim <- max(abs(x[sel, on = .(set, drug)]$cliff))
p <- ggplot(h, aes(cohort, lab, fill = cliff)) + geom_tile(colour = "white", linewidth = 0.6) + geom_text(aes(label = star), size = 5, vjust = 0.75) +
    geom_text(data = pl, aes(x = 4.62, y = lab, label = ptxt), inherit.aes = FALSE, hjust = 0, size = 3.2) +
    annotate("text", x = 4.62, y = nrow(pl) + 0.85, label = "Stouffer p", hjust = 0, size = 3.3, fontface = "bold") +
    scale_fill_gradient2(low = "#b2182b", mid = "white", high = "#2166ac", midpoint = 0, limits = c(-lim, lim),
                         name = "Cliff's δ\n(high vs low risk)\n\nred: high-risk\nmore sensitive\nblue: low-risk\nmore sensitive") +
    scale_x_discrete(position = "top", expand = expansion(add = c(0.5, 1.4))) + coord_cartesian(clip = "off") +
    labs(x = NULL, y = NULL, title = "Drugs with high-risk predicted more sensitive in ≥ 3 cohorts",
         caption = paste0("* FDR < 0.05 (Wilcoxon, BH within cohort). No cohort significant in the opposite direction. † launched drug.\n",
                          "Ranked by signed Stouffer p over the 4 cohorts (weights √n). oncoPredict: GDSC2 IC50, CTRP2 AUC.")) +
    theme_minimal(10.5) + theme(panel.grid = element_blank(), axis.text.x = element_text(face = "bold", size = 10.5), axis.text.y = element_text(size = 9.5),
                                plot.title = element_text(face = "bold"), plot.title.position = "plot", plot.caption = element_text(hjust = 0, size = 8),
                                plot.caption.position = "plot")
ggsave(file.path(R, "figures/drug/dr5_core_heatmap.png"), p, width = 8.4, height = 1.9 + 0.33 * nrow(pl), dpi = 190)
options(width = 220)
print(res[, .(rank, display, set, cohorts_pass, stouffer_p = signif(stouffer_p, 2), val_p = signif(val_stouffer_p, 2), adj = consistent_adj,
              T = round(pct_high_TCGA, 1), S = round(pct_high_Stockholm, 1), C = round(pct_high_CamCaP, 1), D = round(pct_high_DKFZ, 1), phase, moa = substr(moa, 1, 40))])
```

### `scripts/dr6_core_section.py`

*52 lines.*


```python
#!/usr/bin/env python3
"""Main drug result block (dr5): drugs with high-risk predicted more sensitive in >= 3 cohorts (same direction, no cohort significant the
other way), ranked by the signed Stouffer p over the 4 cohorts; heatmap + ranking table. build(h, h3, sid, title) returns HTML; used by
the drug report (dr2) and by report v7 (ml15, V7=1)."""
import base64, csv

R = "/mnt/raid5/martinliu/PRAD"
CO = ["TCGA", "Stockholm", "CamCaP", "DKFZ"]
ROWS = list(csv.DictReader(open(f"{R}/results/drug/dr5_core_drugs.tsv"), delimiter="\t"))
clean = lambda x: "" if x in ("", "NA") else x.replace(":|:", "; ").strip()
pe = lambda x: f"{float(x):.1e}"
f1 = lambda x: "" if x in ("", "NA") else f"{float(x):.1f}"


# routine prostate-cancer use (added for report v7, 2026-11-17): drugs of the list named in the NCCN Guidelines for Patients,
# Advanced-Stage Prostate Cancer 2026 (based on NCCN Prostate v5.2026; local copy data/raw/nccn/prostate-advanced-patient.pdf)
PRAD = {"Docetaxel": "NCCN：mHSPC（ADT + docetaxel ± ARPI，triplet 為 preferred）；mCRPC（ADT + docetaxel）"}


def table(prad=False):
    head = ["排名", "藥物", "訓練集", "通過的 cohort", "Stouffer p（4 cohorts）", "Stouffer p（3 validation）", "校正 GG 後仍一致",
            "high-risk 百分位：TCGA / Stockholm / CamCaP / DKFZ", "標的", "作用機轉", "臨床階段"] + (["PRAD 常規治療"] if prad else [])
    h = "".join(f"<th>{c}</th>" for c in head)
    b = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in [r["rank"], f'<b>{r["display"]}</b>', r["set"], r["cohorts_pass"].replace("+", " + "),
                pe(r["stouffer_p"]), pe(r["val_stouffer_p"]), "是" if r["consistent_adj"] == "TRUE" else "否",
                " / ".join(f1(r[f"pct_high_{k}"]) for k in CO), clean(r["targets"])[:50], clean(r["moa"])[:60], clean(r["phase"])] + ([PRAD.get(r["display"], "否")] if prad else [])) + "</tr>" for r in ROWS)
    return f'<div class="tw"><table><tr>{h}</tr>{b}</table></div>'


def build(h="h2", h3="h3", sid="core", title="主要結果：在 3 個以上 cohort 都顯示 high-risk 較敏感的藥物", prad=False):
    img = base64.b64encode(open(f"{R}/figures/drug/dr5_core_heatmap.png", "rb").read()).decode()
    launched = [r["display"] for r in ROWS if r["phase"] == "Launched"]
    return f"""<{h} id="{sid}">{title}</{h}>
<p><b>篩選：</b>每個 cohort（TCGA、Stockholm、CamCaP、DKFZ）各自比較 high-risk 與 low-risk 的 oncoPredict 預測藥物反應（GDSC2 IC50、CTRP2 AUC；Wilcoxon，cohort 內 BH FDR，未校正 GG）。入選條件：至少 3 個 cohort FDR &lt; 0.05 且都是 high-risk 預測較敏感（Cliff's δ &lt; 0），且沒有任何 cohort 在相反方向顯著。<b>排序：</b>4 個 cohort 的 signed Stouffer 合併 p 值（權重 √n），越小排越前面。</p>
<p>共 {len(ROWS)} 個藥物（GDSC2 {sum(r["set"] == "GDSC2" for r in ROWS)}、CTRP2 {sum(r["set"] == "CTRP2" for r in ROWS)}）。除 necrostatin-1（TCGA + Stockholm + DKFZ）外都是 TCGA + CamCaP + DKFZ；Stockholm 除 necrostatin-1 外都不顯著，但方向都相同（偏紅）。沒有藥物在 4 個 cohort 都顯著。已上市藥物：{"、".join(launched)}。</p>
<figure><img src="data:image/png;base64,{img}" alt="Core drug heatmap"></figure>
<{h3}>排序表</{h3}>
{table(prad)}
<p>「Stouffer p（3 validation）」只合併 Stockholm、CamCaP、DKFZ。「high-risk 百分位」= high-risk 組預測中位數在該藥訓練細胞株實測反應中的百分位（越低越敏感；因 ComBat 對齊與 ridge 收縮，多落在 35–52）。程式 <code>scripts/dr5_core_drugs.R</code>，結果 <code>results/drug/dr5_core_drugs.tsv</code>。</p>
<p><b>判讀：</b>入選藥物集中在微管（vincristine、paclitaxel、docetaxel）、紡錘體／細胞週期（SB-743921 為 KSP 抑制劑、BI 2536 與 rigosertib 為 PLK1 相關、dinaciclib 為 CDK 抑制劑）與 DNA 損傷（mitomycin-C），與 high-risk 腫瘤增殖較快一致，可能反映增殖程度而非 high-risk 特有的弱點。都是細胞株模型的預測值，未經病人用藥資料驗證。</p>
""" + (PRAD_NOTE if prad else "")


PRAD_NOTE = """<h3>其中已用於攝護腺癌常規治療的藥物</h3>
<p>對照 NCCN Guidelines for Patients: Advanced-Stage Prostate Cancer 2026（依據 NCCN Prostate v5.2026；本地存檔 <code>data/raw/nccn/prostate-advanced-patient.pdf</code>，化療列表 p. 31、各化療說明 p. 32、mHSPC Guide 7 p. 51、mCRPC Guide 9 p. 54；PDF 上印的頁碼），15 個藥物中<b>只有 docetaxel</b> 是攝護腺癌的常規治療：</p>
<ul>
<li><b>Docetaxel（排名 15）：</b>轉移性荷爾蒙敏感攝護腺癌（mHSPC）以 ADT + docetaxel + abiraterone 或 darolutamide 的 triplet 為 preferred 選項；去勢抗性（mCRPC）為 ADT + docetaxel。在本分析中 TCGA、CamCaP、DKFZ 顯著（Stouffer p 4.8e-7），但校正 grade group 後不再一致，是 15 個藥物中唯一校正後不一致者。</li>
<li>同屬 taxane 的 paclitaxel（排名 5）與 vincristine（微管抑制劑，排名 4）、mitomycin-C（排名 12）雖為已上市藥物，但不在攝護腺癌指引中；指引中的其他化療為 cabazitaxel（docetaxel 之後）、carboplatin／cisplatin、mitoxantrone（緩解症狀），這些都不在 15 個藥物中。其餘 11 個為臨床試驗中、臨床前或篩選用的化合物。</li>
<li>意義：這份由 high-risk 分組推得的名單，與攝護腺癌常規化療 docetaxel 的方向一致（high-risk 預測較敏感），但這是原發腫瘤的預測值；docetaxel 在指引中用於轉移性疾病，是否能用於局部 high-risk 病人需要臨床試驗回答。</li>
</ul>
"""
```
