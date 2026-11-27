#!/usr/bin/env Rscript
# Step 16. Predicted drug response, high- vs low-risk (signature > cohort median), every cohort on its own (non-major tumours of TCGA,
# Stockholm, CamCaP, DKFZ), oncoPredict predictions of step 15 (GDSC2 IC50, CTRP2 AUC; higher = more resistant).
#   Per cohort and drug: Cliff's delta (negative = high-risk predicted more sensitive), Wilcoxon p, BH FDR within cohort and training set,
#   Grade-Group-adjusted rank-regression p.
#   Validation summary (reported next to the core list): signed Stouffer over Stockholm, CamCaP, DKFZ (weights sqrt(n)); TCGA and
#   validation FDR within each training set.
#   Cell-line percentile: per cohort, the median prediction of the high-risk tumours placed in the distribution of the measured responses of
#   the training cell lines (lines with expression and response); % of cell lines with a lower (more sensitive) response.
#   Core drugs: high-risk predicted more sensitive with FDR < 0.05 in at least three cohorts and no cohort significant in the opposite
#   direction; ranked by the signed Stouffer p over the four cohorts (weights sqrt(n)). Annotation: GLDS Harmonized_Compound_Data_v1.0.
# Output: results/tables/drug_per_cohort.tsv, drug_validation_summary.tsv, drug_cellline_percentiles.tsv, drug_core.tsv;
#   results/figures/drug_core_heatmap.png.
source("R/00_setup.R")
suppressPackageStartupMessages({ library(ggplot2); library(readxl) })
OD <- file.path(PROC, "oncopredict"); TR <- file.path(RAW, "oncopredict", "DataFiles", "DataFiles", "Training Data")
g <- fread(file.path(PROC, "scores.tsv")); g[, high := as.integer(Signature > median(Signature)), by = cohort]
D <- readRDS(file.path(PROC, "analysis_data.rds"))$D
g <- merge(g, rbindlist(lapply(CO, function(k) D[[k]]$clin[, .(cohort = k, sample, gg)])), by = c("cohort", "sample"))
f <- rbindlist(lapply(list.files(OD, "^[A-Za-z]+_(GDSC2|CTRP2)\\.tsv$", full.names = TRUE), function(p) { b <- strsplit(sub("\\.tsv$", "", basename(p)), "_")[[1]]
    melt(fread(p), id.vars = "sample", variable.name = "drug", value.name = "value")[, `:=`(cohort = b[1], set = b[2])] }))
f[, sample := as.character(sample)]; f <- merge(f, g[, .(cohort, sample, high, gg)], by = c("cohort", "sample"))
cliff <- function(x, y) { r <- rank(c(x, y)); n1 <- length(x); n2 <- length(y); 2 * ((sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)) - 1 }
per <- f[, { x <- value[high == 1]; y <- value[high == 0]
    if (sum(!is.na(value)) < 20 || sd(value, na.rm = TRUE) == 0) NULL else {
    rk <- rank(value); gg5 <- factor(pmin(gg, 5)); ok <- !is.na(gg5); ap <- summary(lm(rk[ok] ~ high[ok] + gg5[ok]))$coefficients[2, ]
    .(n = .N, med_high = median(x), med_low = median(y), cliff = cliff(x, y), p = wilcox.test(x, y)$p.value, adj_t = ap[[3]], adj_p = ap[[4]]) } },
    by = .(set, cohort, drug)]
per[, drug := as.character(drug)][, fdr := p.adjust(p, "BH"), by = .(set, cohort)]
fwrite(per, file.path(TAB, "drug_per_cohort.tsv"), sep = "\t")
stouffer <- function(p, s, n) { z <- qnorm(p / 2, lower.tail = FALSE) * sign(s); Z <- sum(sqrt(n) * z) / sqrt(sum(n)); c(Z, 2 * pnorm(-abs(Z))) }
tc <- per[cohort == "TCGA", .(set, drug, tcga_cliff = cliff, tcga_p = p, tcga_adj_t = adj_t, tcga_adj_p = adj_p)]
va <- per[cohort != "TCGA", { a <- stouffer(p, cliff, n); b <- stouffer(adj_p, adj_t, n)
    .(val_k = .N, val_cliff = sum(n * cliff) / sum(n), val_p = a[2], val_adj_Z = b[1], val_adj_p = b[2], val_n_same_sign = sum(sign(cliff) == sign(sum(n * cliff)))) }, by = .(set, drug)]
sm <- merge(tc, va[val_k == 3], by = c("set", "drug"))
sm[, `:=`(tcga_fdr = p.adjust(tcga_p, "BH"), tcga_adj_fdr = p.adjust(tcga_adj_p, "BH"), val_fdr = p.adjust(val_p, "BH"), val_adj_fdr = p.adjust(val_adj_p, "BH")), by = set]
sm[, consistent := tcga_fdr < 0.05 & val_fdr < 0.05 & sign(tcga_cliff) == sign(val_cliff)]
sm[, consistent_adj := tcga_adj_fdr < 0.05 & val_adj_fdr < 0.05 & sign(tcga_adj_t) == sign(val_adj_Z)]
fwrite(sm, file.path(TAB, "drug_validation_summary.tsv"), sep = "\t")
## cell-line percentiles
cell <- list(GDSC2 = { e <- colnames(readRDS(file.path(TR, "GDSC2_Expr (RMA Normalized and Log Transformed).rds"))); r <- exp(as.matrix(readRDS(file.path(TR, "GDSC2_Res.rds")))); r[intersect(rownames(r), e), ] },
             CTRP2 = { e <- colnames(readRDS(file.path(TR, "CTRP2_Expr (TPM, not log transformed).rds"))); r <- as.matrix(readRDS(file.path(TR, "CTRP2_Res.rds"))); r[intersect(rownames(r), e), ] })
pct <- function(v, ref) { ref <- ref[!is.na(ref)]; 100 * mean(ref < v) }
pc <- rbindlist(lapply(names(cell), function(s) rbindlist(lapply(CO, function(k) {
    x <- melt(fread(file.path(OD, sprintf("%s_%s.tsv", k, s))), id.vars = "sample", variable.name = "drug", value.name = "pred")
    x <- merge(x[, sample := as.character(sample)], g[cohort == k, .(sample, high)], by = "sample")
    x[, .(set = s, cohort = k, n_cells = sum(!is.na(cell[[s]][, as.character(drug[1])])), med_high = median(pred[high == 1]), med_low = median(pred[high == 0]),
          pct_high = pct(median(pred[high == 1]), cell[[s]][, as.character(drug[1])]), pct_low = pct(median(pred[high == 0]), cell[[s]][, as.character(drug[1])])), by = drug] }))))
pc[, drug := as.character(drug)]; fwrite(pc, file.path(TAB, "drug_cellline_percentiles.tsv"), sep = "\t")
## core drugs
sel <- per[, .(n_pass = sum(fdr < 0.05 & cliff < 0), n_opp = sum(fdr < 0.05 & cliff > 0)), by = .(set, drug)][n_pass >= 3 & n_opp == 0]
st <- per[sel, on = .(set, drug)][, { a <- stouffer(p, cliff, n); .(stouffer_Z = a[1], stouffer_p = a[2], cohorts_pass = paste(cohort[fdr < 0.05 & cliff < 0], collapse = "+")) }, by = .(set, drug)]
pw <- dcast(pc, set + drug ~ cohort, value.var = "pct_high"); setnames(pw, CO, paste0("pct_high_", CO))
res <- Reduce(function(a, b) merge(a, b, by = c("set", "drug"), all.x = TRUE),
              list(st, sm[, .(set, drug = as.character(drug), val_stouffer_p = val_p, consistent, consistent_adj)], pw))
an <- as.data.table(read_excel(file.path(RAW, "oncopredict", "DataFiles", "DataFiles", "GLDS", "CTRPv2", "Harmonized_Compound_Data_v1.0.xlsx")))[Dataset %in% c("CTRPv2", "GDSC2_v8.2")]
nm <- function(v) gsub("[^a-z0-9]", "", tolower(v))
an[, `:=`(set = fifelse(Dataset == "CTRPv2", "CTRP2", "GDSC2"), key = sub("^x", "", nm(Compound_Name_in_Dataset)))]; an <- an[!duplicated(an[, .(set, key)])]
mi <- match(paste(res$set, sub("^x", "", nm(sub("_[0-9]+$", "", res$drug)))), paste(an$set, an$key))
res[, `:=`(compound = an$Harmonized_Compound_Name[mi], targets = gsub(":\\|:", "; ", an$Compound_Molecular_Targets[mi]),
           moa = gsub(":\\|:", "; ", an$Compound_MOA[mi]), phase = an$Compound_Clinical_Phase[mi])]
res[, display := fifelse(is.na(compound) | grepl("^[0-9]+$", compound), sub("_[0-9]+$", "", drug), compound)]
setorder(res, stouffer_p); res[, rank := seq_len(.N)]
fwrite(res, file.path(TAB, "drug_core.tsv"), sep = "\t")
h <- merge(per, res[, .(set, drug, rank, display, phase, stouffer_p)], by = c("set", "drug"))
h[, lab := sprintf("%d. %s%s (%s)", rank, display, fifelse(!is.na(phase) & phase == "Launched", " †", ""), set)]
h[, `:=`(lab = factor(lab, unique(h[order(-rank), lab])), cohort = factor(cohort, CO), star = fifelse(fdr < 0.05, "*", ""))]
pl <- unique(h[, .(lab, ptxt = formatC(stouffer_p, format = "e", digits = 1))]); lim <- max(abs(per[sel, on = .(set, drug)]$cliff))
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
                                plot.title = element_text(face = "bold"), plot.title.position = "plot", plot.caption = element_text(hjust = 0, size = 8), plot.caption.position = "plot")
ggsave(file.path(FIG, "drug_core_heatmap.png"), p, width = 8.4, height = 1.9 + 0.33 * nrow(pl), dpi = 190, bg = "white")
options(width = 220); print(res[, .(rank, display, set, cohorts_pass, stouffer_p = signif(stouffer_p, 2), phase)])
