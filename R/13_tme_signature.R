#!/usr/bin/env Rscript
# Step 13. Is the signature score only a read-out of the tumour microenvironment? Signature, GPS and CCP (continuous), each cohort on its own:
#   (1) Spearman rho with ESTIMATE tumour purity, immune score and stromal score (4 cohorts) and ABSOLUTE purity (TCGA only, DNA-based;
#       PanCanAtlas mastercalls, "called", primary tumour);
#   (2) variance of the score explained by purity + immune + stromal score together (R^2 of a linear model, ESTIMATE measures);
#   (3) Spearman rho with every TME feature of steps 11-12 (TIMER, CIBERSORT, quanTIseq, MCP-counter, EPIC, xCell, ESTIMATE, TIDE; quanTIseq /
#       EPIC on the RNA-seq cohorts only);
#   (4) Cox (60-month truncation): risk group alone and adjusted, one at a time, for ESTIMATE purity, immune score, stromal score (continuous);
#       TCGA also ABSOLUTE purity.
# Output: results/tables/tme_global_rho.tsv, tme_r2.tsv, tme_allfeatures_rho.tsv, tme_cox.tsv; results/figures/tme_rho.png.
source("R/00_setup.R")
suppressPackageStartupMessages({ library(survival); library(ggplot2) })
SC <- c("Signature", "GPS", "CCP")
g <- fread(file.path(PROC, "scores.tsv"))
for (s in SC) g[, paste0(s, "_hi") := as.integer(get(s) > median(get(s))), by = cohort]
dc <- fread(file.path(TAB, "tme_deconvolution_long.tsv"))[tpm_method_on_array == FALSE][, feature := paste0(method, ": ", cell_type)]
td <- melt(fread(file.path(TAB, "tme_tide.tsv"))[, -c("No benefits", "Responder", "CTL.flag")], id.vars = c("cohort", "sample"), variable.name = "cell_type")
td[, `:=`(feature = paste0("tide: ", cell_type), value = as.numeric(value))]
feat <- rbind(dc[, .(cohort, sample, feature, value)], td[, .(cohort, sample, feature, value)])
GL <- c(`estimate: tumor purity` = "ESTIMATE purity", `estimate: immune score` = "ESTIMATE immune", `estimate: stroma score` = "ESTIMATE stromal")
ab <- fread(file.path(RAW, "tcga", "pancanatlas", "TCGA_mastercalls.abs_tables_JSedit.fixed.txt"))[`call status` == "called" & grepl("-01$", array)]
ab <- ab[, .(cohort = "TCGA", sample = substr(array, 1, 12), feature = "ABSOLUTE purity", value = purity)][!duplicated(sample)]
glob <- rbind(feat[feature %in% names(GL)][, feature := GL[feature]], ab)
sp <- function(x, y) { ok <- !is.na(x) & !is.na(y); r <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman")); c(r$estimate, r$p.value, sum(ok)) }
gr <- rbindlist(lapply(CO, function(k) rbindlist(lapply(unique(glob[cohort == k, feature]), function(m) { v <- glob[cohort == k & feature == m]
    d <- merge(g[cohort == k], v[, .(sample, value)], by = "sample")
    rbindlist(lapply(SC, function(s) { a <- sp(d[[s]], d$value); data.table(cohort = k, measure = m, score = s, n = a[3], rho = a[1], p = a[2]) })) }))))
fwrite(gr, file.path(TAB, "tme_global_rho.tsv"), sep = "\t")
w <- dcast(glob[feature %in% GL], cohort + sample ~ feature, value.var = "value"); setnames(w, GL, c("purity", "immune", "stromal"))
r2 <- rbindlist(lapply(CO, function(k) { d <- merge(g[cohort == k], w[cohort == k, -"cohort"], by = "sample")
    rbindlist(lapply(SC, function(s) data.table(cohort = k, score = s, n = nrow(d), R2 = summary(lm(as.formula(paste(s, "~ purity + immune + stromal")), d))$r.squared))) }))
fwrite(r2, file.path(TAB, "tme_r2.tsv"), sep = "\t")
af <- rbindlist(lapply(CO, function(k) { d0 <- g[cohort == k]
    rbindlist(lapply(unique(feat[cohort == k, feature]), function(f) { v <- feat[cohort == k & feature == f]; d <- merge(d0, v[, .(sample, value)], by = "sample")
        if (sd(d$value, na.rm = TRUE) == 0) return(NULL)
        rbindlist(lapply(SC, function(s) { a <- sp(d[[s]], d$value); data.table(cohort = k, feature = f, score = s, rho = a[1], p = a[2]) })) })) }))
fwrite(af, file.path(TAB, "tme_allfeatures_rho.tsv"), sep = "\t")
cx <- copy(g); truncate_fu(cx)
cx <- merge(cx, w[, .(cohort, sample, purity, immune, stromal)], by = c("cohort", "sample"), all.x = TRUE)
cx <- merge(cx, ab[, .(cohort, sample, absolute = value)], by = c("cohort", "sample"), all.x = TRUE)
adj <- c(none = "", purity = "purity", immune = "immune", stromal = "stromal", absolute = "absolute")
cox <- rbindlist(lapply(CO, function(k) rbindlist(lapply(SC, function(s) rbindlist(lapply(names(adj), function(a) {
    if (a == "absolute" && k != "TCGA") return(NULL)
    d <- cx[cohort == k]; if (a != "none") d <- d[!is.na(get(adj[[a]]))]
    x <- paste0(s, "_hi"); m <- summary(coxph(as.formula(paste("Surv(time, event) ~", x, if (a != "none") paste("+", adj[[a]]))), d))$coefficients
    data.table(cohort = k, score = s, adjust = a, n = nrow(d), events = sum(d$event), HR = exp(m[x, 1]), lo = exp(m[x, 1] - 1.96 * m[x, 3]),
               hi = exp(m[x, 1] + 1.96 * m[x, 3]), p = m[x, 5]) }))))))
fwrite(cox, file.path(TAB, "tme_cox.tsv"), sep = "\t")
gr[, `:=`(score = factor(LAB[score], rev(LAB)), cohort = factor(cohort, CO),
          measure = factor(sub("ABSOLUTE purity", "ABSOLUTE\npurity", measure), c("ABSOLUTE\npurity", "ESTIMATE purity", "ESTIMATE immune", "ESTIMATE stromal")))]
p1 <- ggplot(gr, aes(cohort, score, fill = rho)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f%s", rho, ifelse(p < 0.05, "*", ""))), size = 2.8) +
    scale_fill_gradient2(low = "#2b6cb0", mid = "white", high = "#c0392b", limits = c(-1, 1), name = "Spearman rho") +
    facet_grid(. ~ measure, scales = "free_x", space = "free_x") + labs(x = NULL, y = NULL, caption = "* p < 0.05") + theme_minimal(base_size = 9.5) +
    theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 30, hjust = 1), strip.text = element_text(face = "bold"))
ggsave(file.path(FIG, "tme_rho.png"), p1, width = 10, height = 2.9, dpi = 150, bg = "white")
options(width = 220); print(dcast(r2, score ~ cohort, value.var = "R2"), digits = 2); print(cox[, .(cohort, score, adjust, n, HR = round(HR, 2), p = signif(p, 2))])
