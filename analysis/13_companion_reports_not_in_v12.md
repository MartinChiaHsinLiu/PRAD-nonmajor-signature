# 13. Companion reports on the same patients, not cited by number in v12

These scripts answer closely related questions about the same non-major-risk patients and the same locked 5-gene signature, but
their output lives in **separate companion HTML reports**, not in `report_signature_training_validation_v12.html` itself. They
are included here (full source) for completeness and because a paper's Discussion may want to reference them, but they should
**not** be read as part of v12's own result set.

## Aim 1 — tumour-microenvironment digital cytometry (`report_TME_digital_cytometry.html`)

- `tm3_compare.R`: high- vs low-risk comparison of every one of the 112 TME features from `tm1`/`tm2` (Cliff's delta, Wilcoxon,
  GG-adjusted rank regression, BH FDR, Stouffer-combined validation p). This is the "Aim 1" feature set that v12 S7.1(3)
  re-correlates with the three scores, but the Aim-1 high/low comparison table itself is a separate deliverable.
- `tm11_tme_figures.R`, `tm12_build_tme_report.py`: figures and report builder for the above.

## Aim 2 — mechanistic drug-target screen (`report_Aim2_drug_response.html`)

- `tm4_de.R`: high- vs low-risk differential expression (limma), feeding both the CMap query and the target screen below.
- `tm5_markers.R`: treatment-marker genes/scores (PSMA/FOLH1, AR-output, taxane-resistance, immunotherapy markers) by risk group.
- `tm6_cmap.R`: LINCS/CMap connectivity (`signatureSearch`, GSE92742 level-5 reference) for the high-risk DE signature.
- `tm7_dgidb.py` / `tm7_targets.R`: DGIdb drug-gene interactions and DepMap 24Q4 CRISPR dependency for genes up in high-risk
  tumours, to nominate druggable targets (distinct from the oncoPredict-based ranking of file 08, which is the one v12 S9 uses).
- `tm10_integrate.R`: integrates the three evidence lines (oncoPredict, CMap, DGIdb/DepMap target) into one candidate list.
- `tm13_drug_figures.R`, `tm14_build_drug_report.py`: figures and report builder for Aim 2.

## CCLE / DepMap cell-line side branch (`branch_CCLE/*.html`)

A separate exploratory branch (user request, 2026-11-17) asking whether the locked signature score, measured in **CCLE/DepMap
24Q4** prostate cell lines, predicts their *measured* (not predicted) response to the drug candidates of file 08, and whether
those cell lines are themselves "non-major" by the same genomic rule as the patients:

- `cl1_ccle_prostate_score.R`: signature score in the DepMap 24Q4 prostate adenocarcinoma lines.
- `cl2_build_page.py`: report page for `cl1`.
- `cl3_celline_drug_check.R`: measured GDSC2/CTRP2 response of high- vs low-score lines to the file-08 candidate drugs.
- `cl4_build_drug_page.py`: report page for `cl3`.
- `cl5_celline_actionability.R`: applies the same NCCN non-major rule (`ac1`'s logic) to the cell lines' DepMap multi-omics.
- `cl6_build_status_page.py` / `cl6_build_status_page_v1.py`: report pages for `cl5` (two versions).
- `cl7_build_discussion.py`: a discussion report revisiting the cell-line validation logic.
- `cl8_status_evidence.R`: the detailed evidence tables (variants checked, data availability) behind the `cl5` calls.


---

## Source code

### `scripts/tm3_compare.R`

*47 lines.*


```r
#!/usr/bin/env Rscript
# Aim 1: high- vs low-risk comparison of every digital-cytometry feature (tm1 immunedeconv: TIMER, CIBERSORT, quanTIseq, MCP-counter,
# EPIC, xCell, ESTIMATE; tm2 TIDE) in the non-major tumours. Groups = frozen signature split (ml12 scores, high = score > cohort median).
# Per cohort and feature: median in high and low, Cliff's delta (P(high > low) - P(high < low)), two-sided Wilcoxon p, and a
# Grade-Group-adjusted p from rank regression (rank(feature) ~ group + GG). Features that are constant in a cohort are skipped.
# Validation (Stockholm, CamCaP, DKFZ): signed Stouffer combination of the per-cohort p values (weights sqrt(n)), n-weighted mean Cliff's
# delta; quanTIseq and EPIC (TPM-designed) are not used in the two array cohorts, so their validation rests on DKFZ.
# BH FDR over all features, separately for TCGA and validation, unadjusted and adjusted.
# Consistent = TCGA FDR < 0.05 and validation FDR < 0.05 with the same direction (reported for unadjusted and GG-adjusted).
suppressPackageStartupMessages({ library(data.table) })
R <- "/mnt/raid5/martinliu/PRAD"; OUT <- file.path(R, "results/tme")
g <- fread(file.path(R, "results/ml/ml12_scores_all.tsv"))[cohort %in% c("TCGA", "Stockholm", "CamCaP", "DKFZ")]
g[, high := as.integer(Signature > median(Signature)), by = cohort]
D <- readRDS(file.path(R, "data/proc/ml/ml0_data.rds"))$D
cl <- rbindlist(lapply(unique(g$cohort), function(k) D[[k]]$clin[, .(cohort = k, sample, gg)])); g <- merge(g, cl, by = c("cohort", "sample"))
dc <- fread(file.path(OUT, "tm1_deconv_long.tsv"))[tpm_method_on_array == FALSE]
dc[, feature := paste0(method, ": ", cell_type)]
td <- melt(fread(file.path(OUT, "tm2_tide.tsv"))[, -c("No benefits", "Responder", "CTL.flag")], id.vars = c("cohort", "sample"),
           variable.name = "cell_type", value.name = "value")[, `:=`(method = "tide", feature = paste0("tide: ", cell_type))]
f <- rbind(dc[, .(cohort, sample, method, feature, value)], td[, .(cohort, sample, method, feature, value = as.numeric(value))])
f <- merge(f, g[, .(cohort, sample, high, gg)], by = c("cohort", "sample"))
cliff <- function(x, y) { r <- rank(c(x, y)); n1 <- length(x); n2 <- length(y); 2 * ((sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)) - 1 }
per <- f[, { x <- value[high == 1]; y <- value[high == 0]
    if (sd(value, na.rm = TRUE) == 0 || sum(!is.na(value)) < 20) NULL else {
        rk <- rank(value); gg5 <- factor(pmin(gg, 5)); ok <- !is.na(gg5)
        ap <- summary(lm(rk[ok] ~ high[ok] + gg5[ok]))$coefficients[2, ]
        .(n = .N, med_high = median(x), med_low = median(y), cliff = cliff(x, y), p = wilcox.test(x, y)$p.value,
          adj_t = ap[[3]], adj_p = ap[[4]]) } }, by = .(cohort, method, feature)]
fwrite(per, file.path(OUT, "tm3_per_cohort.tsv"), sep = "\t")
stouffer <- function(p, s, n) { z <- qnorm(p / 2, lower.tail = FALSE) * sign(s); Z <- sum(sqrt(n) * z) / sqrt(sum(n)); c(Z, 2 * pnorm(-abs(Z))) }
tc <- per[cohort == "TCGA", .(method, feature, tcga_cliff = cliff, tcga_p = p, tcga_adj_t = adj_t, tcga_adj_p = adj_p)]
va <- per[cohort != "TCGA", { a <- stouffer(p, cliff, n); b <- stouffer(adj_p, adj_t, n)
    .(val_k = .N, val_cohorts = paste(cohort, collapse = ","), val_cliff = sum(n * cliff) / sum(n), val_Z = a[1], val_p = a[2],
      val_adj_Z = b[1], val_adj_p = b[2], val_n_same_sign = sum(sign(cliff) == sign(sum(n * cliff)))) }, by = .(method, feature)]
res <- merge(tc, va, by = c("method", "feature"), all = TRUE)
res[, `:=`(tcga_fdr = p.adjust(tcga_p, "BH"), tcga_adj_fdr = p.adjust(tcga_adj_p, "BH"), val_fdr = p.adjust(val_p, "BH"), val_adj_fdr = p.adjust(val_adj_p, "BH"))]
res[, consistent := tcga_fdr < 0.05 & val_fdr < 0.05 & sign(tcga_cliff) == sign(val_cliff)]
res[, consistent_adj := tcga_adj_fdr < 0.05 & val_adj_fdr < 0.05 & sign(tcga_adj_t) == sign(val_adj_Z)]
setorder(res, -consistent, -consistent_adj, tcga_p)
fwrite(res, file.path(OUT, "tm3_summary.tsv"), sep = "\t")
options(width = 250)
cat(sprintf("features: %d; consistent (unadjusted): %d; consistent after GG adjustment: %d\n", nrow(res), sum(res$consistent, na.rm = TRUE),
            sum(res$consistent_adj, na.rm = TRUE)))
print(res[consistent == TRUE | consistent_adj == TRUE, .(feature, tcga_cliff = round(tcga_cliff, 2), tcga_fdr = signif(tcga_fdr, 2),
    val_cliff = round(val_cliff, 2), val_fdr = signif(val_fdr, 2), k = val_k, same = val_n_same_sign, adj_tcga = signif(tcga_adj_fdr, 2),
    adj_val = signif(val_adj_fdr, 2), consistent, consistent_adj)])
```

### `scripts/tm11_tme_figures.R`

*46 lines.*


```r
#!/usr/bin/env Rscript
# Figures for the Aim 1 (TME, digital cytometry) report, from tm3 outputs and the feature values (tm1, tm2):
#   tm11_heatmap.png   Cliff's delta (high vs low) of all 112 features per cohort and pooled validation, grouped by method; dot = p < 0.05
#                      in that cohort (validation column: Stouffer p), ring = consistent (TCGA FDR and validation FDR < 0.05, same sign).
#   tm11_boxplots.png  distributions of the consistent features by group in each cohort.
#   tm11_cd8.png       CD8+ T-cell estimates of every method that reports them (cross-method agreement).
# Output: figures/tme/.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
R <- "/mnt/raid5/martinliu/PRAD"; TM <- file.path(R, "results/tme"); FG <- file.path(R, "figures/tme"); dir.create(FG, showWarnings = FALSE, recursive = TRUE)
per <- fread(file.path(TM, "tm3_per_cohort.tsv")); res <- fread(file.path(TM, "tm3_summary.tsv"))
ML <- c(timer = "TIMER", cibersort = "CIBERSORT", quantiseq = "quanTIseq", mcp_counter = "MCP-counter", epic = "EPIC", xcell = "xCell", estimate = "ESTIMATE", tide = "TIDE")
CO <- c("TCGA", "Stockholm", "CamCaP", "DKFZ", "Validation")
h <- rbind(per[, .(method, feature, cohort, cliff, p)], res[, .(method, feature, cohort = "Validation", cliff = val_cliff, p = val_p)])
h <- merge(h, res[, .(method, feature, consistent, consistent_adj)], by = c("method", "feature"))
h[, `:=`(cell = sub("^[^:]+: ", "", feature), M = factor(ML[method], ML), cohort = factor(cohort, CO))]
h[, cell := factor(cell, rev(unique(cell[order(M, cell)])))]
lim <- max(abs(h$cliff), na.rm = TRUE)
p1 <- ggplot(h, aes(cohort, cell, fill = cliff)) + geom_tile(colour = "white") +
    geom_point(data = h[p < 0.05], size = 1.1, colour = "black") +
    geom_point(data = h[consistent == TRUE & cohort %in% c("TCGA", "Validation")], shape = 21, size = 3.2, stroke = 0.7, colour = "black", fill = NA) +
    scale_fill_gradient2(low = "#2b6cb0", mid = "white", high = "#c0392b", limits = c(-lim, lim), name = "Cliff's delta\n(high vs low)") +
    facet_grid(M ~ ., scales = "free_y", space = "free_y") + labs(x = NULL, y = NULL) + theme_minimal(base_size = 9) +
    theme(strip.text.y = element_text(angle = 0, face = "bold"), panel.grid = element_blank(), axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(FG, "tm11_heatmap.png"), p1, width = 7.2, height = 17, dpi = 150)
## feature values
g <- fread(file.path(R, "results/ml/ml12_scores_all.tsv"))[cohort %in% CO]; g[, high := Signature > median(Signature), by = cohort]
dc <- fread(file.path(TM, "tm1_deconv_long.tsv"))[tpm_method_on_array == FALSE][, feature := paste0(method, ": ", cell_type)]
td <- melt(fread(file.path(TM, "tm2_tide.tsv"))[, -c("No benefits", "Responder", "CTL.flag")], id.vars = c("cohort", "sample"), variable.name = "cell_type")[, feature := paste0("tide: ", cell_type)]
v <- rbind(dc[, .(cohort, sample, feature, value)], td[, .(cohort, sample, feature, value = as.numeric(value))])
v <- merge(v, g[, .(cohort, sample, group = factor(ifelse(high, "High-risk", "Low-risk"), c("Low-risk", "High-risk")))], by = c("cohort", "sample"))
v[, cohort := factor(cohort, CO[1:4])]
cf <- res[consistent == TRUE | consistent_adj == TRUE][order(-abs(tcga_cliff)), feature]
b <- v[feature %in% cf][, feature := factor(feature, cf)]
p2 <- ggplot(b, aes(cohort, value, fill = group)) + geom_boxplot(outlier.size = 0.4, linewidth = 0.3, position = position_dodge(0.8), width = 0.7) +
    facet_wrap(~ feature, scales = "free_y", ncol = 3) + scale_fill_manual(values = c(`Low-risk` = "#8fb8d6", `High-risk` = "#d98b7e"), name = NULL) +
    labs(x = NULL, y = "Estimate") + theme_bw(base_size = 9) + theme(legend.position = "top", axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(FG, "tm11_boxplots.png"), p2, width = 9, height = 2.4 * ceiling(length(cf) / 3) + 0.6, dpi = 150)
c8 <- h[grepl("CD8", cell) & cohort != "Validation"]
c8[, lab := paste0(M, ": ", cell)]
p3 <- ggplot(c8, aes(cliff, lab, colour = cohort)) + geom_vline(xintercept = 0, colour = "grey60") +
    geom_point(aes(shape = p < 0.05), size = 2.6, position = position_dodge(0.6)) + scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), name = "p < 0.05") +
    scale_colour_manual(values = c(TCGA = "#1f2328", Stockholm = "#2f6f8f", CamCaP = "#8e5ea2", DKFZ = "#c27c0e"), name = NULL) +
    labs(x = "Cliff's delta (high vs low)", y = NULL) + theme_bw(base_size = 10)
ggsave(file.path(FG, "tm11_cd8.png"), p3, width = 8, height = 3.6, dpi = 150)
cat("figures written; consistent features plotted:", length(cf), "\n")
```

### `scripts/tm12_build_tme_report.py`

*283 lines.*


```python
#!/usr/bin/env python3
"""Aim 1 report (2026-11-12): TME of high- vs low-risk non-major tumours by digital cytometry (tm1 immunedeconv, tm2 TIDE, tm3
comparison, tm11 figures). Self-contained HTML (figures embedded as base64): methods, how the two groups are compared, the decision
criteria, results and limitations. Output: non-major-risk-PRAD/report_TME_digital_cytometry.html."""
import base64, csv, html, re

ROOT = "/mnt/raid5/martinliu/PRAD"
TM, FG = f"{ROOT}/results/tme", f"{ROOT}/figures/tme"
OUT = f"{ROOT}/non-major-risk-PRAD/report_TME_digital_cytometry.html"
ML = {"timer": "TIMER", "cibersort": "CIBERSORT", "quantiseq": "quanTIseq", "mcp_counter": "MCP-counter", "epic": "EPIC",
      "xcell": "xCell", "estimate": "ESTIMATE", "tide": "TIDE"}


def rd(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def p(x):
    if x in ("", "NA"):
        return "–"
    x = float(x)
    if x < 1e-3:
        m, e = f"{x:.1e}".split("e")
        return f"{m}×10<sup>{int(e)}</sup>"
    return f"{x:.3f}" if x < 0.1 else f"{x:.2f}"


def d(x):
    return "–" if x in ("", "NA") else f"{float(x):+.2f}"


def img(name, alt):
    with open(f"{FG}/{name}", "rb") as f:
        b = base64.b64encode(f.read()).decode()
    return f'<figure><img src="data:image/png;base64,{b}" alt="{alt}"></figure>'


def table(head, rows, num_from=1):
    h = "".join(f'<th{" class=n" if i >= num_from else ""}>{c}</th>' for i, c in enumerate(head))
    b = "".join("<tr>" + "".join(f'<td{" class=n" if i >= num_from else ""}>{c}</td>' for i, c in enumerate(r)) + "</tr>" for r in rows)
    return f'<div class="tw"><table><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table></div>'


S = rd(f"{TM}/tm3_summary.tsv")
F = {r["feature"]: r for r in S}
yes = lambda r, k: r[k] == "TRUE"
cons = [r for r in S if yes(r, "consistent") or yes(r, "consistent_adj")]
cons.sort(key=lambda r: (not (yes(r, "consistent") and yes(r, "consistent_adj")), not yes(r, "consistent"), -abs(float(r["tcga_cliff"]))))
n_feat, n_c, n_ca = len(S), sum(yes(r, "consistent") for r in S), sum(yes(r, "consistent_adj") for r in S)
n_both = sum(yes(r, "consistent") and yes(r, "consistent_adj") for r in S)
n_tc = sum(r["tcga_fdr"] not in ("", "NA") and float(r["tcga_fdr"]) < 0.05 for r in S)
n_va = sum(r["val_fdr"] not in ("", "NA") and float(r["val_fdr"]) < 0.05 for r in S)


def lab(feat):
    m, c = feat.split(": ", 1)
    return f"{ML[m]}：{html.escape(c)}"


# cross-method support: other methods' estimate of the same cell type (TCGA Cliff's delta; * = TCGA FDR < 0.05)
CANON = {"CD8": r"CD8\+?$|T cell CD8\+$|^CD8$", "CD4": r"T cell CD4\+$|T cell CD4\+ \(non-regulatory\)",
         "Neutrophil": r"^Neutrophil$", "CAF": r"Cancer associated fibroblast|^CAF$", "MDSC": r"MDSC",
         "B": r"memory|Class-switched", "M2": r"Macrophage M2|TAM M2", "Treg": r"regulatory", "Macrophage": r"^Macrophage$|Macrophage/Monocyte",
         "NK": r"^NK cell$|T cell NK", "MSI": r"MSI"}


def canon(cell):
    for k, rx in CANON.items():
        if re.search(rx, cell):
            return k
    return None


def support(feat):
    m0, c0 = feat.split(": ", 1)
    k = canon(c0)
    out = []
    for r in S:
        m, c = r["feature"].split(": ", 1)
        if r["feature"] == feat or m == m0 or canon(c) != k or (k == "CD8" and ("naive" in c or "memory" in c)):
            continue
        if k == "B" and "B" not in c:
            continue
        star = "*" if r["tcga_fdr"] not in ("", "NA") and float(r["tcga_fdr"]) < 0.05 else ""
        out.append(f"{ML[m]}（{html.escape(c)}）{d(r['tcga_cliff'])}{star}")
    return "；".join(out) if out else "（無其他方法估計此細胞）"


rows_c = []
for r in cons:
    tier = "兩者皆符合" if yes(r, "consistent") and yes(r, "consistent_adj") else ("只符合未校正" if yes(r, "consistent") else "只符合校正 GG 後")
    rows_c.append([lab(r["feature"]), "↑" if float(r["tcga_cliff"]) > 0 else "↓", f'{d(r["tcga_cliff"])}（{p(r["tcga_fdr"])}）',
                   f'{d(r["val_cliff"])}（{p(r["val_fdr"])}）', f'{r["val_n_same_sign"]}/{r["val_k"]}', p(r["tcga_adj_fdr"]), p(r["val_adj_fdr"]), tier])
rows_s = [[lab(r["feature"]), support(r["feature"])] for r in cons]
glob = ["estimate: immune score", "estimate: stroma score", "estimate: estimate score", "estimate: tumor purity", "tide: TIDE", "tide: Dysfunction", "tide: Exclusion"]
rows_g = [[lab(f), d(F[f]["tcga_cliff"]), p(F[f]["tcga_fdr"]), d(F[f]["val_cliff"]), p(F[f]["val_fdr"]), p(F[f]["tcga_adj_fdr"]), p(F[f]["val_adj_fdr"])] for f in glob]
allrows = {}
for r in S:
    m = r["feature"].split(": ")[0]
    flag = "★" if yes(r, "consistent") and yes(r, "consistent_adj") else ("☆" if yes(r, "consistent") or yes(r, "consistent_adj") else "")
    allrows.setdefault(m, []).append([html.escape(r["feature"].split(": ", 1)[1]) + (f' <span class="tag">{flag}</span>' if flag else ""),
        d(r["tcga_cliff"]), p(r["tcga_fdr"]), d(r["val_cliff"]), p(r["val_fdr"]), f'{r["val_n_same_sign"]}/{r["val_k"]}' if r["val_k"] else "–",
        p(r["tcga_adj_fdr"]), p(r["val_adj_fdr"])])
full = "".join(f'<details><summary><b>{ML[m]}</b>（{len(v)} 個特徵）</summary>' + table(
    ["特徵", "TCGA δ", "TCGA FDR", "Valid. δ", "Valid. FDR", "同向", "校正 GG：TCGA FDR", "校正 GG：Valid. FDR"], sorted(v, key=lambda x: x[0])) + "</details>"
    for m, v in allrows.items() for _ in [0] if m in ML)

methods = table(["工具", "原理", "輸出與可比較性", "設定（本研究）", "使用的 cohort"], [
    ["TIMER<br>(immunedeconv 2.1.4)", "以癌別專屬參考圖譜，用 constrained least squares 估計 6 種免疫細胞", "相對豐度分數；同一細胞類型可跨樣本比較，不同細胞類型之間不可比較",
     "indication = prad（攝護腺癌專屬模式）", "4 個"],
    ["CIBERSORT<br>(v1.02 + LM22)", "以 22 種白血球的特徵矩陣（LM22），用 ν-support vector regression 去卷積", "relative 模式：各細胞佔『免疫浸潤』的比例，總和為 1；可比較同一樣本內細胞類型",
     "使用者提供的 CIBERSORT.R v1.02；無 permutation；晶片做 quantile normalisation（RNA-seq 不做）；v1.02 沒有 absolute 模式，因此未跑 absolute", "4 個"],
    ["quanTIseq<br>(quantiseqr 1.20.0)", "以 RNA-seq 專用特徵矩陣做 constrained least squares，含『未定義細胞』（多為腫瘤細胞）", "各細胞佔『全部細胞』的絕對比例；可跨樣本、跨細胞類型比較",
     "tumor = TRUE（排除腫瘤高表現的基因）", "只用 TCGA、DKFZ（為 TPM 設計，不用於晶片）"],
    ["MCP-counter<br>(1.2.0)", "以每種細胞專屬的標記基因表現量平均", "豐度分數；同一細胞類型可跨樣本比較", "預設", "4 個"],
    ["EPIC<br>(1.1.7)", "以 TPM 參考圖譜做 constrained least squares，含『未定義細胞』", "各細胞佔全部細胞的絕對比例",
     "tumor = TRUE（使用腫瘤用參考圖譜）", "只用 TCGA、DKFZ（為 TPM 設計）"],
    ["xCell<br>(1.1.0)", "64 種細胞的 ssGSEA 富集分數，再做 spillover 校正", "富集分數；同一細胞類型可跨樣本比較；另有 immune、stroma、microenvironment score",
     "預設（immunedeconv 輸出 39 個項目）", "4 個"],
    ["ESTIMATE", "免疫與基質基因集的 ssGSEA 分數，推估腫瘤純度", "immune score、stromal score、ESTIMATE score、tumor purity", "預設", "4 個"],
    ["TIDE<br>(tidepy 1.3.9)", "T 細胞功能障礙（Dysfunction）與排斥（Exclusion）的表現模式，以及多個相關基因 signature",
     "TIDE、Dysfunction、Exclusion、MDSC、CAF、TAM M2、CTL、IFNG、MSI score、CD274、CD8 等分數", "cancer = Other；輸入為各 cohort 內每個基因減去平均（TIDE 規定的標準化）；ignore_norm = TRUE", "4 個"],
], num_from=99)

cohorts = table(["Cohort", "角色", "平台", "表現量尺度", "病人數", "High / Low"], [
    ["TCGA-PRAD", "Discovery", "RNA-seq（GDC STAR）", "TPM", "385", "192 / 193"],
    ["Stockholm", "Validation", "Illumina HT-12 晶片", "發布的表現值（線性尺度 2<sup>x</sup>）", "78", "39 / 39"],
    ["CamCaP", "Validation", "Illumina HT-12 晶片", "發布的表現值（線性尺度 2<sup>x</sup>）", "90", "45 / 45"],
    ["DKFZ", "Validation", "RNA-seq", "TPM（由 RPKM 依樣本換算）", "82", "41 / 41"],
], num_from=4)

CSS = """
:root{--bg:#fbfaf7;--fg:#1f2328;--muted:#5f6670;--line:#e3e0d8;--card:#ffffff;--accent:#2f6f8f;--accent-soft:#e6f0f4;--warn:#9a5b13;--warn-soft:#fbf1e3}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){--bg:#15181c;--fg:#e6e6e3;--muted:#a0a6ad;--line:#2c3137;--card:#1c2025;--accent:#7fb7d1;--accent-soft:#1f2f38;--warn:#e0a85c;--warn-soft:#33281a}}
:root[data-theme="dark"]{--bg:#15181c;--fg:#e6e6e3;--muted:#a0a6ad;--line:#2c3137;--card:#1c2025;--accent:#7fb7d1;--accent-soft:#1f2f38;--warn:#e0a85c;--warn-soft:#33281a}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--fg);font:15px/1.65 -apple-system,"Segoe UI","Noto Sans TC","PingFang TC",sans-serif}
main{max-width:1100px;margin:0 auto;padding:32px 16px 64px}
h1{font-size:1.6rem;margin:0 0 4px}
h2{font-size:1.25rem;margin:44px 0 8px;padding-top:16px;border-top:1px solid var(--line)}
h3{font-size:1.05rem;margin:28px 0 6px}
.sub{color:var(--muted);margin:0 0 20px}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:14px 16px;margin:12px 0}
.note{background:var(--warn-soft);border-left:3px solid var(--warn);padding:10px 14px;border-radius:6px;margin:12px 0}
.kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(190px,1fr));gap:10px;margin:14px 0}
.kpi{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:12px 14px}
.kpi b{display:block;font-size:1.45rem;color:var(--accent);font-variant-numeric:tabular-nums}.kpi span{color:var(--muted);font-size:.85rem}
.tw{overflow-x:auto}
table{border-collapse:collapse;width:100%;font-size:.88rem;margin:8px 0}
th,td{border-bottom:1px solid var(--line);padding:6px 8px;text-align:left;vertical-align:top}
th{color:var(--muted);font-weight:600}td.n,th.n{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}
.tag{font-size:.72rem;padding:1px 7px;border-radius:999px;background:var(--accent-soft);color:var(--accent);margin-left:4px}
figure{margin:10px 0;background:#fff;border:1px solid var(--line);border-radius:8px;padding:4px}
figure img{width:100%;height:auto;display:block}
.narrow{max-width:640px}
details{margin:6px 0}summary{cursor:pointer;padding:4px 0}
nav ol{padding-left:20px;margin:0}ul,ol{padding-left:20px}
code{font-family:ui-monospace,Menlo,Consolas,monospace;font-size:.85em;background:var(--accent-soft);padding:1px 5px;border-radius:4px}
"""

doc = f"""<!doctype html>
<html lang="zh-Hant"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>TME Digital Cytometry Report</title><style>{CSS}</style></head>
<body><main>
<h1>腫瘤微環境（TME）報告：high-risk vs low-risk</h1>
<p class="sub">Non-major risk PRAD biomarker exploration · Aim 1 · 2026-11-12 · 以 digital cytometry 比較定版 5 基因 signature 的高、低風險兩組</p>

<div class="kpis">
<div class="kpi"><b>{n_feat}</b><span>比較的 TME 特徵（8 種工具）</span></div>
<div class="kpi"><b>{n_c} / {n_ca}</b><span>discovery 與 validation 一致的特徵（未校正 / 校正 Grade Group 後）</span></div>
<div class="kpi"><b>{n_both}</b><span>兩種條件都一致的特徵</span></div>
<div class="kpi"><b>無差異</b><span>整體免疫、基質含量與腫瘤純度（ESTIMATE），TIDE 總分</span></div>
</div>

<nav class="card"><b>目錄</b><ol>
<li><a href="#data">病人、分組與資料</a></li>
<li><a href="#tools">Digital cytometry 工具</a></li>
<li><a href="#stats">兩組的比較方法</a></li>
<li><a href="#criteria">判斷標準</a></li>
<li><a href="#results">結果</a></li>
<li><a href="#interp">判讀與限制</a></li>
<li><a href="#all">附錄：全部特徵</a></li>
</ol></nav>

<h2 id="data">1. 病人、分組與資料</h2>
<ul>
<li><b>病人：</b>只用 non-major 腫瘤（沒有 NCCN 指引可用之生物標記者），與 signature 研究相同。</li>
<li><b>分組：</b>定版的 TPM 訓練 5 基因 signature（FEN1 +0.533、RPS6KA4 +0.527、PTER −0.400、GHDC −0.377、SLC16A9 −0.314；分數 = Σ 權重 × log2 表現值），在每個 cohort 內以中位數切分：分數 &gt; 中位數為 high-risk，其餘為 low-risk。分組沿用 signature 報告（<code>results/ml/ml12_scores_all.tsv</code>），TME 分析沒有重新定義分組。</li>
<li><b>Cohort：</b>TCGA-PRAD 為 discovery；Stockholm、CamCaP、DKFZ 為 validation（與 signature 報告第二、三版相同）。</li>
</ul>
{cohorts}
<ul>
<li><b>表現量資料：</b>與 signature 研究同一套資料。去卷積工具需要線性尺度輸入，因此 RNA-seq 用 TPM（log2(TPM+1) 還原），晶片用 2<sup>發布的 log2 值</sup>，沒有做其他轉換；TIDE 則用 log2 值。</li>
<li><b>晶片基因範圍：</b>用晶片的完整基因表（約 2.1 萬個基因），不是建模時共同的 11,754 個基因，讓每種工具盡量找到它的標記基因。晶片有 3 個基因含缺值，先移除。</li>
<li><b>quanTIseq、EPIC 不用於晶片：</b>它們的參考圖譜是以 TPM 建立，晶片的數值尺度不同，因此這兩種方法的 validation 只有 DKFZ。</li>
</ul>

<h2 id="tools">2. Digital cytometry 工具</h2>
<p>除 TIDE 外，所有工具都透過 immunedeconv 2.1.4 以同一份輸入執行，每個 cohort × 工具各自一個 R 行程（quanTIseq 與 CIBERSORT 在同一行程中會 segfault）。腳本：<code>scripts/tm1_deconv.R</code>、<code>tm2_tide_prep.R</code>、<code>tm2_tide.py</code>。</p>
{methods}
<div class="note"><b>不同工具的數值不能互相比較。</b>例如 CIBERSORT relative 是『免疫細胞中的比例』，quanTIseq／EPIC 是『全部細胞中的比例』，TIMER、MCP-counter、xCell 是分數。因此本報告只比較同一工具、同一細胞類型在兩組之間的差異，再看不同工具的結論是否一致；不把不同工具的數值合併。</div>

<h2 id="stats">3. 兩組的比較方法</h2>
<p>每個 cohort、每個特徵分別計算（<code>scripts/tm3_compare.R</code>）：</p>
<ol>
<li><b>效果量：Cliff's delta（δ）</b>＝ P(high-risk 的值 &gt; low-risk 的值) − P(high-risk &lt; low-risk)，範圍 −1 到 +1；正值表示 high-risk 較高。選它是因為它不受各工具數值尺度影響，可以在不同工具、不同 cohort 之間比較效果大小。一般參考：|δ| ≈ 0.15 小、0.33 中、0.47 大。</li>
<li><b>未校正檢定：</b>Wilcoxon rank-sum（Mann-Whitney）雙尾檢定。去卷積的數值多偏態、有很多 0，因此用無母數檢定。</li>
<li><b>校正 Grade Group（GG）：</b>signature 分數與 GG 相關，為了確認差異不只是反映分級，做 rank regression：rank(特徵) ~ 分組 + GG（GG 1–5 當類別變數，GG ≥ 5 合併；GG 缺值者在此模型中排除），取分組係數的 p 值。</li>
<li><b>Validation 合併：</b>三個 validation cohort 以 signed Stouffer 合併：每個 cohort 的雙尾 p 轉成 z，乘上效果方向（δ 或 GG 校正模型的 t 值的正負號），以 √n 加權後合併為一個 Z 與 p。validation 的效果量以 n 加權平均 δ 表示，並記錄 3 個 cohort 中有幾個同向。quanTIseq、EPIC 的 validation 只有 DKFZ，即為 DKFZ 本身的結果。</li>
<li><b>多重檢定：</b>Benjamini–Hochberg FDR，對全部 {n_feat} 個特徵一起校正；TCGA 與 validation 分開校正，未校正與校正 GG 的分析也分開校正。</li>
</ol>

<h2 id="criteria">4. 判斷標準</h2>
<div class="card">
<ol>
<li><b>一致（consistent）：</b>TCGA FDR &lt; 0.05，<b>且</b> validation 合併 FDR &lt; 0.05，<b>且</b>兩者方向相同。只在單一資料集顯著的特徵不算。</li>
<li><b>校正後一致（consistent after GG）：</b>同樣條件，但用校正 GG 的 rank regression 結果。用來判斷差異是否獨立於分級。</li>
<li><b>穩健度分級（判讀時使用）：</b>
<ul>
<li>最強：未校正與校正 GG 後都一致，且 validation 有 3 個 cohort 支持（3 個都同向）。</li>
<li>次之：兩種條件都一致，但 validation 只有 DKFZ（quanTIseq、EPIC）。</li>
<li>較弱：只在其中一種條件一致。</li>
</ul></li>
<li><b>跨工具一致性：</b>對同一種細胞，看其他工具是否得到同方向的差異。若不同工具結果相反或不顯著，該細胞的結論視為「依工具而異」，不寫成確定的生物結論。</li>
</ol>
</div>

<h2 id="results">5. 結果</h2>
<p>TCGA 中 {n_tc} 個特徵 FDR &lt; 0.05；validation 合併後 {n_va} 個；兩者都顯著且同向的有 {n_c} 個（校正 GG 後 {n_ca} 個）。</p>
<h3>5.1 整體免疫、基質含量與免疫逃脫分數</h3>
{table(["特徵", "TCGA δ", "TCGA FDR", "Validation δ", "Validation FDR", "校正 GG：TCGA FDR", "校正 GG：Validation FDR"], rows_g)}
<p>ESTIMATE 的 immune score 只在 TCGA 顯著（δ +0.14，效果很小），validation 不顯著；stromal score、tumor purity 和 TIDE 的總分、Dysfunction、Exclusion 都沒有一致差異。</p>

<h3>5.2 一致的特徵</h3>
<p>δ 正值 = high-risk 較高。括號內為 FDR。</p>
{table(["特徵", "high-risk", "TCGA δ（FDR）", "Validation δ（FDR）", "同向 cohort", "校正 GG：TCGA FDR", "校正 GG：Validation FDR", "符合條件"], rows_c)}
<h3>5.3 跨工具一致性</h3>
<p>對上表每個特徵，列出其他工具估計同一種細胞時在 TCGA 的 δ（* = TCGA FDR &lt; 0.05）。</p>
{table(["特徵", "其他工具（TCGA δ）"], rows_s, num_from=99)}
<h3>5.4 圖</h3>
<p><b>圖 1：</b>全部特徵的 Cliff's delta 熱圖。紅色 = high-risk 較高，藍色 = 較低；黑點 = 該 cohort p &lt; 0.05（validation 欄為 Stouffer p）；圓圈 = 一致（未校正）。quanTIseq、EPIC 在兩個晶片 cohort 沒有計算（空白）。</p>
<div class="narrow">{img("tm11_heatmap.png", "Cliff's delta heatmap of all TME features")}</div>
<p><b>圖 2：</b>一致特徵（未校正或校正 GG 後）在各 cohort 的分布。</p>
{img("tm11_boxplots.png", "Boxplots of consistent TME features by risk group")}
<p><b>圖 3：</b>各工具的 CD8⁺ T 細胞估計（實心 = p &lt; 0.05）。</p>
{img("tm11_cd8.png", "CD8 T-cell estimates across methods")}

<h2 id="interp">6. 判讀與限制</h2>
<h3>判讀</h3>
<ol>
<li><b>沒有整體的「冷／熱」或基質差異。</b>ESTIMATE 的免疫、基質分數和腫瘤純度，以及 TIDE 的總分、Dysfunction、Exclusion，在兩組間都沒有一致差異。high-risk 不是單純免疫較少或基質較多的腫瘤。</li>
<li><b>最穩定的訊號：TIDE MDSC 分數在 high-risk 較高。</b>TCGA δ +0.42，validation 3 個 cohort 都同向，校正 GG 後仍成立。但只有 TIDE 有這個分數，其他工具沒有 MDSC 可以交叉驗證；它是一組 MDSC 相關基因的表現分數，不是直接計算 MDSC 細胞數。</li>
<li><b>TIDE MSI 表現分數較低：</b>未校正時一致（3/3 同向），校正 GG 後 TCGA 變為邊緣（FDR 0.064）。這是表現量模式的分數，不代表 MSI 狀態（這些病人本來就排除 MSI-H）。</li>
<li><b>CD8⁺ T 細胞依工具而異。</b>TIMER（3/3 validation 同向）與 EPIC（DKFZ）顯示 high-risk 較低，但 MCP-counter 與 quanTIseq 在 TCGA 顯示較高，CIBERSORT、xCell、TIDE 沒有差異（圖 3）。因此不能下「high-risk 的 CD8⁺ T 細胞較少」的結論。</li>
<li><b>其他一致的特徵只有部分工具支持：</b>
<ul>
<li>Neutrophil 較低：quanTIseq（TCGA＋DKFZ），MCP-counter 在 TCGA 也較低（δ −0.19），其餘工具無差異。</li>
<li>CD4⁺ T 較低：只有 EPIC；quanTIseq 在 TCGA 反而略高（+0.07）。</li>
<li>CAF 較低：xCell 3/3 同向，TIDE 的 CAF 分數在 TCGA 也較低（−0.17），但 EPIC、MCP-counter 無差異；且 DKFZ 的 xCell CAF 幾乎全為 0，validation 主要靠兩個晶片 cohort。</li>
<li>Class-switched memory B 較高：只有 xCell，CIBERSORT 的 memory B 無差異。</li>
<li>只在校正 GG 後一致的四項（quanTIseq M2 巨噬細胞、TIMER 巨噬細胞、xCell Treg、quanTIseq NK）效果都小（|δ| ≤ 0.17），而且巨噬細胞在 MCP-counter、xCell 是相反方向（high-risk 較高），不列入結論。</li>
</ul></li>
</ol>
<h3>限制</h3>
<ul>
<li>Digital cytometry 是從 bulk 表現量推估，不是實際的細胞計數；不同工具的參考圖譜與假設不同，結果常互相矛盾，本報告因此以跨 cohort、跨工具的一致性來判斷。</li>
<li>晶片 cohort 不適合跑 quanTIseq、EPIC，這兩種工具的 validation 只有 DKFZ（82 人）。</li>
<li>CIBERSORT 只跑 relative 模式（使用者提供的 v1.02 沒有 absolute 模式），也沒有做 permutation p 值。</li>
<li>高、低風險以中位數切分，差異多為小到中等效果（|δ| 0.15–0.45）；signature 本身含增殖相關基因（FEN1），部分差異可能反映腫瘤細胞增殖而非免疫環境。</li>
<li>這些都是相關性；沒有空間或單細胞資料驗證（依使用者決定，單細胞資料保留給之後的其他用途，Aim 1 不使用）。</li>
</ul>

<h2 id="all">附錄：全部 {n_feat} 個特徵</h2>
<p>δ = Cliff's delta（正值 = high-risk 較高）。★ = 未校正與校正 GG 後都一致；☆ = 只符合其中一種。點擊工具名稱展開。</p>
{full}
<p class="sub" style="margin-top:28px">檔案：<code>results/tme/tm1_deconv_long.tsv</code>、<code>tm2_tide.tsv</code>、<code>tm3_per_cohort.tsv</code>、<code>tm3_summary.tsv</code>；圖 <code>figures/tme/</code>（<code>scripts/tm11_tme_figures.R</code>）；本報告由 <code>scripts/tm12_build_tme_report.py</code> 產生。</p>
</main></body></html>
"""
with open(OUT, "w") as f:
    f.write(doc)
print(OUT, len(doc) // 1024, "KB")
```

### `scripts/tm4_de.R`

*36 lines.*


```r
#!/usr/bin/env Rscript
# Aim 2 input: high- vs low-risk differential expression in the non-major tumours (frozen signature groups, high = score > cohort median),
# used for the CMap / LINCS connectivity query (tm6) and the druggable-target screen (tm7).
# Expression = the frozen scale (data/proc/ml/tm_expr_log2.rds from tm1: log2(TPM + 1) for TCGA / DKFZ, log2 Illumina values for
# Stockholm / CamCaP). Per cohort: limma (trend = TRUE) on ~ high + Grade Group (GG 1..5, GG >= 5 pooled; missing GG dropped), genes
# kept if expressed in the cohort (mean log2 value > 1 for RNA-seq; all array genes, which are already detection-filtered).
# Validation: signed Stouffer of the per-cohort limma p values (weights sqrt(n)), BH FDR.
# Consistent DE = TCGA FDR < 0.05 and validation FDR < 0.05 with the same sign (genes measured in TCGA and >= 2 validation cohorts).
# Output: results/tme/tm4_de_per_cohort.tsv, results/tme/tm4_de_summary.tsv.
suppressPackageStartupMessages({ library(data.table); library(limma) })
R <- "/mnt/raid5/martinliu/PRAD"; OUT <- file.path(R, "results/tme")
g <- fread(file.path(R, "results/ml/ml12_scores_all.tsv"))[cohort %in% c("TCGA", "Stockholm", "CamCaP", "DKFZ")]
g[, high := as.integer(Signature > median(Signature)), by = cohort]
D <- readRDS(file.path(R, "data/proc/ml/ml0_data.rds"))$D
cl <- rbindlist(lapply(unique(g$cohort), function(k) D[[k]]$clin[, .(cohort = k, sample, gg)])); g <- merge(g, cl, by = c("cohort", "sample"))
E <- readRDS(file.path(R, "data/proc/ml/tm_expr_log2.rds"))
per <- rbindlist(lapply(names(E), function(k) {
    s <- g[cohort == k & !is.na(gg)]; x <- E[[k]][, s$sample]
    if (k %in% c("TCGA", "DKFZ")) x <- x[rowMeans(x) > 1, ]
    x <- x[apply(x, 1, sd) > 0, ]
    des <- model.matrix(~ high + factor(pmin(gg, 5)), s)
    fit <- eBayes(lmFit(x, des), trend = TRUE); tt <- topTable(fit, coef = "high", number = Inf, sort.by = "none")
    message(sprintf("%-9s n = %d (high %d), genes %d, FDR < 0.05: %d", k, nrow(s), sum(s$high), nrow(x), sum(tt$adj.P.Val < 0.05)))
    data.table(cohort = k, gene = rownames(tt), n = nrow(s), logFC = tt$logFC, t = tt$t, p = tt$P.Value, fdr = tt$adj.P.Val) }))
fwrite(per, file.path(OUT, "tm4_de_per_cohort.tsv"), sep = "\t")
tc <- per[cohort == "TCGA", .(gene, tcga_logFC = logFC, tcga_t = t, tcga_p = p, tcga_fdr = fdr)]
va <- per[cohort != "TCGA", { z <- qnorm(p / 2, lower.tail = FALSE) * sign(t); Z <- sum(sqrt(n) * z) / sqrt(sum(n))
    .(val_k = .N, val_logFC = sum(n * logFC) / sum(n), val_Z = Z, val_p = 2 * pnorm(-abs(Z)), val_n_same_sign = sum(sign(t) == sign(Z))) }, by = gene]
res <- merge(tc, va[val_k >= 2], by = "gene"); res[, val_fdr := p.adjust(val_p, "BH")]
res[, consistent := tcga_fdr < 0.05 & val_fdr < 0.05 & sign(tcga_t) == sign(val_Z)]
setorder(res, -consistent, tcga_p); fwrite(res, file.path(OUT, "tm4_de_summary.tsv"), sep = "\t")
cat(sprintf("genes tested in TCGA + >= 2 validation cohorts: %d; consistent: %d (up in high %d, down %d)\n", nrow(res), sum(res$consistent),
            res[consistent == TRUE, sum(tcga_t > 0)], res[consistent == TRUE, sum(tcga_t < 0)]))
print(res[consistent == TRUE][order(-abs(tcga_t))][1:30, .(gene, tcga_logFC = round(tcga_logFC, 2), tcga_fdr = signif(tcga_fdr, 2),
    val_logFC = round(val_logFC, 2), val_fdr = signif(val_fdr, 2), same = val_n_same_sign, k = val_k)])
```

### `scripts/tm5_markers.R`

*47 lines.*


```r
#!/usr/bin/env Rscript
# Aim 2 item 4: markers of current prostate-cancer treatments, high- vs low-risk (frozen signature groups, high = score > cohort median).
# Expression = frozen scale (tm_expr_log2.rds). Single genes on log2 values; scores = mean log2 value of the published genes present:
#   PSMA / Lu-177-PSMA: FOLH1.
#   ARPI: AR; AR-output score (Hieronymus et al., Cancer Cell 2006, 20 genes).
#   Taxane resistance: TUBB3, ABCB1.
#   Immunotherapy: Ayers IFN-gamma 6-gene score (Ayers et al., JCI 2017: IDO1, CXCL10, CXCL9, HLA-DRA, STAT1, IFNG); CD274, PDCD1,
#   CTLA4, CD276 (B7-H3). (TIDE scores are in Aim 1, tm3.)
# Comparison as in tm3: Cliff's delta, Wilcoxon p, GG-adjusted rank-regression p; validation = signed Stouffer over Stockholm, CamCaP,
# DKFZ; BH FDR over the markers. Output: results/tme/tm5_markers.tsv.
suppressPackageStartupMessages({ library(data.table) })
R <- "/mnt/raid5/martinliu/PRAD"; OUT <- file.path(R, "results/tme")
g <- fread(file.path(R, "results/ml/ml12_scores_all.tsv"))[cohort %in% c("TCGA", "Stockholm", "CamCaP", "DKFZ")]
g[, high := as.integer(Signature > median(Signature)), by = cohort]
D <- readRDS(file.path(R, "data/proc/ml/ml0_data.rds"))$D
cl <- rbindlist(lapply(unique(g$cohort), function(k) D[[k]]$clin[, .(cohort = k, sample, gg)])); g <- merge(g, cl, by = c("cohort", "sample"))
E <- readRDS(file.path(R, "data/proc/ml/tm_expr_log2.rds"))
sets <- list(`AR-output score (Hieronymus)` = c("ACSL3", "ADAM7", "C1orf116", "ELL2", "FKBP5", "HERC3", "KLK2", "KLK3", "MAF", "MED28",
                 "NDRG1", "NKX3-1", "PMEPA1", "PTGER4", "SPDEF", "STEAP4", "TMPRSS2", "ZBTB10", "ABCC4", "NCAPD3"),
             `IFN-gamma 6-gene (Ayers)` = c("IDO1", "CXCL10", "CXCL9", "HLA-DRA", "STAT1", "IFNG"))
genes <- c(FOLH1 = "PSMA", AR = "ARPI", TUBB3 = "taxane", ABCB1 = "taxane", CD274 = "IO", PDCD1 = "IO", CTLA4 = "IO", CD276 = "IO")
f <- rbindlist(lapply(names(E), function(k) { x <- E[[k]]
    a <- rbindlist(lapply(names(genes)[names(genes) %in% rownames(x)], function(z) data.table(feature = z, class = genes[[z]], sample = colnames(x), value = x[z, ])))
    b <- rbindlist(lapply(names(sets), function(s) { gs <- intersect(sets[[s]], rownames(x))
        data.table(feature = s, class = if (grepl("AR", s)) "ARPI" else "IO", sample = colnames(x), value = colMeans(x[gs, , drop = FALSE]), n_genes = length(gs)) }), fill = TRUE)
    rbind(a, b, fill = TRUE)[, cohort := k] }))
print(unique(f[!is.na(n_genes), .(cohort, feature, n_genes)]))
f <- merge(f, g[, .(cohort, sample, high, gg)], by = c("cohort", "sample"))
cliff <- function(x, y) { r <- rank(c(x, y)); n1 <- length(x); n2 <- length(y); 2 * ((sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)) - 1 }
per <- f[, { x <- value[high == 1]; y <- value[high == 0]; rk <- rank(value); gg5 <- factor(pmin(gg, 5)); ok <- !is.na(gg5)
    ap <- summary(lm(rk[ok] ~ high[ok] + gg5[ok]))$coefficients[2, ]
    .(n = .N, med_high = median(x), med_low = median(y), cliff = cliff(x, y), p = wilcox.test(x, y)$p.value, adj_t = ap[[3]], adj_p = ap[[4]]) },
    by = .(cohort, class, feature)]
stouffer <- function(p, s, n) { z <- qnorm(p / 2, lower.tail = FALSE) * sign(s); Z <- sum(sqrt(n) * z) / sqrt(sum(n)); c(Z, 2 * pnorm(-abs(Z))) }
tc <- per[cohort == "TCGA", .(class, feature, tcga_cliff = cliff, tcga_p = p, tcga_adj_t = adj_t, tcga_adj_p = adj_p)]
va <- per[cohort != "TCGA", { a <- stouffer(p, cliff, n); b <- stouffer(adj_p, adj_t, n)
    .(val_k = .N, val_cliff = sum(n * cliff) / sum(n), val_p = a[2], val_adj_Z = b[1], val_adj_p = b[2], val_n_same_sign = sum(sign(cliff) == sign(sum(n * cliff)))) },
    by = .(class, feature)]
res <- merge(tc, va, by = c("class", "feature"))
res[, `:=`(tcga_fdr = p.adjust(tcga_p, "BH"), tcga_adj_fdr = p.adjust(tcga_adj_p, "BH"), val_fdr = p.adjust(val_p, "BH"), val_adj_fdr = p.adjust(val_adj_p, "BH"))]
res[, consistent := tcga_fdr < 0.05 & val_fdr < 0.05 & sign(tcga_cliff) == sign(val_cliff)]
res[, consistent_adj := tcga_adj_fdr < 0.05 & val_adj_fdr < 0.05 & sign(tcga_adj_t) == sign(val_adj_Z)]
fwrite(merge(res, dcast(per, class + feature ~ cohort, value.var = "cliff"), by = c("class", "feature")), file.path(OUT, "tm5_markers.tsv"), sep = "\t")
options(width = 220)
print(res[, .(class, feature, tcga_cliff = round(tcga_cliff, 2), tcga_fdr = signif(tcga_fdr, 2), val_cliff = round(val_cliff, 2), val_fdr = signif(val_fdr, 2),
              same = val_n_same_sign, adj_tcga = signif(tcga_adj_fdr, 2), adj_val = signif(val_adj_fdr, 2), consistent, consistent_adj)])
```

### `scripts/tm6_cmap.R`

*42 lines.*


```r
#!/usr/bin/env Rscript
# Aim 2 item 2: CMap / LINCS connectivity for the high-risk expression pattern (signatureSearch 1.26, gess_lincs = the LINCS
# weighted connectivity score of Subramanian et al., Cell 2017; WTCS, NCS and tau).
# Query = tm4 consistent DE genes (TCGA FDR < 0.05 and validation FDR < 0.05, same sign), the 150 most up and 150 most down in high-risk
# by TCGA t among genes in the reference (Entrez IDs, org.Hs.eg.db). Reference = signatureSearchData "lincs" (EH3226: LINCS GSE92742
# level 5 moderated z-scores, 12,328 genes x 45,956 signatures), downloaded to data/raw/lincs/lincs.h5; tau reference EH3233
# (data/raw/lincs/taurefList.rds). Tau is computed here with the package's own formula (sign(NCS) x % of the reference NCS of that
# signature, within its cell line, with |ref| < |NCS|; NA when the reference has < 500 queries): gess_lincs(tau = TRUE) in 1.26 matches
# the tau scores to the NCS vector by its cell-line group names instead of signature names and returns Tau = NA for every signature.
# Reversal = negative connectivity (NCS < 0); tau <= -90 = the treatment reverses the query more strongly than >= 90% of reference queries.
# Output: results/tme/tm6_cmap_all.tsv (every signature), results/tme/tm6_cmap_compounds.tsv (per compound: number of cell lines with
# tau <= -90, best tau, the prostate lines PC3 / VCAP).
suppressPackageStartupMessages({ library(data.table); library(signatureSearch); library(org.Hs.eg.db) })
R <- "/mnt/raid5/martinliu/PRAD"; OUT <- file.path(R, "results/tme"); L <- file.path(R, "data/raw/lincs")
de <- fread(file.path(OUT, "tm4_de_summary.tsv"))[consistent == TRUE]
de[, entrez := mapIds(org.Hs.eg.db, gene, "ENTREZID", "SYMBOL", multiVals = "first")]
ref_genes <- as.character(rhdf5::h5read(file.path(L, "lincs.h5"), "rownames"))
de <- de[!is.na(entrez) & entrez %in% ref_genes]
up <- de[tcga_t > 0][order(-tcga_t)][1:150]; dn <- de[tcga_t < 0][order(tcga_t)][1:150]
cat(sprintf("consistent DE genes in the LINCS reference: %d up, %d down; query 150 + 150\n", de[tcga_t > 0, .N], de[tcga_t < 0, .N]))
fwrite(rbind(up[, .(dir = "up", gene, entrez, tcga_t)], dn[, .(dir = "down", gene, entrez, tcga_t)]), file.path(OUT, "tm6_cmap_query.tsv"), sep = "\t")
q <- qSig(query = list(upset = up$entrez, downset = dn$entrez), gess_method = "LINCS", refdb = file.path(L, "lincs.h5"))
GR <- file.path(OUT, "tm6_gess_raw.rds")  # gess_lincs output before tau (the slow step), reused on re-runs
if (!file.exists(GR)) saveRDS(as.data.table(result(gess_lincs(q, sortby = "NCS", tau = FALSE, workers = 8))), GR)
r <- readRDS(GR)
tr <- readRDS(file.path(L, "taurefList.rds")); r[, `:=`(key = paste(pert, cell, type, sep = "__"), grp = paste(cell, type, sep = "__"))]
r[, c("Tau", "TauRefSize") := { ref <- tr[[grp[1]]]
    if (is.null(ref) || ncol(ref) < 500) list(NA_real_, NA_integer_) else { m <- as.matrix(ref); i <- match(key, rownames(m)); ok <- !is.na(i)
        tau <- rep(NA_real_, .N); tau[ok] <- sign(NCS[ok]) * 100 / ncol(m) * rowSums(abs(m[i[ok], , drop = FALSE]) < abs(round(NCS[ok], 2)))
        list(tau, ncol(m)) } }, by = grp]
rm(tr); r[, c("key", "grp") := NULL]
fwrite(r, file.path(OUT, "tm6_cmap_all.tsv"), sep = "\t")
cmp <- r[, .(n_cells = uniqueN(cell), n_cells_tau90 = uniqueN(cell[!is.na(Tau) & Tau <= -90]), best_tau = suppressWarnings(min(Tau, na.rm = TRUE)),
             median_NCS = median(NCS), PC3_tau = suppressWarnings(min(Tau[cell == "PC3"], na.rm = TRUE)), VCAP_tau = suppressWarnings(min(Tau[cell == "VCAP"], na.rm = TRUE)),
             MOA = MOAss[1], targets = t_gn_sym[1]), by = pert]
for (v in c("best_tau", "PC3_tau", "VCAP_tau")) set(cmp, which(is.infinite(cmp[[v]])), v, NA_real_)  # cell line not tested
cmp[, frac_tau90 := n_cells_tau90 / n_cells]; setorder(cmp, -n_cells_tau90, best_tau)
fwrite(cmp, file.path(OUT, "tm6_cmap_compounds.tsv"), sep = "\t")
options(width = 250)
print(cmp[n_cells >= 3][order(-frac_tau90, best_tau)][1:40, .(pert, n_cells, n_cells_tau90, best_tau = round(best_tau, 1), median_NCS = round(median_NCS, 2),
          PC3_tau = round(PC3_tau, 1), VCAP_tau = round(VCAP_tau, 1), MOA = substr(MOA, 1, 40), targets = substr(targets, 1, 40))])
```

### `scripts/tm7_dgidb.py`

*30 lines.*


```python
#!/usr/bin/env python3
"""Aim 2 item 3 (part 1): drug-gene interactions from DGIdb (GraphQL API, dgidb.org) for the genes up in high-risk tumours
(tm4 consistent DE, TCGA and validation FDR < 0.05, up) plus the five signature genes.
Output: results/tme/tm7_dgidb.tsv (gene, drug, concept_id, approved, interaction_score, interaction_types, sources, n_sources) and the
DGIdb gene categories (druggable genome, kinase, clinically actionable, ...) in results/tme/tm7_dgidb_categories.tsv."""
import csv, json, urllib.request

R = "/mnt/raid5/martinliu/PRAD"
sig = ["FEN1", "RPS6KA4", "PTER", "GHDC", "SLC16A9"]
with open(f"{R}/results/tme/tm4_de_summary.tsv") as f:
    up = [r["gene"] for r in csv.DictReader(f, delimiter="\t") if r["consistent"] == "TRUE" and float(r["tcga_t"]) > 0]
genes = sorted(set(up + sig))
Q = """query($n: [String!]) { genes(names: $n) { nodes { name geneCategories { name }
  interactions { drug { name conceptId approved } interactionScore interactionTypes { type } sources { sourceDbName } } } } }"""
rows, cats = [], []
for i in range(0, len(genes), 50):
    req = urllib.request.Request("https://dgidb.org/api/graphql", data=json.dumps({"query": Q, "variables": {"n": genes[i:i + 50]}}).encode(),
                                 headers={"Content-Type": "application/json"})
    for g in json.load(urllib.request.urlopen(req, timeout=300))["data"]["genes"]["nodes"]:
        cats += [(g["name"], c["name"]) for c in g["geneCategories"]]
        for x in g["interactions"]:
            s = sorted({y["sourceDbName"] for y in x["sources"]})
            rows.append((g["name"], x["drug"]["name"], x["drug"]["conceptId"], x["drug"]["approved"], x["interactionScore"],
                         ";".join(sorted({t["type"] for t in x["interactionTypes"]})), ";".join(s), len(s)))
with open(f"{R}/results/tme/tm7_dgidb.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["gene", "drug", "concept_id", "approved", "interaction_score", "interaction_types", "sources", "n_sources"]); w.writerows(rows)
with open(f"{R}/results/tme/tm7_dgidb_categories.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["gene", "category"]); w.writerows(cats)
print(f"queried {len(genes)} genes ({len(up)} up in high-risk + signature); interactions {len(rows)} for {len({r[0] for r in rows})} genes")
```

### `scripts/tm7_targets.R`

*38 lines.*


```r
#!/usr/bin/env Rscript
# Aim 2 item 3 (part 2): druggable targets for high-risk tumours. Genes up in high-risk (tm4 consistent DE) plus the five signature genes,
# joined with DGIdb drug interactions (tm7_dgidb.py) and DepMap 24Q4 CRISPR gene effect (Chronos; figshare 27993248) in the five prostate
# adenocarcinoma lines with CRISPR data (PC3, VCaP, 22Rv1, LNCaP clone FGC, DU145).
# Prostate dependency = median gene effect < -0.5 over the five lines; n_dep = lines with effect < -0.5. Pan-essential = DepMap
# CRISPRInferredCommonEssentials (flagged, not removed: such genes are dependencies everywhere, a toxicity concern for a target).
# Candidate = up in high-risk, prostate dependency, and >= 1 interacting drug that is approved or supported by >= 2 DGIdb sources.
# Output: results/tme/tm7_targets.tsv (one row per gene), results/tme/tm7_candidates.tsv.
suppressPackageStartupMessages({ library(data.table) })
R <- "/mnt/raid5/martinliu/PRAD"; OUT <- file.path(R, "results/tme"); DM <- file.path(R, "data/raw/depmap_24q4")
sig <- c("FEN1", "RPS6KA4", "PTER", "GHDC", "SLC16A9")
de <- fread(file.path(OUT, "tm4_de_summary.tsv"))[(consistent & tcga_t > 0) | gene %in% sig]
dg <- fread(file.path(OUT, "tm7_dgidb.tsv")); cat_ <- fread(file.path(OUT, "tm7_dgidb_categories.tsv"))
m <- fread(file.path(DM, "Model.csv"))[OncotreeLineage == "Prostate" & OncotreePrimaryDisease == "Prostate Adenocarcinoma"]
ef <- fread(file.path(DM, "CRISPRGeneEffect.csv")); setnames(ef, 1, "ModelID"); ef <- ef[ModelID %in% m$ModelID]
lines <- m$StrippedCellLineName[match(ef$ModelID, m$ModelID)]; cat("prostate adenocarcinoma lines with CRISPR:", paste(lines, collapse = ", "), "\n")
em <- t(as.matrix(ef[, -1])); colnames(em) <- lines; rownames(em) <- sub(" \\(.*", "", rownames(em))
ce <- sub(" \\(.*", "", readLines(file.path(DM, "CRISPRInferredCommonEssentials.csv"))[-1])
dep <- data.table(gene = rownames(em), dep_median = apply(em, 1, median, na.rm = TRUE), n_dep = rowSums(em < -0.5, na.rm = TRUE),
                  effects = apply(round(em, 2), 1, function(v) paste(sprintf("%s %s", colnames(em), v), collapse = "; ")), pan_essential = rownames(em) %in% ce)
drugs <- dg[, .(n_drugs = uniqueN(drug), n_approved = uniqueN(drug[approved == TRUE]),
                approved_drugs = paste(head(unique(drug[approved == TRUE][order(-interaction_score[approved == TRUE])]), 8), collapse = ", "),
                strong_drugs = paste(head(unique(drug[n_sources >= 2 | approved == TRUE][order(-n_sources[n_sources >= 2 | approved == TRUE])]), 8), collapse = ", "),
                n_strong = uniqueN(drug[n_sources >= 2 | approved == TRUE])), by = gene]
cats <- cat_[, .(categories = paste(sort(unique(category)), collapse = "; ")), by = gene]
res <- Reduce(function(a, b) merge(a, b, by = "gene", all.x = TRUE), list(de[, .(gene, signature = gene %in% sig, consistent, tcga_logFC, tcga_fdr, val_logFC, val_fdr)], dep, drugs, cats))
res[is.na(n_drugs), `:=`(n_drugs = 0L, n_approved = 0L, n_strong = 0L)]
res[, candidate := consistent & tcga_logFC > 0 & !is.na(dep_median) & dep_median < -0.5 & n_strong > 0]
setorder(res, -signature, -candidate, dep_median); fwrite(res, file.path(OUT, "tm7_targets.tsv"), sep = "\t")
fwrite(res[candidate == TRUE], file.path(OUT, "tm7_candidates.tsv"), sep = "\t")
cat(sprintf("genes up in high-risk: %d; with a DGIdb drug: %d; prostate dependency: %d (pan-essential %d); candidates: %d (pan-essential %d)\n",
    res[consistent == TRUE & tcga_logFC > 0, .N], res[consistent == TRUE & tcga_logFC > 0 & n_drugs > 0, .N],
    res[consistent == TRUE & tcga_logFC > 0 & dep_median < -0.5, .N], res[consistent == TRUE & tcga_logFC > 0 & dep_median < -0.5 & pan_essential == TRUE, .N],
    res[candidate == TRUE, .N], res[candidate == TRUE & pan_essential == TRUE, .N]))
options(width = 250)
print(res[signature == TRUE, .(gene, tcga_logFC = round(tcga_logFC, 2), dep_median = round(dep_median, 2), n_dep, pan_essential, n_drugs, n_approved, strong_drugs)])
print(res[candidate == TRUE, .(gene, tcga_logFC = round(tcga_logFC, 2), val_logFC = round(val_logFC, 2), dep_median = round(dep_median, 2), n_dep, pan_essential, n_approved, strong_drugs = substr(strong_drugs, 1, 90))])
```

### `scripts/tm10_integrate.R`

*29 lines.*


```r
#!/usr/bin/env Rscript
# Aim 2 item 5: integrated drug ranking for high-risk tumours. Evidence lines per drug (names matched after lower-casing and removing
# non-alphanumerics; GDSC2 names lose their "_<id>" suffix):
#   predicted: oncoPredict (tm9) high-risk predicted more sensitive, consistent after GG adjustment, in GDSC2 and / or CTRP2;
#   cmap: LINCS (tm6) tau <= -90 in >= 2 cell lines, or in PC3 or VCAP;
#   target: DGIdb drug of a tm7 candidate target (up in high-risk, prostate dependency in DepMap); pan-essential targets marked.
# Candidate = >= 2 evidence lines. Drugs predicted more resistant in high-risk are listed separately (tm9).
# Output: results/tme/tm10_drug_ranking.tsv.
suppressPackageStartupMessages({ library(data.table) })
R <- "/mnt/raid5/martinliu/PRAD"; OUT <- file.path(R, "results/tme")
nm <- function(x) gsub("[^a-z0-9]", "", tolower(x))
pr <- fread(file.path(OUT, "tm9_drug_summary.tsv"))[, name := sub("_[0-9]+$", "", drug)]
ps <- pr[consistent_adj == TRUE & tcga_cliff < 0, .(pred_sets = paste(sort(unique(set)), collapse = "+"), pred_cliff = min(tcga_cliff), name = name[1]), by = .(key = nm(name))]
cm <- fread(file.path(OUT, "tm6_cmap_compounds.tsv")); for (v in c("best_tau", "PC3_tau", "VCAP_tau")) set(cm, which(is.infinite(cm[[v]])), v, NA_real_)  # min() over no tested signature
cs <- cm[n_cells_tau90 >= 2 | PC3_tau <= -90 | VCAP_tau <= -90, .(key = nm(pert), name = pert, cmap_cells_tau90 = n_cells_tau90, cmap_n_cells = n_cells,
         PC3_tau, VCAP_tau, cmap_moa = MOA)]
tg <- fread(file.path(OUT, "tm7_targets.tsv"))[candidate == TRUE]; dg <- fread(file.path(OUT, "tm7_dgidb.tsv"))[gene %in% tg$gene & (approved | n_sources >= 2)]
dg <- merge(dg, tg[, .(gene, pan_essential)], by = "gene")
ts <- dg[, .(name = drug[1], targets = paste(sort(unique(gene)), collapse = ";"), approved = any(approved), all_pan_essential = all(pan_essential)), by = .(key = nm(drug))]
res <- Reduce(function(a, b) merge(a, b, by = "key", all = TRUE), list(ps[, .(key, pred_name = name, pred_sets, pred_cliff)], cs[, -"name"], ts[, .(key, target_name = name, targets, approved, all_pan_essential)]))
res[, name := fcoalesce(pred_name, target_name, cm$pert[match(key, nm(cm$pert))])]
res[, `:=`(predicted = !is.na(pred_sets), cmap = !is.na(cmap_cells_tau90), target = !is.na(targets))]
res[, n_lines := predicted + cmap + target]
setorder(res, -n_lines, pred_cliff); fwrite(res[, -c("pred_name", "target_name")], file.path(OUT, "tm10_drug_ranking.tsv"), sep = "\t")
print(res[, .N, by = .(predicted, cmap, target)][order(-N)])
options(width = 220)
print(res[n_lines >= 2, .(name, predicted, pred_sets, pred_cliff = round(pred_cliff, 2), cmap, cmap_cells_tau90, PC3_tau = round(PC3_tau), VCAP_tau = round(VCAP_tau),
                          target, targets = substr(targets, 1, 40), approved, all_pan_essential)])
```

### `scripts/tm13_drug_figures.R`

*79 lines.*


```r
#!/usr/bin/env Rscript
# Figures and helper tables for the Aim 2 (drug) report, from tm4-tm10 outputs:
#   tm13_markers.png     Cliff's delta (high vs low) of the treatment markers (tm5) per cohort; filled = p < 0.05 in that cohort.
#   tm13_oncopredict.png TCGA vs pooled-validation Cliff's delta of every predicted drug (tm9), by training set; colour = consistent
#                        after GG adjustment (more sensitive / more resistant in high-risk); labels = drugs named in the report.
#   tm13_cmap.png        compounds tested in >= 5 cell lines with the largest fraction of cell lines with tau <= -90 (tm6).
#   tm13_targets.png     genes up in high-risk: TCGA log2 FC vs median DepMap gene effect in the 5 prostate lines (tm7); candidates labelled.
# Also recomputes the CMap MOA enrichment (hypergeometric: compounds with a strong reversal = tau <= -90 in >= 2 cell lines or in PC3 /
# VCAP, among compounds with an MOA annotation; MOAs with >= 4 compounds; BH FDR) -> results/tme/tm6_cmap_moa_enrichment.tsv, and lists
# drugs whose GG-adjusted consistent predictions disagree between GDSC2 and CTRP2 -> results/tme/tm13_set_conflicts.tsv.
# Output: figures/tme/.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel) })
R <- "/mnt/raid5/martinliu/PRAD"; TM <- file.path(R, "results/tme"); FG <- file.path(R, "figures/tme")
CO <- c("TCGA", "Stockholm", "CamCaP", "DKFZ"); CC <- c(TCGA = "#1f2328", Stockholm = "#2f6f8f", CamCaP = "#8e5ea2", DKFZ = "#c27c0e")
nm <- function(x) gsub("[^a-z0-9]", "", tolower(x))
## markers
mk <- fread(file.path(TM, "tm5_markers.tsv"))
g <- fread(file.path(R, "results/ml/ml12_scores_all.tsv"))[cohort %in% CO]; g[, high := Signature > median(Signature), by = cohort]
E <- readRDS(file.path(R, "data/proc/ml/tm_expr_log2.rds"))
sets <- list(`AR-output score (Hieronymus)` = c("ACSL3", "ADAM7", "C1orf116", "ELL2", "FKBP5", "HERC3", "KLK2", "KLK3", "MAF", "MED28",
                 "NDRG1", "NKX3-1", "PMEPA1", "PTGER4", "SPDEF", "STEAP4", "TMPRSS2", "ZBTB10", "ABCC4", "NCAPD3"),
             `IFN-gamma 6-gene (Ayers)` = c("IDO1", "CXCL10", "CXCL9", "HLA-DRA", "STAT1", "IFNG"))
pm <- rbindlist(lapply(CO, function(k) { x <- E[[k]]; s <- g[cohort == k]; x <- x[, s$sample]
    v <- c(lapply(setNames(intersect(mk$feature, rownames(x)), intersect(mk$feature, rownames(x))), function(z) x[z, ]),
           lapply(sets, function(gs) colMeans(x[intersect(gs, rownames(x)), , drop = FALSE])))
    rbindlist(lapply(names(v), function(f) data.table(cohort = k, feature = f, p = wilcox.test(v[[f]][s$high], v[[f]][!s$high])$p.value))) }))
m <- melt(mk[, c("feature", CO), with = FALSE], id.vars = "feature", variable.name = "cohort", value.name = "cliff")
m <- merge(m, pm, by = c("cohort", "feature")); m[, cohort := factor(cohort, CO)]
ord <- mk[order(TCGA), feature]; m[, feature := factor(feature, ord)]
p1 <- ggplot(m, aes(cliff, feature, colour = cohort)) + geom_vline(xintercept = 0, colour = "grey60") +
    geom_point(aes(shape = p < 0.05), size = 2.6, position = position_dodge(0.6)) + scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), name = "p < 0.05") +
    scale_colour_manual(values = CC, name = NULL) + labs(x = "Cliff's delta (high vs low)", y = NULL) + theme_bw(base_size = 10)
ggsave(file.path(FG, "tm13_markers.png"), p1, width = 7.5, height = 4.6, dpi = 150)
## oncoPredict
d <- fread(file.path(TM, "tm9_drug_summary.tsv"))
d[, cls := fifelse(consistent_adj & tcga_adj_t < 0, "High-risk more sensitive", fifelse(consistent_adj & tcga_adj_t > 0, "High-risk more resistant", "Not consistent"))]
d[, name := sub("_[0-9]+$", "", drug)]
lab <- c("AZD7762", "AZD6738", "Docetaxel", "Camptothecin", "Palbociclib", "Dactinomycin", "NU7441", "BI-2536", "Olaparib", "Oxaliplatin",
         "5-Fluorouracil", "paclitaxel", "vincristine", "topotecan", "bortezomib", "fluvastatin", "erlotinib", "gefitinib", "ZSTK474", "PI-103",
         "docetaxel", "olaparib", "AZD7762", "BI-2536", "belinostat", "entinostat")
d[, show := name %in% lab & !(set == "GDSC2" & drug == "Docetaxel_1007")]
p2 <- ggplot(d, aes(tcga_cliff, val_cliff)) + geom_hline(yintercept = 0, colour = "grey70") + geom_vline(xintercept = 0, colour = "grey70") +
    geom_point(aes(colour = cls), size = 1.3, alpha = 0.75) +
    geom_text_repel(data = d[show == TRUE], aes(label = name), size = 2.7, max.overlaps = 40, min.segment.length = 0, segment.colour = "grey50") +
    scale_colour_manual(values = c(`High-risk more sensitive` = "#c0392b", `High-risk more resistant` = "#2b6cb0", `Not consistent` = "grey75"), name = NULL) +
    facet_wrap(~ set) + labs(x = "TCGA Cliff's delta (high vs low; < 0 = high-risk predicted more sensitive)", y = "Validation Cliff's delta (n-weighted)") +
    theme_bw(base_size = 10) + theme(legend.position = "top")
ggsave(file.path(FG, "tm13_oncopredict.png"), p2, width = 10, height = 5.6, dpi = 150)
## CMap
cm <- fread(file.path(TM, "tm6_cmap_compounds.tsv"))
for (v in c("best_tau", "PC3_tau", "VCAP_tau")) set(cm, which(is.infinite(cm[[v]])), v, NA_real_)
top <- cm[n_cells >= 5][order(-frac_tau90, best_tau)][1:25]
top[, lab := sprintf("%s (%s)", pert, fifelse(MOA == "" | is.na(MOA), "no MOA", substr(MOA, 1, 38)))][, lab := factor(lab, rev(lab))]
top[, cls := fifelse(grepl("HDAC", MOA), "HDAC inhibitor", fifelse(grepl("HSP", MOA), "HSP inhibitor", "Other"))]
p3 <- ggplot(top, aes(frac_tau90, lab, fill = cls)) + geom_col(width = 0.7) + geom_text(aes(label = sprintf("%d/%d", n_cells_tau90, n_cells)), hjust = -0.15, size = 2.8) +
    scale_fill_manual(values = c(`HDAC inhibitor` = "#c0392b", `HSP inhibitor` = "#c27c0e", Other = "#8fa3b3"), name = NULL) +
    scale_x_continuous(limits = c(0, 1.08), breaks = seq(0, 1, 0.25)) + labs(x = "Fraction of cell lines with tau <= -90", y = NULL) +
    theme_bw(base_size = 9.5) + theme(legend.position = "top")
ggsave(file.path(FG, "tm13_cmap.png"), p3, width = 8.2, height = 6.4, dpi = 150)
mo <- cm[!is.na(MOA) & MOA != ""]
mo <- mo[, .(moa = trimws(unlist(strsplit(MOA, ";")))), by = .(pert, strong = n_cells_tau90 >= 2 | PC3_tau <= -90 | VCAP_tau <= -90)][, strong := fcoalesce(strong, FALSE)]
s <- mo[, .(n = uniqueN(pert), n_strong = uniqueN(pert[strong])), by = moa][n >= 4]; tot <- uniqueN(mo$pert); ts <- uniqueN(mo$pert[mo$strong])
s[, p := phyper(n_strong - 1, ts, tot - ts, n, lower.tail = FALSE)][, fdr := p.adjust(p, "BH")]
fwrite(s[order(p)], file.path(TM, "tm6_cmap_moa_enrichment.tsv"), sep = "\t")
cat(sprintf("MOA enrichment: %d annotated compounds, %d with a strong reversal, %d MOAs tested\n", tot, ts, nrow(s)))
## targets
tg <- fread(file.path(TM, "tm7_targets.tsv"))[consistent == TRUE & tcga_logFC > 0 & !is.na(dep_median)]
tg[, cls := fifelse(candidate & pan_essential, "Candidate, pan-essential", fifelse(candidate, "Candidate, not pan-essential", "Not a candidate"))]
p4 <- ggplot(tg, aes(tcga_logFC, dep_median)) + geom_hline(yintercept = -0.5, linetype = 2, colour = "grey50") +
    geom_point(aes(colour = cls), size = 1.4, alpha = 0.8) +
    geom_text_repel(data = tg[candidate == TRUE & (!pan_essential | gene %in% c("FEN1", "PLK1", "AURKB", "TOP2A", "CDK1", "PSMB5"))], aes(label = gene),
                    size = 2.7, max.overlaps = 40, min.segment.length = 0, segment.colour = "grey50") +
    scale_colour_manual(values = c(`Candidate, pan-essential` = "#c27c0e", `Candidate, not pan-essential` = "#c0392b", `Not a candidate` = "grey75"), name = NULL) +
    labs(x = "TCGA log2 fold change (high vs low, GG-adjusted)", y = "Median DepMap gene effect, 5 prostate lines") + theme_bw(base_size = 10) + theme(legend.position = "top")
ggsave(file.path(FG, "tm13_targets.png"), p4, width = 8, height = 5.6, dpi = 150)
## GDSC2 vs CTRP2 conflicts among GG-adjusted consistent predictions
cf <- d[consistent_adj == TRUE, .(key = nm(name), set, drug, dir = sign(tcga_adj_t))][, if (uniqueN(dir) > 1) .SD, by = key]
fwrite(cf, file.path(TM, "tm13_set_conflicts.tsv"), sep = "\t"); print(cf)
```

### `scripts/tm14_build_drug_report.py`

*419 lines.*


```python
#!/usr/bin/env python3
"""Aim 2 report (2026-11-13): drug-related differences between high- and low-risk non-major tumours (tm4 DE, tm5 treatment markers,
tm6 CMap / LINCS, tm7 DGIdb x DepMap, tm8-tm9 oncoPredict, tm10 integration, tm13 figures). Self-contained HTML (figures embedded as
base64): methods, how the two groups are compared, the decision criteria, results and limitations.
Output: non-major-risk-PRAD/report_Aim2_drug_response.html."""
import base64, csv, html

ROOT = "/mnt/raid5/martinliu/PRAD"
TM, FG = f"{ROOT}/results/tme", f"{ROOT}/figures/tme"
OUT = f"{ROOT}/non-major-risk-PRAD/report_Aim2_drug_response.html"


def rd(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def num(x):
    return None if x in ("", "NA", "Inf", "-Inf") else float(x)


def p(x):
    x = num(x)
    if x is None:
        return "–"
    if x < 1e-3:
        m, e = f"{x:.1e}".split("e")
        return f"{m}×10<sup>{int(e)}</sup>"
    return f"{x:.3f}" if x < 0.1 else f"{x:.2f}"


def d(x):
    x = num(x)
    return "–" if x is None else f"{x:+.2f}"


def t0(x):
    x = num(x)
    return "–" if x is None else f"{x:.0f}"


def img(name, alt):
    with open(f"{FG}/{name}", "rb") as f:
        b = base64.b64encode(f.read()).decode()
    return f'<figure><img src="data:image/png;base64,{b}" alt="{alt}"></figure>'


def table(head, rows, num_from=1):
    h = "".join(f'<th{" class=n" if i >= num_from else ""}>{c}</th>' for i, c in enumerate(head))
    b = "".join("<tr>" + "".join(f'<td{" class=n" if i >= num_from else ""}>{c}</td>' for i, c in enumerate(r)) + "</tr>" for r in rows)
    return f'<div class="tw"><table><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table></div>'


T = lambda r, k: r[k] == "TRUE"
esc = html.escape

# ---------- DE (tm4)
DE = rd(f"{TM}/tm4_de_summary.tsv")
n_de, de_c = len(DE), [r for r in DE if T(r, "consistent")]
de_up, de_dn = sum(float(r["tcga_t"]) > 0 for r in de_c), sum(float(r["tcga_t"]) < 0 for r in de_c)

# ---------- markers (tm5)
MK = rd(f"{TM}/tm5_markers.tsv")
CLS = {"PSMA": "PSMA 標靶（<sup>177</sup>Lu-PSMA）", "ARPI": "AR 路徑抑制劑", "taxane": "Taxane 抗藥", "IO": "免疫治療"}
order = ["PSMA", "ARPI", "taxane", "IO"]
MK.sort(key=lambda r: (order.index(r["class"]), r["feature"]))


def tier(r):
    a, b = T(r, "consistent"), T(r, "consistent_adj")
    return "兩者皆符合" if a and b else ("只符合未校正" if a else ("只符合校正 GG 後" if b else "–"))


rows_mk = [[CLS[r["class"]], esc(r["feature"]), d(r["tcga_cliff"]), p(r["tcga_fdr"]), d(r["val_cliff"]), p(r["val_fdr"]), f'{r["val_n_same_sign"]}/{r["val_k"]}',
            p(r["tcga_adj_fdr"]), p(r["val_adj_fdr"]), tier(r)] for r in MK]

# ---------- oncoPredict (tm9)
DR = rd(f"{TM}/tm9_drug_summary.tsv")
cnt = {}
for s in ("GDSC2", "CTRP2"):
    x = [r for r in DR if r["set"] == s]
    cnt[s] = dict(n=len(x), c=sum(T(r, "consistent") for r in x), ca=sum(T(r, "consistent_adj") for r in x),
                  sens=sum(T(r, "consistent_adj") and float(r["tcga_adj_t"]) < 0 for r in x), res=sum(T(r, "consistent_adj") and float(r["tcga_adj_t"]) > 0 for r in x))
rows_cnt = [[s, cnt[s]["n"], cnt[s]["c"], cnt[s]["ca"], cnt[s]["sens"], cnt[s]["res"]] for s in ("GDSC2", "CTRP2")]
KEY = [("CHK1／ATR", ["AZD7762_1022", "AZD7762", "AZD6738_1917"]),
       ("Taxane", ["Docetaxel_1819", "Docetaxel_1007", "docetaxel", "Paclitaxel_1080", "paclitaxel"]),
       ("微管（其他）", ["vincristine", "Vincristine_1818"]),
       ("拓樸異構酶", ["Camptothecin_1003", "Topotecan_1808", "topotecan", "Epirubicin_1511"]),
       ("鉑類／抗代謝", ["Cisplatin_1005", "Oxaliplatin_1089", "5-Fluorouracil_1073", "fluorouracil"]),
       ("CDK4/6、PLK1", ["Palbociclib_1054", "BI-2536", "BI-2536_1086"]),
       ("PARP（mCRPC 用藥）", ["Olaparib_1017", "olaparib", "Talazoparib_1259", "Niraparib_1177"]),
       ("AKT／PI3K", ["Ipatasertib_1924", "AZD5363_1916", "Alpelisib_1560", "ZSTK474", "PI-103"]),
       ("EGFR、DNA-PK", ["gefitinib", "erlotinib", "NU7441_1038"]),
       ("AR 路徑", ["abiraterone"]),
       ("HDAC", ["belinostat", "vorinostat", "entinostat", "Vorinostat_1012", "Entinostat_1593"]),
       ("其他", ["bortezomib", "fluvastatin", "simvastatin", "Dactinomycin_1911"])]
DRk = {(r["set"], r["drug"]): r for r in DR}
rows_key = []
for grp, drugs in KEY:
    for dname in drugs:
        for s in ("GDSC2", "CTRP2"):
            r = DRk.get((s, dname))
            if r:
                v = "high-risk 較敏感" if T(r, "consistent_adj") and float(r["tcga_adj_t"]) < 0 else ("high-risk 較抗藥" if T(r, "consistent_adj") else "無一致差異")
                rows_key.append([grp, esc(dname), s, d(r["tcga_cliff"]), p(r["tcga_fdr"]), d(r["val_cliff"]), p(r["val_fdr"]), f'{r["val_n_same_sign"]}/3',
                                 p(r["tcga_adj_fdr"]), p(r["val_adj_fdr"]), v])


def drug_list(s, sens):
    x = [r for r in DR if r["set"] == s and T(r, "consistent_adj") and (float(r["tcga_adj_t"]) < 0) == sens]
    x.sort(key=lambda r: float(r["tcga_cliff"]) * (1 if sens else -1))
    return table(["藥物", "TCGA δ", "Valid. δ", "同向", "校正 GG：TCGA FDR", "校正 GG：Valid. FDR", "未校正也一致"],
                 [[esc(r["drug"]), d(r["tcga_cliff"]), d(r["val_cliff"]), f'{r["val_n_same_sign"]}/3', p(r["tcga_adj_fdr"]), p(r["val_adj_fdr"]),
                   "是" if T(r, "consistent") else "否"] for r in x])


app_drugs = "".join(f'<details><summary><b>{s}</b>：high-risk {"較敏感" if sens else "較抗藥"}（{cnt[s]["sens" if sens else "res"]} 個）</summary>{drug_list(s, sens)}</details>'
                    for s in ("GDSC2", "CTRP2") for sens in (True, False))
CONF = rd(f"{TM}/tm13_set_conflicts.tsv")
conf_txt = "、".join(sorted({r["key"] for r in CONF})) or "無"

# ---------- CMap (tm6)
CM = rd(f"{TM}/tm6_cmap_compounds.tsv")
n_cmp, n_sig = len(CM), sum(1 for _ in open(f"{TM}/tm6_cmap_all.tsv")) - 1
n_c2 = sum(int(r["n_cells_tau90"]) >= 2 for r in CM)
ann = [r for r in CM if r["MOA"] and int(r["n_cells"]) >= 5]
ann.sort(key=lambda r: (-float(r["frac_tau90"]), num(r["best_tau"]) or 0))
rows_cm = [[esc(r["pert"]), esc(r["MOA"]), f'{r["n_cells_tau90"]}/{r["n_cells"]}', t0(r["best_tau"]), t0(r["PC3_tau"]), t0(r["VCAP_tau"]), d(r["median_NCS"])] for r in ann[:20]]
MO = rd(f"{TM}/tm6_cmap_moa_enrichment.tsv")
rows_mo = [[esc(r["moa"]), r["n"], r["n_strong"], p(r["p"]), p(r["fdr"])] for r in MO[:10]]
mo_hsp = next((r for r in MO if r["moa"] == "HSP inhibitor"), None)

# ---------- targets (tm7)
TG = rd(f"{TM}/tm7_targets.tsv")
up = [r for r in TG if T(r, "consistent") and float(r["tcga_logFC"]) > 0]
n_up, n_upd = len(up), sum(int(r["n_drugs"]) > 0 for r in up)
n_dep = sum(num(r["dep_median"]) is not None and float(r["dep_median"]) < -0.5 for r in up)
cand = [r for r in TG if T(r, "candidate")]
n_cand, n_pan = len(cand), sum(T(r, "pan_essential") for r in cand)
cand.sort(key=lambda r: (T(r, "pan_essential"), float(r["dep_median"])))
rows_tg = [[esc(r["gene"]), d(r["tcga_logFC"]), d(r["val_logFC"]), f'{float(r["dep_median"]):.2f}', f'{r["n_dep"]}/5', "是" if T(r, "pan_essential") else "否",
            r["n_approved"], esc(r["strong_drugs"][:110].title())] for r in cand]
SIG = [r for r in TG if T(r, "signature")]
rows_sig = [[esc(r["gene"]), d(r["tcga_logFC"]), "–" if num(r["dep_median"]) is None else f'{float(r["dep_median"]):.2f}', f'{r["n_dep"]}/5' if r["n_dep"] else "–",
             "是" if T(r, "pan_essential") else "否", r["n_drugs"], esc(r["effects"])] for r in SIG]

# ---------- integration (tm10)
RK = rd(f"{TM}/tm10_drug_ranking.tsv")
n3, n2 = sum(r["n_lines"] == "3" for r in RK), sum(r["n_lines"] == "2" for r in RK)


def rk_row(r):
    return [esc(r["name"]), "✓ " + r["pred_sets"] + f'（δ {d(r["pred_cliff"])}）' if T(r, "predicted") else "",
            f'✓ {r["cmap_cells_tau90"]}/{r["cmap_n_cells"]} 株' + (f'；PC3 {t0(r["PC3_tau"])}、VCaP {t0(r["VCAP_tau"])}' if r["PC3_tau"] or r["VCAP_tau"] else "") if T(r, "cmap") else "",
            "✓ " + esc(r["targets"].replace(";", "、")) + ("（皆泛必需）" if T(r, "all_pan_essential") else "") if T(r, "target") else ""]


rows_rk3 = [rk_row(r) for r in RK if r["n_lines"] == "3"]
rows_rk2 = [rk_row(r) for r in RK if r["n_lines"] == "2"]

cohorts = table(["Cohort", "角色", "平台", "表現量尺度（本分析）", "病人數", "High / Low"], [
    ["TCGA-PRAD", "Discovery", "RNA-seq", "log2(TPM+1)", "385", "192 / 193"],
    ["Stockholm", "Validation", "Illumina HT-12 晶片", "發布的 log2 值（未轉換）", "78", "39 / 39"],
    ["CamCaP", "Validation", "Illumina HT-12 晶片", "發布的 log2 值（未轉換）", "90", "45 / 45"],
    ["DKFZ", "Validation", "RNA-seq", "log2(TPM+1)", "82", "41 / 41"],
], num_from=4)

overview = table(["項目", "問的問題", "工具／資料", "腳本"], [
    ["0. 差異表現", "high-risk 與 low-risk 哪些基因表現不同（作為 3、4 的輸入）", "limma-trend", "<code>tm4_de.R</code>"],
    ["1. 治療相關標記", "現有攝護腺癌治療的標的或抗藥標記，兩組是否不同", "單一基因與已發表的基因分數", "<code>tm5_markers.R</code>"],
    ["2. 預測藥物敏感性", "以細胞株藥物反應訓練的模型，預測兩組對哪些藥物較敏感／較抗藥", "oncoPredict 1.2；GDSC2、CTRP2", "<code>tm8_oncopredict.R</code>、<code>tm9_drug_compare.R</code>"],
    ["3. 表現反轉（CMap）", "哪些化合物處理後的表現變化，與 high-risk 的表現模式相反", "signatureSearch 1.26；LINCS（GSE92742）", "<code>tm6_cmap.R</code>"],
    ["4. 可用藥標的", "high-risk 上升的基因中，哪些是攝護腺癌細胞依賴且有藥可用", "DGIdb（GraphQL API）、DepMap 24Q4 CRISPR", "<code>tm7_dgidb.py</code>、<code>tm7_targets.R</code>"],
    ["5. 整合排序", "哪些藥物被多條獨立證據支持", "2、3、4 的交集", "<code>tm10_integrate.R</code>"],
], num_from=99)

CSS = """
:root{--bg:#fbfaf7;--fg:#1f2328;--muted:#5f6670;--line:#e3e0d8;--card:#ffffff;--accent:#2f6f8f;--accent-soft:#e6f0f4;--warn:#9a5b13;--warn-soft:#fbf1e3}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){--bg:#15181c;--fg:#e6e6e3;--muted:#a0a6ad;--line:#2c3137;--card:#1c2025;--accent:#7fb7d1;--accent-soft:#1f2f38;--warn:#e0a85c;--warn-soft:#33281a}}
:root[data-theme="dark"]{--bg:#15181c;--fg:#e6e6e3;--muted:#a0a6ad;--line:#2c3137;--card:#1c2025;--accent:#7fb7d1;--accent-soft:#1f2f38;--warn:#e0a85c;--warn-soft:#33281a}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--fg);font:15px/1.65 -apple-system,"Segoe UI","Noto Sans TC","PingFang TC",sans-serif}
main{max-width:1100px;margin:0 auto;padding:32px 16px 64px}
h1{font-size:1.6rem;margin:0 0 4px}
h2{font-size:1.25rem;margin:44px 0 8px;padding-top:16px;border-top:1px solid var(--line)}
h3{font-size:1.05rem;margin:28px 0 6px}
.sub{color:var(--muted);margin:0 0 20px}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:14px 16px;margin:12px 0}
.note{background:var(--warn-soft);border-left:3px solid var(--warn);padding:10px 14px;border-radius:6px;margin:12px 0}
.kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(190px,1fr));gap:10px;margin:14px 0}
.kpi{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:12px 14px}
.kpi b{display:block;font-size:1.45rem;color:var(--accent);font-variant-numeric:tabular-nums}.kpi span{color:var(--muted);font-size:.85rem}
.tw{overflow-x:auto}
table{border-collapse:collapse;width:100%;font-size:.88rem;margin:8px 0}
th,td{border-bottom:1px solid var(--line);padding:6px 8px;text-align:left;vertical-align:top}
th{color:var(--muted);font-weight:600}td.n,th.n{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}
figure{margin:10px 0;background:#fff;border:1px solid var(--line);border-radius:8px;padding:4px}
figure img{width:100%;height:auto;display:block}
.narrow{max-width:760px}
details{margin:6px 0}summary{cursor:pointer;padding:4px 0}
nav ol{padding-left:20px;margin:0}ul,ol{padding-left:20px}
code{font-family:ui-monospace,Menlo,Consolas,monospace;font-size:.85em;background:var(--accent-soft);padding:1px 5px;border-radius:4px}
"""

doc = f"""<!doctype html>
<html lang="zh-Hant"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Aim 2 Drug Report</title><style>{CSS}</style></head>
<body><main>
<h1>Aim 2 藥物報告：high-risk vs low-risk</h1>
<p class="sub">Non-major risk PRAD biomarker exploration · Aim 2 · 2026-11-13 · 以定版 5 基因 signature 分組，比較治療標記、預測藥物敏感性、表現反轉化合物與可用藥標的</p>

<div class="kpis">
<div class="kpi"><b>CD276、TUBB3</b><span>治療標記中唯二在 high-risk 一致上升（校正 GG 後仍成立）</span></div>
<div class="kpi"><b>{cnt["GDSC2"]["ca"]} / {cnt["CTRP2"]["ca"]}</b><span>校正 GG 後預測反應一致的藥物（GDSC2 {cnt["GDSC2"]["n"]} 藥 / CTRP2 {cnt["CTRP2"]["n"]} 藥）</span></div>
<div class="kpi"><b>Entinostat</b><span>CMap 最一致的反轉化合物（HDAC 抑制劑，10/14 株）</span></div>
<div class="kpi"><b>{n3}</b><span>三條證據都支持的藥物（全為增殖／細胞週期類）</span></div>
</div>

<div class="note"><b>總結：</b>三種方法匯集到的藥物幾乎都是針對增殖／細胞週期的藥物（CDK4/6、PLK1、CHK1／ATR、拓樸異構酶、微管、鉑類）。這與 high-risk 腫瘤增殖較快一致，因此可能只是「長得快的腫瘤對抗增殖藥較敏感」的一般現象，不一定是 high-risk 特有的弱點。所有結果都來自表現量推論；這些 cohort 沒有病人用藥資料，全部屬於假說。</div>

<nav class="card"><b>目錄</b><ol>
<li><a href="#data">病人、分組與資料</a></li>
<li><a href="#overview">分析架構</a></li>
<li><a href="#methods">各項方法</a></li>
<li><a href="#stats">兩組的比較方法</a></li>
<li><a href="#criteria">判斷標準</a></li>
<li><a href="#results">結果</a></li>
<li><a href="#interp">判讀與限制</a></li>
<li><a href="#app">附錄</a></li>
</ol></nav>

<h2 id="data">1. 病人、分組與資料</h2>
<ul>
<li><b>病人：</b>只用 non-major 腫瘤（沒有 NCCN 指引可用之生物標記者），與 signature 研究、Aim 1 相同。</li>
<li><b>分組：</b>定版 TPM 訓練 5 基因 signature（FEN1 +0.533、RPS6KA4 +0.527、PTER −0.400、GHDC −0.377、SLC16A9 −0.314；分數 = Σ 權重 × log2 表現值），每個 cohort 內以中位數切分，分數 &gt; 中位數為 high-risk。分組沿用 <code>results/ml/ml12_scores_all.tsv</code>，沒有重新定義。</li>
<li><b>Cohort：</b>TCGA-PRAD 為 discovery；Stockholm、CamCaP、DKFZ 為 validation。</li>
</ul>
{cohorts}
<ul>
<li><b>表現量資料：</b>與 signature 研究同一套資料與尺度（RNA-seq 為 log2(TPM+1)；晶片用發布的值，不另做轉換）；沒有 z-score。差異表現、標記與 oncoPredict 都用這個尺度。</li>
<li><b>Grade Group（GG）：</b>用於校正分析，GG 1–5 當類別變數（GG ≥ 5 合併），GG 缺值者在校正模型中排除。</li>
</ul>

<h2 id="overview">2. 分析架構</h2>
<p>藥物與 high-risk 的關聯從四個方向看，再整合。2、3、4 使用的資料與假設不同，能互相獨立佐證；1 則直接看現有治療的標記。</p>
{overview}

<h2 id="methods">3. 各項方法</h2>
<h3>3.0 差異表現（作為 CMap 與標的篩選的輸入）</h3>
<ul>
<li>每個 cohort 以 limma-trend 擬合：表現量 ~ 分組 + GG（類別）。RNA-seq 只保留該 cohort 平均 log2 值 &gt; 1 的基因；晶片保留所有基因（發布資料已過濾偵測）。</li>
<li>validation 三個 cohort 的 limma p 值以 signed Stouffer 合併（√n 加權），BH FDR。</li>
<li><b>一致差異基因：</b>TCGA FDR &lt; 0.05 且 validation FDR &lt; 0.05 且方向相同（需在 TCGA 與 ≥ 2 個 validation cohort 都有測到）。</li>
</ul>
<h3>3.1 治療相關標記</h3>
{table(["治療", "標記", "依據"], [
    ["PSMA 標靶（<sup>177</sup>Lu-PSMA-617）", "FOLH1", "PSMA 的基因"],
    ["AR 路徑抑制劑（ARPI）", "AR；AR-output 分數", "AR-output 為 Hieronymus et al., Cancer Cell 2006 的 20 個 AR 下游基因平均 log2 值"],
    ["Taxane（docetaxel、cabazitaxel）抗藥", "TUBB3、ABCB1", "βIII-tubulin 與 P-glycoprotein，文獻上與 taxane 抗藥相關"],
    ["免疫治療", "CD274（PD-L1）、PDCD1（PD-1）、CTLA4、CD276（B7-H3）；IFN-γ 6 基因分數", "IFN-γ 分數為 Ayers et al., JCI 2017（IDO1、CXCL10、CXCL9、HLA-DRA、STAT1、IFNG）平均 log2 值；CD276 為 B7-H3 ADC 的標的"],
], num_from=99)}
<p>這是預先選定的 10 個標記，不是從資料中挑出來的。TIDE 等免疫逃脫分數已在 Aim 1（TME 報告）比較。</p>

<h3>3.2 預測藥物敏感性（oncoPredict）</h3>
<ul>
<li><b>原理：</b>以癌細胞株的基因表現與藥物反應訓練 ridge 回歸模型（每個藥物一個模型），再套用到病人腫瘤的表現量，得到每位病人對每個藥物的<b>預測</b>反應。</li>
<li><b>訓練資料（oncoPredict 官方訓練檔，OSF c6tfx）：</b>
<ul>
<li>GDSC2：805 株細胞株的 RMA log2 表現量；反應 = IC50（官方檔為 ln IC50，依 vignette 取 exp）；{cnt["GDSC2"]["n"]} 個藥物進入比較。</li>
<li>CTRP2：829 株細胞株；官方檔為未取 log 的 TPM，本分析轉為 log2(TPM+1)，與病人 RNA-seq 尺度相同；反應 = AUC；{cnt["CTRP2"]["n"]} 個藥物進入比較。</li>
</ul></li>
<li><b>設定（同 oncoPredict vignette）：</b>batchCorrect = "eb"（以 ComBat 消除細胞株與病人資料間的批次差異，是方法本身的步驟）、powerTransformPhenotype = TRUE、removeLowVaryingGenes = 0.2、minNumSamples = 10、selection = 1。</li>
<li><b>方向：</b>IC50 與 AUC 都是數值越高越抗藥；因此 high-risk 的預測值較低 = high-risk 預測較敏感。</li>
<li><b>執行：</b>每個 cohort × 訓練資料 × 藥物分批，各自為單執行緒行程（共 24 個）。ComBat 與基因過濾是確定性的，分批不影響結果。最早 8 個多執行緒行程使 24 核主機超載，4.8 小時未完成，因此改為此方式。</li>
<li>只保留 3 個 validation cohort 都有預測值的藥物。</li>
</ul>

<h3>3.3 表現反轉（CMap／LINCS）</h3>
<ul>
<li><b>原理：</b>找出處理後會讓細胞的表現變化方向與 high-risk 表現模式<b>相反</b>（把 high-risk 上升的基因壓低、下降的基因拉高）的化合物。</li>
<li><b>查詢：</b>一致差異基因中，依 TCGA t 值取 high-risk 上升前 150 個與下降前 150 個（限 LINCS 參考資料中有的基因，以 Entrez ID 對應）。</li>
<li><b>參考資料：</b>signatureSearchData 的 LINCS 資料庫（GSE92742 level 5 moderated z-score，12,328 個基因 × {n_sig:,} 個化合物–細胞株–劑量 signature，{n_cmp:,} 個化合物）。</li>
<li><b>分數：</b>signatureSearch 1.26 的 gess_lincs（Subramanian et al., Cell 2017 的 weighted connectivity score）：WTCS → 依細胞株與化合物類型標準化為 NCS → tau。<b>tau</b> = 此 signature 的 NCS 在同一細胞株的參考查詢分布中的百分位（−100 至 +100）；tau ≤ −90 表示反轉程度強過 ≥ 90% 的參考查詢。</li>
<li><b>tau 自行計算：</b>signatureSearch 1.26 的 tau 計算有錯（以細胞株群組名稱而非 signature 名稱對應，所有 tau 回傳 NA），本分析以套件相同的公式自行計算；參考查詢少於 500 個的細胞株不計 tau。</li>
<li><b>化合物層級彙整：</b>每個化合物取各細胞株最強（最負）的 tau，計算 tau ≤ −90 的細胞株數，並另列攝護腺癌細胞株 PC3、VCaP 的 tau。</li>
<li><b>MOA 富集：</b>在有 MOA 註解的化合物中，「強反轉」（≥ 2 株 tau ≤ −90，或 PC3／VCaP tau ≤ −90）的化合物是否集中在某些 MOA；超幾何檢定，只測 ≥ 4 個化合物的 MOA，BH FDR。</li>
</ul>

<h3>3.4 可用藥標的（DGIdb × DepMap）</h3>
<ul>
<li><b>基因：</b>high-risk 一致上升的 {n_up} 個基因，加上 5 個 signature 基因。</li>
<li><b>藥物–基因交互作用：</b>DGIdb GraphQL API（每次 50 個基因），記錄藥物是否核准、支持的資料來源數。</li>
<li><b>依賴性：</b>DepMap 24Q4 CRISPR（Chronos gene effect）中有 CRISPR 資料的 5 株攝護腺腺癌細胞株：PC3、VCaP、22Rv1、LNCaP clone FGC、DU145。gene effect &lt; −0.5 視為依賴；取 5 株的中位數。</li>
<li><b>泛必需基因：</b>DepMap CRISPRInferredCommonEssentials；在所有細胞都必需的基因作為藥物標的有毒性疑慮，因此標記出來（不刪除）。</li>
</ul>

<h3>3.5 整合排序</h3>
<p>每個藥物記錄三條獨立證據（藥名轉小寫、去除非英數字元後對應；GDSC2 藥名去除 _編號）：</p>
<ol>
<li><b>預測：</b>oncoPredict 預測 high-risk 較敏感，且校正 GG 後一致（GDSC2 或 CTRP2 任一）。</li>
<li><b>CMap：</b>≥ 2 株 tau ≤ −90，或 PC3／VCaP tau ≤ −90。</li>
<li><b>標的：</b>DGIdb 中作用於候選標的（見判斷標準）的藥物，且該交互作用為核准藥物或有 ≥ 2 個資料來源。</li>
</ol>

<h2 id="stats">4. 兩組的比較方法</h2>
<p>標記（3.1）與預測藥物反應（3.2）用與 Aim 1 相同的方法（<code>tm5_markers.R</code>、<code>tm9_drug_compare.R</code>）；每個 cohort、每個特徵分別計算：</p>
<ol>
<li><b>效果量：Cliff's delta（δ）</b>＝ P(high-risk 的值 &gt; low-risk 的值) − P(high-risk &lt; low-risk)，範圍 −1 到 +1。標記：正值 = high-risk 較高。藥物：負值 = high-risk 預測 IC50／AUC 較低 = 較敏感。一般參考：|δ| ≈ 0.15 小、0.33 中、0.47 大。</li>
<li><b>未校正檢定：</b>Wilcoxon rank-sum 雙尾。</li>
<li><b>校正 GG：</b>rank regression：rank(值) ~ 分組 + GG（類別），取分組係數 p 值。用來判斷差異是否只反映分級。</li>
<li><b>Validation 合併：</b>三個 validation cohort 以 signed Stouffer 合併（每個 cohort 的雙尾 p 轉 z，乘上方向，√n 加權）；validation 效果量為 n 加權平均 δ，並記錄 3 個 cohort 中幾個同向。</li>
<li><b>多重檢定：</b>BH FDR。標記：10 個標記一起校正；藥物：GDSC2、CTRP2 各自校正。TCGA 與 validation、未校正與校正 GG 都分開校正。</li>
</ol>
<p>差異表現（3.0）用 limma 而非 Wilcoxon，因為要對上萬個基因做檢定並借用基因間的變異資訊；validation 合併方式相同。</p>

<h2 id="criteria">5. 判斷標準</h2>
<div class="card">
<ol>
<li><b>一致（consistent）：</b>TCGA FDR &lt; 0.05，<b>且</b> validation 合併 FDR &lt; 0.05，<b>且</b>方向相同。適用於差異基因、標記與預測藥物反應。</li>
<li><b>校正後一致：</b>同樣條件，但用校正 GG 的結果。預測藥物反應以「校正後一致」作為主要標準（整合排序也用它），因為 signature 與 GG 相關，藥物差異若只來自分級就沒有額外意義。</li>
<li><b>CMap 強反轉：</b>tau ≤ −90；化合物層級以「多少株細胞株強反轉」與「攝護腺癌細胞株是否強反轉」判斷。LINCS 的 tau 是相對百分位，不是 p 值，因此 CMap 不做 FDR；以跨細胞株的一致性代替。</li>
<li><b>候選標的：</b>同時符合 (a) high-risk 一致上升，(b) 5 株攝護腺腺癌細胞株的中位數 gene effect &lt; −0.5，(c) 至少一個核准藥物或 ≥ 2 個 DGIdb 來源支持的藥物。泛必需基因另外標記。</li>
<li><b>整合：</b>≥ 2 條證據支持的藥物列為候選；3 條都支持者優先。</li>
</ol>
</div>

<h2 id="results">6. 結果</h2>
<h3>6.0 差異表現</h3>
<p>{n_de:,} 個基因（TCGA 與 ≥ 2 個 validation cohort 都有測到）中，{len(de_c):,} 個一致（high-risk 上升 {de_up}、下降 {de_dn}）。單一 cohort 中 Stockholm 只有 2 個基因 FDR &lt; 0.05，validation 的證據主要來自合併。high-risk 上升的基因中包括多個細胞週期／DNA 複製基因（例如 MCM7、TACC3、UBE2S、PLK1、AURKB、TOP2A），但沒有做富集分析。signature 基因本身因為分組就是用它們算的，必然有差異。</p>

<h3>6.1 治療相關標記</h3>
{table(["治療", "標記", "TCGA δ", "TCGA FDR", "Valid. δ", "Valid. FDR", "同向", "校正 GG：TCGA FDR", "校正 GG：Valid. FDR", "符合條件"], rows_mk, num_from=2)}
<ul>
<li><b>CD276（B7-H3）較高：</b>TCGA δ +0.32、validation +0.41，3/3 同向，校正 GG 後仍成立。B7-H3 是 mCRPC 中 B7-H3 抗體藥物複合體（ADC）臨床試驗的標的。</li>
<li><b>TUBB3 較高：</b>+0.31／+0.37，3/3 同向，校正後仍成立。TUBB3 文獻上與 taxane 抗藥相關，但 oncoPredict 反而預測 high-risk 對 taxane 較敏感（見 6.2），兩者方向相反。</li>
<li><b>AR-output 分數較低：</b>−0.32／−0.19，3/3 同向，但校正 GG 後 validation 不顯著（FDR {p(next(r for r in MK if r["feature"].startswith("AR-output"))["val_adj_fdr"])}）。</li>
<li><b>沒有一致差異：</b>FOLH1（PSMA）、AR、ABCB1、PD-L1、PD-1、CTLA4、IFN-γ 分數。</li>
</ul>
<p><b>圖 1：</b>各 cohort 的 Cliff's delta（實心 = 該 cohort p &lt; 0.05）。</p>
<div class="narrow">{img("tm13_markers.png", "Treatment markers by cohort")}</div>

<h3>6.2 預測藥物敏感性（oncoPredict）</h3>
{table(["訓練資料", "比較的藥物", "一致（未校正）", "一致（校正 GG）", "校正後：high-risk 較敏感", "校正後：high-risk 較抗藥"], rows_cnt)}
<p>一致的藥物比例很高（CTRP2 約 1/3），而且多數是 high-risk 較敏感。這表示差異大多來自一個共同因素，而不是個別藥物的專一效果；最可能的是增殖程度：增殖較快的細胞株在體外通常對細胞毒性藥物較敏感，模型會學到這個關係。</p>
<p><b>重要藥物</b>（δ 負值 = high-risk 預測較敏感）：</p>
{table(["類別", "藥物", "訓練資料", "TCGA δ", "TCGA FDR", "Valid. δ", "Valid. FDR", "同向", "校正 GG：TCGA FDR", "校正 GG：Valid. FDR", "校正後判定"], rows_key, num_from=3)}
<ul>
<li><b>high-risk 預測較敏感：</b>CHK1（AZD7762）、ATR（AZD6738）、拓樸異構酶抑制劑、鉑類、5-FU、palbociclib、vincristine、bortezomib、statin 類。Taxane：GDSC2 的 Docetaxel_1819 與 CTRP2 的 paclitaxel 校正後一致；CTRP2 的 docetaxel 只有未校正一致；GDSC2 的 Docetaxel_1007、Paclitaxel_1080 在 validation 不顯著。</li>
<li><b>high-risk 預測較抗藥：</b>EGFR 抑制劑（gefitinib、erlotinib）、PI3K 抑制劑（ZSTK474、PI-103）、DNA-PK 抑制劑 NU7441。</li>
<li><b>沒有一致差異：</b>PARP 抑制劑（olaparib、talazoparib、niraparib）、AKT 抑制劑（ipatasertib、capivasertib／AZD5363）、abiraterone。</li>
<li><b>兩個訓練資料方向相反：</b>{esc(conf_txt)}（PLK1 抑制劑；CTRP2 預測 high-risk 較敏感，GDSC2 預測較抗藥）。整合排序中 BI-2536 的「預測」證據只來自 CTRP2，判讀時要注意。</li>
</ul>
<p><b>圖 2：</b>每個藥物在 TCGA（橫軸）與 validation（縱軸）的 Cliff's delta；紅 = 校正後一致且 high-risk 較敏感，藍 = 較抗藥。</p>
{img("tm13_oncopredict.png", "oncoPredict TCGA vs validation Cliff's delta")}

<h3>6.3 表現反轉（CMap／LINCS）</h3>
<p>{n_cmp:,} 個化合物中，{n_c2} 個在 ≥ 2 株細胞株 tau ≤ −90。下表為有 MOA 註解、在 ≥ 5 株細胞株測過的化合物中，強反轉比例最高的 20 個：</p>
{table(["化合物", "MOA", "tau ≤ −90 的細胞株", "最強 tau", "PC3 tau", "VCaP tau", "NCS 中位數"], rows_cm, num_from=2)}
<ul>
<li><b>Entinostat（HDAC 抑制劑）最一致：</b>14 株中 10 株 tau ≤ −90，攝護腺癌株 PC3 −99、VCaP −98。其他 HDAC 抑制劑（tacedinaline、tubastatin-A）也反覆出現。</li>
<li><b>HSP90 抑制劑：</b>NVP-AUY922 7/13；圖 3 中沒有 MOA 註解的 BIIB-021 與 tanespimycin 也是 HSP90 抑制劑。但「HSP inhibitor」MOA 整體富集不顯著（FDR {p(mo_hsp["fdr"]) if mo_hsp else "–"}）。</li>
<li><b>與 oncoPredict 對不上：</b>oncoPredict 中的 HDAC 抑制劑大多沒有一致差異（entinostat、vorinostat 都不一致；只有 CTRP2 的 belinostat 一致）。</li>
</ul>
<p><b>MOA 富集</b>（前 10 個；只有第一個 FDR &lt; 0.05）：</p>
{table(["MOA", "化合物數", "強反轉數", "p", "FDR"], rows_mo)}
<p>PI3K 抑制劑在 CMap 有反轉傾向（未達 FDR），但 oncoPredict 預測 high-risk 對 PI3K 抑制劑較抗藥，兩者方向不同。</p>
<p><b>圖 3：</b>≥ 5 株細胞株測過的化合物中，強反轉比例最高的 25 個（數字 = tau ≤ −90 株數 / 測過株數）。</p>
<div class="narrow">{img("tm13_cmap.png", "Top CMap reversing compounds")}</div>

<h3>6.4 可用藥標的（DGIdb × DepMap）</h3>
<p>high-risk 一致上升的 {n_up} 個基因中，{n_upd} 個在 DGIdb 有藥物交互作用，{n_dep} 個是攝護腺癌細胞株的依賴基因。三個條件都符合的候選標的共 {n_cand} 個，其中 {n_pan} 個是泛必需基因（例如核糖體、蛋白酶體、PLK1、AURKB、TOP2A）。下表先列非泛必需的 {n_cand - n_pan} 個：</p>
{table(["基因", "TCGA log2FC", "Valid. log2FC", "DepMap 中位數", "依賴株數", "泛必需", "核准藥物數", "核准或 ≥ 2 來源的藥物（節錄）"], rows_tg[:n_cand - n_pan])}
<details><summary>泛必需的 {n_pan} 個候選標的</summary>{table(["基因", "TCGA log2FC", "Valid. log2FC", "DepMap 中位數", "依賴株數", "泛必需", "核准藥物數", "核准或 ≥ 2 來源的藥物（節錄）"], rows_tg[n_cand - n_pan:])}</details>
<p><b>Signature 基因本身：</b></p>
{table(["基因", "TCGA log2FC", "DepMap 中位數", "依賴株數", "泛必需", "DGIdb 藥物數", "各株 gene effect"], rows_sig)}
<ul>
<li><b>FEN1：</b>5 株中 4 株依賴（中位數 −0.57），但屬泛必需基因；DGIdb 列出的 FEN1 藥物（如 suramin、mitoxantrone、doxycycline）不是專一的 FEN1 抑制劑，專一抑制劑仍在臨床前。</li>
<li><b>RPS6KA4：</b>攝護腺癌株不依賴（中位數 −0.19）。</li>
<li><b>DGIdb 的連結有雜訊：</b>例如 dabrafenib–SMARCA4、ataluren–核糖體蛋白；本分析沒有手動剔除，候選標的的藥物清單只能當線索。</li>
</ul>
<p><b>圖 4：</b>high-risk 上升基因的 TCGA log2FC 與 DepMap 依賴性（虛線 = −0.5）。</p>
{img("tm13_targets.png", "Up-regulated genes vs DepMap dependency")}

<h3>6.5 整合排序</h3>
<p>{n3} 個藥物三條證據都支持，{n2} 個有兩條：</p>
{table(["藥物", "預測（oncoPredict，校正後一致、較敏感）", "CMap 強反轉", "DGIdb 候選標的"], rows_rk3, num_from=99)}
<ul>
<li>Dactinomycin（RNA 聚合酶抑制）、palbociclib（CDK4/6）、vincristine（微管）、BI-2536（PLK1）、PHA-793887（CDK）全部屬於增殖／細胞週期類。</li>
<li>BI-2536 的預測證據只來自 CTRP2；GDSC2 預測方向相反（6.2）。Dactinomycin 的標的證據來自 TOP2A，是 DGIdb 的間接連結，而且 TOP2A 是泛必需基因。</li>
</ul>
<details><summary>兩條證據支持的 {n2} 個藥物</summary>{table(["藥物", "預測", "CMap", "標的"], rows_rk2, num_from=99)}</details>

<h2 id="interp">7. 判讀與限制</h2>
<h3>判讀</h3>
<ol>
<li><b>主題是增殖／細胞週期。</b>預測、CMap 與標的三條證據匯集到 CDK4/6、PLK1、Aurora、CHK1／ATR、拓樸異構酶、微管與鉑類。這與 signature 含 FEN1、high-risk 上升基因中有多個細胞週期／DNA 複製基因一致。最簡單的解釋是 high-risk 腫瘤增殖較快，因此模型預測它對抗增殖藥物較敏感；這不等於 high-risk 有特別的弱點，也不代表臨床上這些藥物會對 high-risk 局部腫瘤有效。</li>
<li><b>最值得追的兩個標記：</b>CD276（B7-H3）上升與 TUBB3 上升，兩者都在 3 個 validation cohort 同向，且校正 GG 後仍成立。B7-H3 上升可對應目前 mCRPC 的 B7-H3 ADC 試驗；TUBB3 上升提示 taxane 抗藥的可能，但與 oncoPredict 的 taxane 預測相反，目前無法判斷哪一個對。</li>
<li><b>現有 mCRPC 用藥：</b>PSMA（FOLH1）、AR 本身、PARP 抑制劑、AKT 抑制劑的預測都沒有一致差異；AR-output 分數較低，但校正 GG 後不穩定。</li>
<li><b>HDAC 抑制劑只有 CMap 支持。</b>Entinostat 的反轉跨細胞株非常一致（含 PC3、VCaP），但 oncoPredict 不支持，MOA 富集也未達顯著。</li>
</ol>
<h3>限制</h3>
<ul>
<li><b>沒有病人用藥資料：</b>這些 cohort 都是根除性攝護腺切除的病人，沒有化療、ARPI 或 PSMA 治療的反應資料，所有結果都無法以病人療效驗證。</li>
<li><b>oncoPredict 是細胞株模型的外推：</b>訓練資料多為非攝護腺癌細胞株，而且是體外單一藥物反應；預測值只適合比較兩組的相對差異，不是實際的 IC50。晶片 cohort 的表現量尺度與細胞株不同，雖經 ComBat 處理，仍可能有殘留差異。</li>
<li><b>CMap 的限制：</b>LINCS 只量 978 個標誌基因（其餘為推算），細胞株多不是攝護腺；處理時間與劑量固定；反轉表現量不等於療效。</li>
<li><b>DGIdb 交互作用品質不一：</b>整合多個來源資料庫，證據強度差異大，有明顯雜訊。DepMap 只有 5 株攝護腺腺癌細胞株，其中 PC3、DU145 為 AR 陰性。</li>
<li><b>以中位數切分：</b>兩組的差異多為小到中等效果（|δ| 0.15–0.45）。</li>
</ul>

<h2 id="app">附錄：oncoPredict 校正 GG 後一致的全部藥物</h2>
<p>δ 負值 = high-risk 預測較敏感。點擊展開。</p>
{app_drugs}
<p class="sub" style="margin-top:28px">檔案：<code>results/tme/tm4_de_summary.tsv</code>、<code>tm5_markers.tsv</code>、<code>tm6_cmap_compounds.tsv</code>、<code>tm6_cmap_moa_enrichment.tsv</code>、<code>tm7_targets.tsv</code>、<code>tm7_dgidb.tsv</code>、<code>tm9_drug_summary.tsv</code>、<code>tm10_drug_ranking.tsv</code>、<code>tm13_set_conflicts.tsv</code>；oncoPredict 原始預測 <code>results/tme/oncopredict/</code>；圖 <code>figures/tme/tm13_*.png</code>（<code>scripts/tm13_drug_figures.R</code>）；本報告由 <code>scripts/tm14_build_drug_report.py</code> 產生。</p>
</main></body></html>
"""
with open(OUT, "w") as f:
    f.write(doc)
print(OUT, len(doc) // 1024, "KB")
```

### `scripts/cl1_ccle_prostate_score.R`

*44 lines.*


```r
#!/usr/bin/env Rscript
# Side branch (user request 2026-11-17): locked 5-gene signature score in the CCLE / DepMap prostate cell lines, to choose cell lines for
# validation experiments. Expression = DepMap 24Q4 OmicsExpressionProteinCodingGenesTPMLogp1 (log2(TPM + 1), not batch corrected; same
# scale as the TCGA training data); score = sum(locked weight x log2(TPM + 1)) (ml7 TPM10 lock, unchanged).
# Groups (user's choices): median of the 6 prostate ADENOCARCINOMA lines splits high-score (> median) and low-score; the non-cancerous
# prostate lines are a separate control group (grey); NCI-H660 (small cell / neuroendocrine) is neither and is listed but not plotted.
# The TCGA training cut (0.29) is shown for reference only: every prostate line lies above it.
# Output: results/ccle/cl1_prostate_scores.tsv, figures/ccle/cl1_prostate_barplot.png.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
R <- "/mnt/raid5/martinliu/PRAD"; DM <- file.path(R, "data/raw/depmap_24q4"); OUT <- file.path(R, "results/ccle"); FG <- file.path(R, "figures/ccle")
dir.create(OUT, showWarnings = FALSE); dir.create(FG, showWarnings = FALSE)
lk <- readRDS(file.path(R, "results/ml/ml7_LOCKED_tpm_signature_tpm10.rds")); g <- lk$genes$gene; w <- setNames(lk$genes$weight, g)
md <- fread(file.path(DM, "Model.csv"))[OncotreeLineage == "Prostate", .(ModelID, CellLineName, OncotreePrimaryDisease, OncotreeSubtype, PrimaryOrMetastasis, SampleCollectionSite)]
f <- file.path(DM, "OmicsExpressionProteinCodingGenesTPMLogp1.csv"); hdr <- names(fread(f, nrows = 0))
ref <- c("AR", "KLK3")  # reference only (AR status / luminal identity of each line), not part of the score
x <- fread(f, select = c(1, match(c(g, ref), sub(" \\(.*", "", hdr)))); setnames(x, c("ModelID", g, ref))
x[, score := as.vector(as.matrix(.SD) %*% w[g]), .SDcols = g]
d <- merge(md, x, by = "ModelID", all.x = TRUE)
d[, type := fifelse(OncotreePrimaryDisease == "Prostate Adenocarcinoma", "Adenocarcinoma", fifelse(OncotreePrimaryDisease == "Non-Cancerous", "Non-cancerous", "Other"))]
cut <- median(d[type == "Adenocarcinoma" & !is.na(score), score])
d[, group := fifelse(is.na(score), "No expression data", fifelse(type == "Adenocarcinoma", fifelse(score > cut, "High-score", "Low-score"),
                     fifelse(type == "Non-cancerous", "Non-cancerous control", "Not grouped (neuroendocrine / small cell)")))]
for (k in g) d[, paste0("contrib_", k) := w[k] * get(k)]
setorder(d, -score)
fwrite(d, file.path(OUT, "cl1_prostate_scores.tsv"), sep = "\t")
p <- d[group %in% c("High-score", "Low-score", "Non-cancerous control")]
p[, `:=`(lab = factor(CellLineName, rev(p$CellLineName)), group = factor(group, c("High-score", "Low-score", "Non-cancerous control")))]
g1 <- ggplot(p, aes(score, lab, fill = group)) + geom_col(width = 0.72) +
    geom_text(aes(label = sprintf("%.2f", score)), hjust = -0.15, size = 3.3) +
    geom_vline(xintercept = cut, linetype = 2, colour = "grey25") +
    annotate("label", x = cut, y = nrow(p) + 0.6, label = sprintf("adenocarcinoma median %.2f", cut), size = 3, fill = "white") +
    geom_vline(xintercept = lk$tcga_median_cut, linetype = 3, colour = "grey55") +
    annotate("text", x = lk$tcga_median_cut, y = 0.45, label = sprintf("TCGA training cut %.2f", lk$tcga_median_cut), hjust = -0.05, size = 2.8, colour = "grey40") +
    scale_fill_manual(values = c(`High-score` = "#c0392b", `Low-score` = "#2166ac", `Non-cancerous control` = "#9e9e9e"), name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.12))) + coord_cartesian(ylim = c(0.5, nrow(p) + 0.9), clip = "off") +
    labs(x = "5-gene signature score (sum of locked weights x log2(TPM + 1), DepMap 24Q4)", y = NULL,
         title = "Prostate cell lines (CCLE / DepMap): 5-gene signature score",
         subtitle = "For choosing cell lines for validation experiments. High/low = split at the median of the 6 adenocarcinoma lines;\nnon-cancerous prostate lines = control (grey). Every line scores above the TCGA tumour cut (cell lines are highly proliferative).") +
    theme_bw(11) + theme(legend.position = "top", plot.title = element_text(face = "bold"), plot.subtitle = element_text(size = 9, colour = "grey30"),
                         plot.title.position = "plot")
ggsave(file.path(FG, "cl1_prostate_barplot.png"), g1, width = 8.6, height = 6, dpi = 200)
options(width = 200); cat(sprintf("adenocarcinoma median cut %.3f; TCGA cut %.3f\n", cut, lk$tcga_median_cut))
print(d[, .(CellLineName, type, group, score = round(score, 2), PTER, SLC16A9, FEN1, GHDC, RPS6KA4, AR, KLK3, SampleCollectionSite)], digits = 3)
```

### `scripts/cl2_build_page.py`

*51 lines.*


```python
#!/usr/bin/env python3
"""Side branch page: 5-gene signature score of the CCLE / DepMap prostate cell lines (cl1), for choosing validation cell lines.
Output: non-major-risk-PRAD/branch_CCLE/report_CCLE_prostate_celllines.html."""
import base64, csv, re

R = "/mnt/raid5/martinliu/PRAD"
OUT = f"{R}/non-major-risk-PRAD/branch_CCLE/report_CCLE_prostate_celllines.html"
CSS = re.search(r"<style>.*?</style>", open(f"{R}/non-major-risk-PRAD/research_log.html").read(), re.S).group(0)
CSS = CSS.replace("</style>", "figure{margin:10px 0;background:#fff;border:1px solid var(--line);border-radius:8px;padding:4px}figure img{width:100%;height:auto;display:block}</style>")
d = list(csv.DictReader(open(f"{R}/results/ccle/cl1_prostate_scores.tsv"), delimiter="\t"))
G = ["PTER", "SLC16A9", "FEN1", "GHDC", "RPS6KA4"]
W = {"PTER": -0.400, "SLC16A9": -0.314, "FEN1": +0.533, "GHDC": -0.377, "RPS6KA4": +0.527}
f2 = lambda x: "" if x in ("", "NA") else f"{float(x):.2f}"
ZH = {"High-score": "<b style='color:#c0392b'>High-score</b>", "Low-score": "<b style='color:#2166ac'>Low-score</b>", "Non-cancerous control": "非癌對照",
      "Not grouped (neuroendocrine / small cell)": "未分組（神經內分泌／小細胞癌）", "No expression data": "無表現量資料"}
rows = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in [r["CellLineName"], r["OncotreeSubtype"], r["SampleCollectionSite"], ZH[r["group"]], f2(r["score"])]
               + [f2(r[k]) for k in G] + [f2(r["AR"]), f2(r["KLK3"])]) + "</tr>" for r in d)
head = "".join(f"<th>{c}</th>" for c in ["細胞株", "類型", "取樣部位", "分組", "分數"] + [f"{k}<br>({W[k]:+.3f})" for k in G] + ["AR", "KLK3"])
img = base64.b64encode(open(f"{R}/figures/ccle/cl1_prostate_barplot.png", "rb").read()).decode()
cut = sorted(float(r["score"]) for r in d if r["group"] in ("High-score", "Low-score"))
med = (cut[2] + cut[3]) / 2
html = f"""<!doctype html><html lang="zh-Hant"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>CCLE Prostate Cell Lines</title>{CSS}</head><body><main>
<h1>支線：CCLE 攝護腺細胞株的 5 基因 signature 分數</h1>
<p class="sub">Non-major risk PRAD · 2026-11-17 · <b>用途：挑選驗證實驗用的細胞株</b></p>
<div class="note"><b>附註：</b>本頁的 high-score／low-score 只用來挑選驗證實驗用的細胞株，是細胞株之間的相對排序，不代表這些細胞株屬於病人的 high-risk 或 low-risk 群組。所有攝護腺細胞株的分數都高於 TCGA 腫瘤的切點（0.29），反映細胞株普遍增殖快。</div>
<h2>方法</h2>
<ul>
<li>表現量：DepMap 24Q4 <code>OmicsExpressionProteinCodingGenesTPMLogp1.csv</code>（log2(TPM + 1)，未做 batch correction；與 TCGA 訓練資料相同尺度）。</li>
<li>分數：已鎖定的 5 基因權重 × log2(TPM + 1) 加總（不重新訓練）。</li>
<li>分組（使用者指定）：以 6 株攝護腺腺癌細胞株的中位數（{med:.2f}）分 high-score 與 low-score；非癌的攝護腺細胞株另成對照組（灰色）。NCI-H660（小細胞／神經內分泌癌）不屬於兩者，只列在表中。PWR-1E 與 LASCPC-01 在 DepMap 沒有表現量資料。</li>
<li>AR、KLK3 只作參考（細胞株的 AR 狀態），不參與分數。</li>
</ul>
<figure><img src="data:image/png;base64,{img}" alt="Barplot"></figure>
<h2>各細胞株</h2>
<p>基因欄為 log2(TPM + 1)，括號內為鎖定權重。</p>
<div class="tw"><table><tr>{head}</tr>{rows}</table></div>
<h2>挑選時的注意事項</h2>
<ul>
<li><b>MDA PCa 2b（3.18）與 22Rv1（3.03）只差 0.15</b>，最靠近切點；若要對比明顯，可選兩端的細胞株（high：PC-3 4.94、VCaP 4.43；low：LNCaP 2.36、DU 145 2.79）。</li>
<li><b>PC-3 的高分主要來自 GHDC 幾乎不表現</b>（log2(TPM + 1) 0.03；GHDC 權重為負），其餘基因與其他株相近。</li>
<li><b>AR 狀態兩組都有：</b>high-score 中 PC-3 為 AR 陰性、VCaP 與 MDA PCa 2b 為 AR 陽性；low-score 中 DU 145 為 AR 陰性、22Rv1 與 LNCaP 為 AR 陽性（依本表 AR／KLK3 表現量）。可以選 AR 狀態相同的一對來比較（例如 VCaP vs LNCaP、PC-3 vs DU 145）。</li>
<li>非癌對照（BPH-1、P4E6、WPE1-NA22、Shmac 4/5、PrEC LH）的分數分布在 0.90–2.91，與 low-score 腺癌株重疊。</li>
<li>本研究的族群是 non-major（沒有 NCCN 可用藥的基因變異）；這些細胞株的 HRR／MMR／MSI 狀態在本頁<b>沒有檢查</b>，挑選前應確認。</li>
<li>依 DepMap 的取樣部位，腺癌株多數來自轉移灶（PC-3、VCaP、MDA PCa 2b 為骨，LNCaP 為淋巴結，DU 145 為中樞神經），只有 22Rv1 標為 prostate。</li>
</ul>
<p class="sub">程式：<code>scripts/cl1_ccle_prostate_score.R</code>、<code>scripts/cl2_build_page.py</code>；結果 <code>results/ccle/cl1_prostate_scores.tsv</code>；圖 <code>figures/ccle/cl1_prostate_barplot.png</code>。</p>
</main></body></html>"""
open(OUT, "w").write(html)
print(OUT, len(html))
```

### `scripts/cl3_celline_drug_check.R`

*61 lines.*


```r
#!/usr/bin/env Rscript
# CCLE side branch, step 2 (user request 2026-11-17): do the prostate cell lines respond to the main-line candidate drugs (dr5, 15 drugs)
# as expected, i.e. high-score lines MORE sensitive than low-score lines? Uses MEASURED responses (no predictions):
#   GDSC2: ln IC50 (uM) as distributed in the oncoPredict training file (GDSC2_Res.rds; rows COSMIC_<id>), shown as IC50 = exp();
#   CTRP2: AUC as distributed (CTRP2_Res.rds; rows RRID). CTRP does not provide IC50 in this file; AUC is the measure CTRP reports.
# Each candidate is looked up in both screens (by its own dataset name and its display name). Cell lines: groups from cl1 (adenocarcinoma
# median split; non-cancerous = control); NCI-H660 (not grouped) and lines without a measured value for a drug are left out of that drug
# (no imputation). Lines are matched by COSMIC ID (GDSC) and RRID (CTRP) from DepMap Model.csv.
# Per drug and screen: values per line; "expected" = high-score median < low-score median (lower IC50 / AUC = more sensitive); share of
# high-low pairs in the expected order (= (1 - Cliff's delta) / 2). With 2-3 lines per group no test can reach p < 0.05 (smallest exact
# Wilcoxon p for 2 vs 3 = 0.2), so no p-values are given.
# Output: results/ccle/cl3_drug_values.tsv, cl3_drug_summary.tsv, figures/ccle/cl3_drug_check.png.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
R <- "/mnt/raid5/martinliu/PRAD"; TR <- file.path(R, "data/raw/oncopredict/DataFiles/DataFiles/Training Data")
sc <- fread(file.path(R, "results/ccle/cl1_prostate_scores.tsv"))
md <- fread(file.path(R, "data/raw/depmap_24q4/Model.csv"))[, .(ModelID, RRID, COSMICID)]
sc <- merge(sc, md, by = "ModelID")
sc[, grp := fifelse(group %in% c("High-score", "Low-score"), group, fifelse(type == "Non-cancerous", "Non-cancerous control", NA_character_))]
sc <- sc[!is.na(grp)]
res <- list(GDSC2 = readRDS(file.path(TR, "GDSC2_Res.rds")), CTRP2 = readRDS(file.path(TR, "CTRP2_Res.rds")))
rid <- list(GDSC2 = paste0("COSMIC_", sc$COSMICID), CTRP2 = sc$RRID)
cand <- fread(file.path(R, "results/drug/dr5_core_drugs.tsv"))
nm <- function(x) gsub("[^a-z0-9]", "", tolower(sub("_[0-9]+$", "", x)))
v <- rbindlist(lapply(seq_len(nrow(cand)), function(i) rbindlist(lapply(names(res), function(s) {
    keys <- unique(nm(c(cand$drug[i], cand$display[i])))
    cols <- colnames(res[[s]])[nm(colnames(res[[s]])) %in% keys]
    rbindlist(lapply(cols, function(cn) { ok <- rid[[s]] %in% rownames(res[[s]])
        val <- rep(NA_real_, nrow(sc)); val[ok] <- res[[s]][rid[[s]][ok], cn]
        data.table(rank = cand$rank[i], drug = cand$display[i], screen = s, screen_drug = cn, CellLineName = sc$CellLineName, grp = sc$grp,
                   score = sc$score, value = if (s == "GDSC2") exp(val) else val) })) }))))
v <- v[!is.na(value)]
fwrite(v, file.path(R, "results/ccle/cl3_drug_values.tsv"), sep = "\t")
cl <- function(x, y) { if (!length(x) || !length(y)) return(NA_real_); mean(outer(x, y, "<")) + 0.5 * mean(outer(x, y, "==")) }
sm <- v[, { h <- value[grp == "High-score"]; l <- value[grp == "Low-score"]; cc <- value[grp == "Non-cancerous control"]
    .(n_high = length(h), n_low = length(l), n_ctrl = length(cc), high_lines = paste(CellLineName[grp == "High-score"], collapse = ", "),
      low_lines = paste(CellLineName[grp == "Low-score"], collapse = ", "), med_high = median(h), med_low = median(l), med_ctrl = if (length(cc)) median(cc) else NA_real_,
      pairs_expected = cl(h, l), expected = if (length(h) && length(l)) median(h) < median(l) else NA,
      most_sensitive = CellLineName[which.min(value)]) }, by = .(rank, drug, screen, screen_drug)]
sm[, unit := fifelse(screen == "GDSC2", "IC50 (uM)", "AUC")]
setorder(sm, rank, screen)
fwrite(sm, file.path(R, "results/ccle/cl3_drug_summary.tsv"), sep = "\t")
## figure: one panel per drug x screen, measured value per line (log10 IC50 for GDSC2), coloured by group
v[, panel := sprintf("%d. %s\n%s %s", rank, drug, screen, fifelse(screen == "GDSC2", sub(".*_", "id ", screen_drug), ""))]
v[, panel := factor(panel, unique(v[order(rank, screen, screen_drug), panel]))]
v[, grp := factor(grp, c("High-score", "Low-score", "Non-cancerous control"))]
v[, y := fifelse(screen == "GDSC2", log10(value), value)]
p <- ggplot(v, aes(reorder(CellLineName, -score), y, fill = grp)) + geom_point(shape = 21, size = 3.2, colour = "grey20") +
    facet_wrap(~ panel, scales = "free", ncol = 5) +  # free x: a line without a measured value is not shown in that panel
    scale_fill_manual(values = c(`High-score` = "#c0392b", `Low-score` = "#2166ac", `Non-cancerous control` = "#9e9e9e"), name = NULL, drop = FALSE) +
    labs(x = "Cell lines (ordered by signature score, high to low)", y = "Measured response: GDSC2 log10 IC50 (uM) / CTRP2 AUC  (lower = more sensitive)",
         title = "Measured response of prostate cell lines to the candidate drugs",
         subtitle = "Only cell lines with a measured value for that drug are shown. Expected: red points lower than blue points.") +
    theme_bw(9) + theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 7), legend.position = "top", strip.text = element_text(size = 7.5),
                        plot.title = element_text(face = "bold"))
np <- uniqueN(v$panel)
ggsave(file.path(R, "figures/ccle/cl3_drug_check.png"), p, width = 13, height = 2.2 + 2.3 * ceiling(np / 5), dpi = 170)
options(width = 230)
print(sm[, .(rank, drug, screen, screen_drug, n_high, n_low, n_ctrl, med_high = signif(med_high, 3), med_low = signif(med_low, 3), med_ctrl = signif(med_ctrl, 3),
             pairs = round(pairs_expected, 2), expected, most_sensitive, high_lines, low_lines)])
cat(sprintf("drug x screen entries with both groups: %d; expected direction: %d\n", sm[!is.na(expected), .N], sm[expected == TRUE, .N]))
```

### `scripts/cl4_build_drug_page.py`

*55 lines.*


```python
#!/usr/bin/env python3
"""CCLE side branch, step 2 page: measured GDSC2 / CTRP2 response of the prostate cell lines to the main-line candidate drugs (cl3).
Separate page (the step-1 page is kept unchanged). Output: non-major-risk-PRAD/branch_CCLE/report_CCLE_drug_check.html."""
import base64, csv, re

R = "/mnt/raid5/martinliu/PRAD"
OUT = f"{R}/non-major-risk-PRAD/branch_CCLE/report_CCLE_drug_check.html"
CSS = re.search(r"<style>.*?</style>", open(f"{R}/non-major-risk-PRAD/research_log.html").read(), re.S).group(0)
CSS = CSS.replace("</style>", "figure{margin:10px 0;background:#fff;border:1px solid var(--line);border-radius:8px;padding:4px}figure img{width:100%;height:auto;display:block}</style>")
sm = list(csv.DictReader(open(f"{R}/results/ccle/cl3_drug_summary.tsv"), delimiter="\t"))
val = list(csv.DictReader(open(f"{R}/results/ccle/cl3_drug_values.tsv"), delimiter="\t"))
LINES = ["PC-3", "VCaP", "22Rv1", "DU 145", "LNCaP clone FGC", "BPH-1", "PWR-1E"]
fmt = lambda s, x: "" if x in ("", "NA") else (f"{float(x):.3g}" if s == "GDSC2" else f"{float(x):.2f}")
vv = {(r["screen_drug"], r["CellLineName"]): r["value"] for r in val}
head = "".join(f"<th>{c}</th>" for c in ["排名", "藥物", "資料庫", "單位"] + [f"<span style='color:{c}'>{l}</span>" for l, c in
               zip(LINES, ["#c0392b", "#c0392b", "#2166ac", "#2166ac", "#2166ac", "#777", "#777"])] + ["high 中位數", "low 中位數", "high 較敏感的配對比例", "符合預期（中位數）"])
rows = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in [r["rank"], f'<b>{r["drug"]}</b>', r["screen"] + ("" if r["screen"] == "CTRP2" else " " + r["screen_drug"].split("_")[-1]), r["unit"]]
               + [fmt(r["screen"], vv.get((r["screen_drug"], l), "")) for l in LINES]
               + [fmt(r["screen"], r["med_high"]), fmt(r["screen"], r["med_low"]), f'{float(r["pairs_expected"]):.2f}', "是" if r["expected"] == "TRUE" else "<b>否</b>"]) + "</tr>" for r in sm)
n = sum(1 for r in sm if r["expected"] in ("TRUE", "FALSE")); ne = sum(1 for r in sm if r["expected"] == "TRUE")
img = base64.b64encode(open(f"{R}/figures/ccle/cl3_drug_check.png", "rb").read()).decode()
html = f"""<!doctype html><html lang="zh-Hant"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>CCLE Drug Check</title>{CSS}</head><body><main>
<h1>支線：攝護腺細胞株對候選藥物的實測反應是否符合預期</h1>
<p class="sub">Non-major risk PRAD · CCLE 支線第 2 步 · 2026-11-17 · 候選藥物 = 主線第七版第 7 節的 15 個藥物</p>
<div class="kpis">
<div class="kpi"><b>{ne} / {n}</b><span>藥物 × 資料庫組合中，high-score 株中位數較敏感（符合預期）</span></div>
<div class="kpi"><b>2 vs 3</b><span>有實測值的 high-score 株（PC-3、VCaP）vs low-score 株（22Rv1、DU 145、LNCaP）</span></div>
<div class="kpi"><b>15 / 19</b><span>PC-3 是腺癌株中最抗藥的一株</span></div>
<div class="kpi"><b>7 / 19</b><span>VCaP 比所有 low-score 株都敏感</span></div>
</div>
<h2>方法</h2>
<ul>
<li><b>實測值（不是預測值）：</b>GDSC2 的 IC50（oncoPredict 訓練檔 GDSC2_Res.rds 的 ln IC50 轉回 µM）；CTRP2 的 AUC（CTRP2_Res.rds；這個檔沒有 IC50，CTRP 報告的指標是 AUC）。兩者都是越低越敏感。</li>
<li><b>藥物：</b>15 個候選藥物在兩個資料庫都查（依各自的藥名），有就列出；同一藥物在 GDSC2 有兩個 ID（docetaxel 1007／1819）則兩個都列。BRD-K30748066 在這些細胞株沒有實測值，未列。</li>
<li><b>細胞株：</b>分組沿用第 1 步（6 株腺癌中位數）。沒有實測值的細胞株不放入該藥物的分析，不做補值：MDA PCa 2b（high-score）兩個資料庫都沒有；非癌對照只有 BPH-1、PWR-1E 在 GDSC2 有值（PWR-1E 沒有表現量，所以沒有分數，但屬於非癌對照）；NCI-H660 未分組，不列入。各藥物的缺值見下表空格。</li>
<li><b>判斷：</b>「符合預期」= high-score 株的中位數低於 low-score 株；「high 較敏感的配對比例」= 所有 high–low 配對中 high 較敏感的比例。每組只有 2–3 株，任何檢定都不可能達到 p &lt; 0.05（2 vs 3 的精確 Wilcoxon 最小 p = 0.2），所以只做描述，不給 p 值。</li>
</ul>
<h2>結果</h2>
<figure><img src="data:image/png;base64,{img}" alt="Measured response"></figure>
<div class="tw"><table><tr>{head}</tr>{rows}</table></div>
<h2>判讀</h2>
<ul>
<li><b>大致不符合預期：</b>{n} 個藥物 × 資料庫組合中只有 {ne} 個是 high-score 株較敏感（WIKI4、SB-225002、necrostatin-1、CTRP2 dinaciclib、linifanib），而且差距多半很小。</li>
<li><b>主要原因是 PC-3：</b>PC-3（分數最高）在 19 個組合中有 15 個是腺癌株裡最抗藥的；它在第 1 步的高分主要來自 GHDC 幾乎不表現，而不是增殖相關基因。</li>
<li><b>VCaP 則常是最敏感的：</b>19 個組合中有 7 個 VCaP 比 3 株 low-score 都敏感（例如 GDSC2 vincristine、leptomycin B、BI 2536、dinaciclib、GDSC2 docetaxel 1819）。也就是說，兩株 high-score 細胞株方向相反，分組結論取決於選哪一株。</li>
<li><b>非癌對照</b>（BPH-1、PWR-1E）在 docetaxel、paclitaxel 上比腺癌株更敏感，與這些藥物作用在快速分裂細胞一致，不支持「high-score 腺癌株特別敏感」。</li>
<li>主線的預期是由病人腫瘤的預測值推得；這裡的實測只有 5 株腺癌，而且細胞株的分數都高於 TCGA 切點、分數差異主要由個別基因造成，因此這個結果不能用來否定或支持主線結論，但顯示<b>用 PC-3 當作 high-risk 代表株不合適</b>。</li>
<li>挑選驗證細胞株時可考慮：以 VCaP（high-score）對 LNCaP 或 22Rv1（low-score，同為 AR 陽性）。細胞株的 HRR／MMR／MSI 狀態仍未檢查。</li>
</ul>
<p class="sub">程式：<code>scripts/cl3_celline_drug_check.R</code>、<code>scripts/cl4_build_drug_page.py</code>；結果 <code>results/ccle/cl3_drug_values.tsv</code>、<code>cl3_drug_summary.tsv</code>；圖 <code>figures/ccle/cl3_drug_check.png</code>。</p>
</main></body></html>"""
open(OUT, "w").write(html)
print(OUT, len(html))
```

### `scripts/cl5_celline_actionability.R`

*76 lines.*


```r
#!/usr/bin/env Rscript
# CCLE side branch, step 3 (user request 2026-11-17): are the prostate cell lines "non-major" by the main-line definition (ac1:
# NCCN Prostate v5.2026 biomarker-matched drugs + FDA tumour-agnostic targets)? DepMap 24Q4 multi-omics:
#   mutations  OmicsSomaticMutations.csv (cell lines have no matched normal; DepMap removes common germline variants, so rare germline
#              variants can remain - the FDA labels count germline or somatic, as ac1);
#   copy number OmicsAbsoluteCNGene.csv (absolute copies); deep deletion = 0 copies (rounded CN < 0.5; analogue of GISTIC -2);
#   MSI        OmicsSignatures.csv MSIScore (MSIsensor-type score); MSI-H = score > 10, the MSIsensor rule of ac1;
#   TMB        nonsynonymous coding mutations (missense, truncating, in-frame) / 30 Mb, the rule used for CPC-GENE in ac3;
#   fusions    OmicsFusionFiltered.csv (NTRK1/2/3, RET partners).
# Deleterious (ac1 rule): truncating (stop gained, frameshift, splice donor/acceptor, start lost, stop lost), or missense / in-frame that is
# a hotspot (DepMap Hotspot) or ClinVar pathogenic / likely pathogenic (VepClinSig, no benign / conflicting). Mono-allelic counts.
# Genes: olaparib 14 + talazoparib 12 HRR lists, MMR 4 (MLH1, MSH2, MSH6, PMS2). Tumour-agnostic: NTRK / RET fusion, BRAF V600E,
# ERBB2 amplification (absolute CN >= 2 x ploidy; analogue of GISTIC +2). PTEN loss (deep deletion or deleterious mutation) is reported
# separately (capivasertib, FDA 2026; not part of the main-line definition).
# Output: results/ccle/cl5_alterations.tsv, cl5_celline_status.tsv.
suppressPackageStartupMessages({ library(data.table) })
R <- "/mnt/raid5/martinliu/PRAD"; DM <- file.path(R, "data/raw/depmap_24q4"); OUT <- file.path(R, "results/ccle")
hrr_o <- c("BRCA1", "BRCA2", "ATM", "BARD1", "BRIP1", "CDK12", "CHEK1", "CHEK2", "FANCL", "PALB2", "RAD51B", "RAD51C", "RAD51D", "RAD54L")
hrr_t <- c("ATM", "ATR", "BRCA1", "BRCA2", "CDK12", "CHEK2", "FANCA", "MLH1", "MRE11", "NBN", "PALB2", "RAD51C")
mmr <- c("MLH1", "MSH2", "MSH6", "PMS2"); genes <- unique(c(hrr_o, hrr_t, mmr, "PTEN"))
sc <- fread(file.path(R, "results/ccle/cl1_prostate_scores.tsv"))[, .(ModelID, CellLineName, OncotreeSubtype, group, score)]
ids <- sc$ModelID
## mutations
mu <- fread(file.path(DM, "OmicsSomaticMutations.csv"), select = c("ModelID", "HugoSymbol", "VariantInfo", "ProteinChange", "DNAChange", "Hotspot",
           "VepClinSig", "AF", "GnomadeAF", "GnomadgAF"))[ModelID %in% ids]
tr <- "stop_gained|frameshift_variant|splice_acceptor_variant|splice_donor_variant|start_lost|stop_lost"
ns <- paste0(tr, "|missense_variant|inframe_deletion|inframe_insertion")
mu[, `:=`(trunc = grepl(tr, VariantInfo), nonsyn = grepl(ns, VariantInfo),
          clin = grepl("pathogenic", VepClinSig) & !grepl("benign|conflicting", VepClinSig))]
mu[, deleterious := trunc | (nonsyn & (Hotspot == TRUE | clin))]
tmb <- mu[, .(n_nonsyn = sum(nonsyn), TMB = sum(nonsyn) / 30), by = ModelID]
dm <- mu[HugoSymbol %in% genes & deleterious == TRUE, .(ModelID, gene = HugoSymbol, alteration = paste0(ProteinChange, " (", sub("&.*", "", VariantInfo),
          fifelse(Hotspot == TRUE, ", hotspot", ""), fifelse(clin, paste0(", ClinVar ", VepClinSig), ""), sprintf(", VAF %.2f", AF), ")"), type = "mutation")]
braf <- mu[HugoSymbol == "BRAF" & ProteinChange == "p.V600E", .(ModelID, gene = "BRAF", alteration = "p.V600E", type = "mutation")]
## copy number
hdr <- names(fread(file.path(DM, "OmicsAbsoluteCNGene.csv"), nrows = 0)); sym <- sub(" \\(.*", "", hdr)
cn <- fread(file.path(DM, "OmicsAbsoluteCNGene.csv"), select = c(1, which(sym %in% c(genes, "ERBB2"))))
setnames(cn, c("ModelID", sym[sym %in% c(genes, "ERBB2")])); cn <- cn[ModelID %in% ids]
cl <- melt(cn, id.vars = "ModelID", variable.name = "gene", value.name = "CN")[, gene := as.character(gene)]
sig <- fread(file.path(DM, "OmicsSignatures.csv")); setnames(sig, 1, "ModelID"); sig <- sig[ModelID %in% ids]
dd <- cl[gene %in% genes & !is.na(CN) & CN < 0.5, .(ModelID, gene, alteration = sprintf("deep deletion (absolute CN %.2f)", CN), type = "deep_del")]
er <- merge(cl[gene == "ERBB2"], sig[, .(ModelID, Ploidy)], by = "ModelID")[!is.na(CN) & !is.na(Ploidy) & CN >= 2 * Ploidy,
            .(ModelID, gene, alteration = sprintf("amplification (CN %.1f, ploidy %.1f)", CN, Ploidy), type = "amp")]
## fusions
fu <- fread(file.path(DM, "OmicsFusionFiltered.csv"))[ModelID %in% ids]
fu[, `:=`(L = sub(" \\(.*", "", LeftGene), Rg = sub(" \\(.*", "", RightGene))]
fu <- fu[(L %in% c("NTRK1", "NTRK2", "NTRK3", "RET") | Rg %in% c("NTRK1", "NTRK2", "NTRK3", "RET")) & L != Rg,
         .(ModelID, gene = fifelse(L %in% c("NTRK1", "NTRK2", "NTRK3", "RET"), L, Rg), alteration = FusionName, type = "fusion")]
al <- rbind(dm, dd, braf, er, fu)
al <- merge(al, sc[, .(ModelID, CellLineName)], by = "ModelID")
fwrite(al[order(CellLineName, gene)], file.path(OUT, "cl5_alterations.tsv"), sep = "\t")
## per line
has <- function(id, g, t = NULL) al[ModelID == id & gene %in% g & (is.null(t) | type %in% t), .N] > 0
lst <- function(id, g) paste(unique(al[ModelID == id & gene %in% g, sprintf("%s %s", gene, alteration)]), collapse = "; ")
st <- rbindlist(lapply(ids, function(id) {
    m <- sig[ModelID == id]; t <- tmb[ModelID == id]
    data.table(ModelID = id, mut_data = id %in% mu$ModelID, cn_data = id %in% cn$ModelID, MSIScore = if (nrow(m)) m$MSIScore else NA_real_,
               TMB = if (nrow(t)) t$TMB else NA_real_, HRR_olaparib = has(id, hrr_o), HRR_talazoparib = has(id, hrr_t), MMR = has(id, mmr),
               hrr_detail = lst(id, setdiff(unique(c(hrr_o, hrr_t)), mmr)), mmr_detail = lst(id, mmr),
               agnostic = has(id, c("NTRK1", "NTRK2", "NTRK3", "RET"), "fusion") | has(id, "BRAF") | has(id, "ERBB2", "amp"),
               PTEN_loss = has(id, "PTEN"), pten_detail = lst(id, "PTEN")) }))
st[, `:=`(MSI_H = !is.na(MSIScore) & MSIScore > 10, TMB_H = !is.na(TMB) & TMB >= 10)]
st[, pembro := MSI_H | MMR | TMB_H]
st[, NCCN_any := HRR_olaparib | HRR_talazoparib | pembro]
# actionable if any available data shows it; non-major only when both mutation and CN data exist and nothing is found
st[, status := fifelse(NCCN_any | agnostic, "major (actionable)", fifelse(mut_data & cn_data, "non-major",
                       fifelse(mut_data, "none found (no CN data)", "no mutation / CN data")))]
# user decision 2026-11-17: VCaP counted as non-major (its only call is a mono-allelic MSH6 frameshift, c.3261dup, while the line is MSS
# with TMB 4.2, i.e. no sign of MMR loss). status = rule-based call; status_final = after this decision.
st[, status_final := fifelse(ModelID == "ACH-000115", "non-major (user decision: MSH6 frameshift, MSS)", status)]
st <- merge(sc, st, by = "ModelID")[order(-score)]
fwrite(st, file.path(OUT, "cl5_celline_status.tsv"), sep = "\t")
options(width = 250)
print(st[, .(CellLineName, group, mut_data, cn_data, MSIScore, TMB = round(TMB, 1), HRR_o = HRR_olaparib, HRR_t = HRR_talazoparib, MMR, MSI_H, TMB_H, agnostic, status, PTEN_loss)])
print(st[, .(CellLineName, hrr_detail, mmr_detail, pten_detail)])
```

### `scripts/cl6_build_status_page.py`

*169 lines.*


```python
#!/usr/bin/env python3
"""CCLE side branch, step 3 page, version 2 (user request 2026-11-17): detailed non-major classification of the prostate cell lines -
for every feature: where it comes from (DepMap 24Q4 file / column), how it is derived, the threshold and why (link to the main-line TCGA
definition), the per-line evidence (cl5, cl8), and the selection path that leaves PC-3 and VCaP. Version 1 of the page is kept as
report_CCLE_nonmajor_status_v1.html (builder cl6_build_status_page_v1.py).
Output: non-major-risk-PRAD/branch_CCLE/report_CCLE_nonmajor_status.html."""
import csv, re

R = "/mnt/raid5/martinliu/PRAD"
OUT = f"{R}/non-major-risk-PRAD/branch_CCLE/report_CCLE_nonmajor_status.html"
rd = lambda f: list(csv.DictReader(open(f"{R}/results/ccle/{f}"), delimiter="\t"))
CSS = re.search(r"<style>.*?</style>", open(f"{R}/non-major-risk-PRAD/research_log.html").read(), re.S).group(0)
CSS = CSS.replace("</style>", """.flow{display:flex;flex-direction:column;gap:6px;margin:12px 0}.fb{border:1px solid var(--line);border-radius:8px;padding:8px 12px;background:var(--card)}
.fx{border-left:4px solid #b03a48;margin-left:28px;background:#fbf3f3;color:#4a2a2e}.fk{border:2px solid var(--ok);background:#e8f3ec;color:#1e3a2a}
.ar{margin-left:18px;color:var(--muted)}td.y{color:#b03a48;font-weight:600}td.n0{color:var(--muted)}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]) .fx{background:#3a2226;color:#f0d6da}:root:not([data-theme="light"]) .fk{background:#1f3326;color:#d6f0de}}</style>""")
st = {r["CellLineName"]: r for r in rd("cl5_celline_status.tsv")}
av = {r["CellLineName"]: r for r in rd("cl8_data_availability.tsv")}
lf = {r["CellLineName"]: r for r in rd("cl8_line_features.tsv")}
pv = rd("cl8_panel_variants.tsv")
ORDER = ["PC-3", "VCaP", "MDA PCa 2b", "22Rv1", "DU 145", "LNCaP clone FGC", "NCI-H660", "BPH-1", "P4E6", "WPE1-NA22", "Shmac 4", "Shmac 5", "PrEC LH", "PWR-1E", "LASCPC-01"]
ADENO = ORDER[:6]


def T(head, rows, cls=None):
    h = "".join(f"<th>{c}</th>" for c in head)
    b = ""
    for r in rows:
        b += "<tr>" + "".join(f'<td{(" class=" + cls(i, c)) if cls and cls(i, c) else ""}>{c}</td>' for i, c in enumerate(r)) + "</tr>"
    return f'<div class="tw"><table><tr>{h}</tr>{b}</table></div>'


f1 = lambda x: "—" if x in ("", "NA", None) else f"{float(x):.1f}"
f2 = lambda x: "—" if x in ("", "NA", None) else f"{float(x):.2f}"
yn = lambda x: "是" if x == "TRUE" else ("否" if x == "FALSE" else "—")
grp = {"High-score": "High-score", "Low-score": "Low-score", "Non-cancerous control": "非癌對照", "Not grouped (neuroendocrine / small cell)": "神經內分泌／小細胞",
       "No expression data": "無表現量（無分數）"}

# ---- 1. data availability
avail = T(["細胞株", "類型（第 1 步分組）", "DNA 定序", "突變", "絕對拷貝數", "MSIScore", "融合基因（RNA）"],
          [[n, grp.get(st[n]["group"], st[n]["group"]), av[n]["dna_profiles"] or "—", yn(av[n]["mut_data"]), yn(av[n]["cn_data"]), yn(av[n]["msi_data"]), yn(av[n]["fusion_data"])] for n in ORDER])

# ---- 2. feature definitions
feat = T(["特徵", "主線 TCGA 的依據", "DepMap 檔案與欄位", "細胞株的判定方式與門檻", "說明"], [
    ["<b>HRR 基因有害變異（olaparib）</b>", "NCCN v5.2026：olaparib 用於 HRR 突變 mCRPC；14 基因取自 Lynparza 仿單（PROfound）",
     "<code>OmicsSomaticMutations.csv</code>（HugoSymbol、VariantInfo、ProteinChange、Hotspot、VepClinSig、AF）；<code>OmicsAbsoluteCNGene.csv</code>",
     "BRCA1 BRCA2 ATM BARD1 BRIP1 CDK12 CHEK1 CHEK2 FANCL PALB2 RAD51B RAD51C RAD51D RAD54L 任一有害突變或 deep deletion", "單一等位基因即算（同 FDA 仿單與主線）"],
    ["<b>HRR 基因有害變異（talazoparib）</b>", "NCCN v5.2026：talazoparib + enzalutamide；12 基因取自 FDA 核准公告（TALAPRO-2）", "同上",
     "ATM ATR BRCA1 BRCA2 CDK12 CHEK2 FANCA MLH1 MRE11 NBN PALB2 RAD51C 任一有害突變或 deep deletion", "MLH1 同時屬於 MMR"],
    ["<b>有害突變的定義</b>", "主線 ac1 規則", "VariantInfo、Hotspot、VepClinSig",
     "(a) 截斷型：stop gained、frameshift、splice donor／acceptor、start lost、stop lost；或 (b) missense／in-frame 且為 hotspot（DepMap Hotspot = TRUE）或 ClinVar pathogenic／likely pathogenic（不含 benign、conflicting）",
     "其他 missense（無 hotspot、無 ClinVar 致病）不算；每個被檢查的變異與原因見第 4 節"],
    ["<b>Deep deletion</b>", "主線：GISTIC2 = −2", "<code>OmicsAbsoluteCNGene.csv</code>（每基因絕對拷貝數）",
     "絕對拷貝數 &lt; 0.5（即 0 拷貝，雙套缺失）", "細胞株沒有 GISTIC 判定；0 拷貝是雙套缺失的直接對應"],
    ["<b>dMMR（代理）</b>", "NCCN：pembrolizumab 用於 MSI-H／dMMR；主線以 MLH1／MSH2／MSH6／PMS2 有害變異作為 dMMR 代理（無 IHC）", "同 HRR",
     "MLH1 MSH2 MSH6 PMS2 任一有害突變或 deep deletion", "這是代理指標；VCaP 依此判為 major，見第 6 節"],
    ["<b>MSI-H</b>", "主線：MSIsensor &gt; 10（TCGA 臨床資料）", "<code>OmicsSignatures.csv</code> MSIScore（DepMap 以 MSIsensor2 計算，不穩定微衛星位點百分比）",
     "MSIScore &gt; 10", "DepMap 官方以 &gt; 20 為 MSI；本組細胞株分數呈兩群（0.7–3.7 與 55–83），用 10 或 20 結果相同"],
    ["<b>TMB-H</b>", "主線：TMB ≥ 10 mut/Mb（FDA pembrolizumab TMB-H）", "<code>OmicsSomaticMutations.csv</code>",
     "非同義編碼突變數（missense、截斷型、in-frame）÷ 30 Mb ≥ 10", "與主線 CPC-GENE 的算法相同；細胞株無配對正常組織，DepMap 已濾除常見 germline，數值可能略高。本組也呈兩群（1.9–4.7 與 35–88）"],
    ["<b>腫瘤不分類型標的</b>", "FDA：NTRK／RET 融合、BRAF V600E、HER2 IHC 3+（主線以 ERBB2 擴增代替）",
     "<code>OmicsFusionFiltered.csv</code>（RNA 融合）、<code>OmicsSomaticMutations.csv</code>、<code>OmicsAbsoluteCNGene.csv</code> + <code>OmicsSignatures.csv</code> Ploidy",
     "NTRK1/2/3 或 RET 參與的融合；BRAF p.V600E；ERBB2 絕對拷貝數 ≥ 2 × 倍體", "主線用 GISTIC +2；細胞株以 2 倍倍體作為高度擴增"],
    ["<b>PTEN loss（參考）</b>", "FDA 2026-06-12 capivasertib（PTEN 缺失，IHC）；<b>不在主線定義內</b>", "同 HRR", "PTEN 有害突變或 deep deletion", "只列出，不影響判定"],
])

# ---- 3. per-line feature matrix
def mark(v):
    return v
rows = []
for n in ORDER:
    s, f = st[n], lf.get(n, {})
    nd = s["mut_data"] != "TRUE"  # no mutation data: the mutation-based calls are unknown, not "no"
    q = lambda x: "—" if nd else yn(x)
    rows.append([n, grp.get(s["group"], s["group"]), q(s["HRR_olaparib"]), q(s["HRR_talazoparib"]), q(s["MMR"]), f2(s["MSIScore"]),
                 f"{f1(s['TMB'])}" + (f"（{f['n_nonsyn']}）" if f.get("n_nonsyn") not in (None, "", "NA") else ""),
                 f"{f1(f.get('ERBB2_CN'))} / {f1(f.get('Ploidy'))}", (f.get("n_fusions") or "—") + (" ／ 無 NTRK、RET" if f.get("n_fusions") not in (None, "", "NA") and not f.get("ntrk_ret") else ""),
                 q(s["PTEN_loss"])])
mat = T(["細胞株", "類型", "HRR（olaparib）", "HRR（talazoparib）", "MMR 基因", "MSIScore（&gt;10）", "TMB /Mb（非同義突變數）", "ERBB2 CN / 倍體", "融合基因數／NTRK、RET", "PTEN loss（參考）"],
        rows, cls=lambda i, c: "y" if c == "是" or (i == 5 and c not in ("—",) and float(c) > 10) else None)

# ---- 4. variants
vrows = [[v["CellLineName"], v["gene"], v["gene_set"], v["ProteinChange"] or v["DNAChange"].split(":")[-1], v["VariantInfo"].replace("&", ", "), f2(v["AF"]),
          "是" if v["Hotspot"] in ("TRUE", "True") else "", v["VepClinSig"].replace("&", ", "), "<b>有害</b>" if v["deleterious"] == "TRUE" else "不算", v["reason"]] for v in pv]
var = T(["細胞株", "基因", "基因組", "變異", "類型", "VAF", "Hotspot", "ClinVar", "判定", "原因"], vrows)
dd = []
for n in ORDER:
    f = lf.get(n, {})
    if f.get("min_CN_22") not in (None, "", "NA"):
        dd.append([n, f2(f["min_CN_22"]), f["gene_min"], f["n_CN0"], f2(f.get("PTEN_CN"))])
ddt = T(["細胞株", "22 個 HRR／MMR 基因中最低絕對拷貝數", "該基因", "0 拷貝（deep deletion）的基因數", "PTEN 拷貝數"], dd)

# ---- 5. per-line verdicts
why = {
    "PC-3": "22 個 HRR／MMR 基因沒有任何非同義突變；最低拷貝數 2（PALB2），無 deep deletion；MSS（0.95）；TMB 3.3；無 NTRK／RET 融合；ERBB2 2 拷貝。→ <b>non-major</b>。另有 PTEN deep deletion（0 拷貝），不在主線定義內。",
    "VCaP": "唯一發現：MSH6 p.F1088LfsTer5（c.3261dup，ClinVar 致病，VAF 0.68）→ 依 dMMR 代理規則為 major。但 MSS（0.80）、TMB 4.2，沒有 MMR 功能喪失的表現；其餘 HRR 基因無變異、無 deep deletion。→ 規則判定 major；<b>使用者決定視為 non-major</b>（理由：單一 MSH6 frameshift 而無 MSI 表型）。",
    "MDA PCa 2b": "MSI-H（75.1）、TMB-H（34.7）→ pembrolizumab 適應症；另有 PALB2、BARD1 frameshift。→ <b>major</b>。",
    "22Rv1": "MSI-H（83.4）、TMB-H（49.7）；BRCA2、BARD1 frameshift（ClinVar 致病）。沒有拷貝數資料，但突變與 MSI 已足以判定。→ <b>major</b>。",
    "DU 145": "MSI-H（55.1）、TMB-H（87.9）；MLH1 splice acceptor 變異（VAF 0.97，近同型合子）。→ <b>major</b>。",
    "LNCaP clone FGC": "MSI-H（61.8）、TMB-H（87.0）；MSH2 deep deletion（0 拷貝）、MSH6 拷貝數 0.25。→ <b>major</b>。另有 PTEN frameshift。",
}
verd = "".join(f"<li><b>{n}</b>：{why[n]}</li>" for n in ADENO)
ctrl = T(["細胞株", "類型", "判定", "說明"], [
    ["NCI-H660", "神經內分泌／小細胞癌", "non-major（但不是腺癌）", "無 HRR／MMR 變異、MSS、TMB 4.7；PTEN deep deletion。不屬於本研究的腺癌族群"],
    ["BPH-1、P4E6、WPE1-NA22、Shmac 4", "非癌", "non-major", "可作為非癌對照"],
    ["PWR-1E", "非癌", "non-major（無 RNA，融合基因未檢查）", "沒有表現量，所以沒有 signature 分數"],
    ["Shmac 5", "非癌", "未發現（缺拷貝數）", "突變、MSI 無異常；deep deletion 無法判定"],
    ["PrEC LH", "非癌", "無 DNA 資料", "無法判定"], ["LASCPC-01", "神經內分泌", "無資料", "無法判定"]])

flow = """<div class="flow">
<div class="fb">DepMap 攝護腺模型 <b>15 株</b></div>
<div class="fb fx">排除 2 株沒有 DNA 資料：PrEC LH、LASCPC-01</div>
<div class="fb fx">排除 7 株非腺癌：非癌 6 株（BPH-1、P4E6、WPE1-NA22、Shmac 4、Shmac 5、PWR-1E；作為對照）＋ 神經內分泌 NCI-H660</div>
<div class="fb">攝護腺<b>腺癌 6 株</b>：PC-3、VCaP、MDA PCa 2b、22Rv1、DU 145、LNCaP</div>
<div class="fb fx">排除 4 株 MSI-H 且 TMB-H（pembrolizumab 適應症；並各有 MMR 或 HRR 有害變異）：MDA PCa 2b、22Rv1、DU 145、LNCaP</div>
<div class="fb">剩 2 株：PC-3（無任何可用藥標記）、VCaP（只有單一 MSH6 frameshift，MSS、TMB 低 → 使用者決定視為 non-major）</div>
<div class="fb fk"><b>non-major 腺癌細胞株：PC-3、VCaP</b>（第 1 步分組皆為 high-score）</div>
</div>"""

html = f"""<!doctype html><html lang="zh-Hant"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>CCLE Non-Major Status</title>{CSS}</head><body><main>
<h1>支線：攝護腺細胞株是否符合 non-major（詳細版）</h1>
<p class="sub">Non-major risk PRAD · CCLE 支線第 3 步 · 第二版 2026-11-17（第一版保留為 <code>report_CCLE_nonmajor_status_v1.html</code>）· 資料 DepMap 24Q4 · 條件與主線 TCGA 定義相同</p>
<div class="note"><b>結論：</b>15 株攝護腺模型中，符合 non-major 的攝護腺腺癌細胞株只有 <b>PC-3</b> 與 <b>VCaP</b>。其他 4 株腺癌都是 MSI-H 且 TMB-H，屬於 pembrolizumab 的適應症，並各有 MMR 或 HRR 基因有害變異；VCaP 依規則原本判為 major（單一 MSH6 frameshift），經使用者決定視為 non-major。因此驗證實驗只能使用 PC-3 與 VCaP。</div>
<nav class="card"><ol>
<li><a href="#flow">篩選流程</a></li><li><a href="#data">資料來源與可用性</a></li><li><a href="#feat">每個特徵的來源與門檻</a></li>
<li><a href="#mat">各細胞株的特徵</a></li><li><a href="#var">逐一檢查的變異</a></li><li><a href="#verdict">各細胞株的判定理由</a></li><li><a href="#limit">限制</a></li></ol></nav>

<h2 id="flow">1. 篩選流程</h2>
{flow}

<h2 id="data">2. 資料來源與可用性</h2>
<p>DepMap 24Q4（figshare 27993248）：<code>Model.csv</code>（細胞株類型）、<code>OmicsProfiles.csv</code>（定序類型）、<code>OmicsSomaticMutations.csv</code>（突變）、<code>OmicsAbsoluteCNGene.csv</code>（絕對拷貝數）、<code>OmicsSignatures.csv</code>（MSIScore、倍體）、<code>OmicsFusionFiltered.csv</code>（RNA 融合基因）。細胞株沒有配對的正常組織，DepMap 已濾除常見 germline 變異。</p>
{avail}

<h2 id="feat">3. 每個特徵的來源與門檻</h2>
<p>判定規則與主線 TCGA-PRAD 的 non-major 定義（NCCN Prostate v5.2026 的生物標記導向藥物 + FDA 腫瘤不分類型核准）相同；細胞株資料格式不同之處（例如沒有 GISTIC）以最接近的對應方式處理，於下表說明。</p>
{feat}
<p><b>判定：</b>任一可用資料顯示有上述 HRR、dMMR、MSI-H、TMB-H 或腫瘤不分類型標記 → major；突變與拷貝數資料都有且都沒有 → non-major；資料不足則如實標示。</p>

<h2 id="mat">4. 各細胞株的特徵</h2>
{mat}
<p>紅字 = 符合 major 的條件。</p>
<h3>Deep deletion 檢查</h3>
{ddt}

<h2 id="var">5. 逐一檢查的變異（22 個 HRR／MMR 基因、PTEN、BRAF 中所有非同義突變）</h2>
<p>列出所有被檢查的變異，包括依規則<b>不算</b>有害的（例如沒有 hotspot、沒有 ClinVar 致病註記的 missense），讓每個判定都可以追溯。PC-3、VCaP 以外的腺癌株因為高突變，這些基因中的變異較多。PC-3 在這些基因中<b>沒有任何非同義突變</b>。</p>
{var}

<h2 id="verdict">6. 各細胞株的判定理由</h2>
<h3>腺癌 6 株</h3>
<ul>{verd}</ul>
<h3>其他細胞株</h3>
{ctrl}

<h2 id="limit">7. 限制</h2>
<ul>
<li>dMMR 以 MMR 基因變異作為代理，沒有 MMR 蛋白 IHC；VCaP 的情形顯示這個代理可能過嚴（MSH6 c.3261dup 是 MSI 腫瘤常見的同聚物熱點，在 MSS 的 VCaP 中單獨出現）。</li>
<li>細胞株沒有配對正常組織，罕見 germline 變異可能被列入；FDA 仿單 germline 或 somatic 都算，所以照算。</li>
<li>TMB 以非同義編碼突變 ÷ 30 Mb 估計，WES 與 WGS 的涵蓋範圍不同；但本組細胞株的 TMB 與 MSIScore 都明顯分成兩群，門檻的選擇不影響結論。</li>
<li>22Rv1、Shmac 5 沒有拷貝數資料；PWR-1E 沒有 RNA，融合基因未檢查。</li>
<li>PC-3（PTEN 0 拷貝）與 LNCaP、MDA PCa 2b（PTEN 有害突變）有 PTEN loss；若主線定義納入 PTEN（capivasertib），PC-3 也不符合 non-major。</li>
</ul>
<p class="sub">程式：<code>scripts/cl5_celline_actionability.R</code>（判定）、<code>scripts/cl8_status_evidence.R</code>（證據表）、<code>scripts/cl6_build_status_page.py</code>（本頁）。結果：<code>results/ccle/cl5_celline_status.tsv</code>、<code>cl5_alterations.tsv</code>、<code>cl8_data_availability.tsv</code>、<code>cl8_line_features.tsv</code>、<code>cl8_panel_variants.tsv</code>。</p>
</main></body></html>"""
open(OUT, "w").write(html)
print(OUT, len(html))
```

### `scripts/cl6_build_status_page_v1.py`

*56 lines.*


```python
#!/usr/bin/env python3
"""CCLE side branch, step 3 page: non-major status of the prostate cell lines (cl5). Separate page; earlier pages unchanged.
Output: non-major-risk-PRAD/branch_CCLE/report_CCLE_nonmajor_status.html."""
import csv, re

R = "/mnt/raid5/martinliu/PRAD"
OUT = f"{R}/non-major-risk-PRAD/branch_CCLE/report_CCLE_nonmajor_status.html"
CSS = re.search(r"<style>.*?</style>", open(f"{R}/non-major-risk-PRAD/research_log.html").read(), re.S).group(0)
st = list(csv.DictReader(open(f"{R}/results/ccle/cl5_celline_status.tsv"), delimiter="\t"))
al = list(csv.DictReader(open(f"{R}/results/ccle/cl5_alterations.tsv"), delimiter="\t"))
Y = lambda x: "<b>是</b>" if x == "TRUE" else ("否" if x == "FALSE" else "")
GZ = {"High-score": "<b style='color:#c0392b'>High-score</b>", "Low-score": "<b style='color:#2166ac'>Low-score</b>", "Non-cancerous control": "非癌對照",
      "Not grouped (neuroendocrine / small cell)": "未分組（NE／小細胞）", "No expression data": "無表現量"}
SZ = {"non-major": "<b style='color:#2e7d4f'>non-major</b>", "major (actionable)": "<b style='color:#b03a48'>major（有可用藥標記）</b>",
      "none found (no CN data)": "未發現（缺拷貝數資料）", "no mutation / CN data": "無突變／拷貝數資料"}
f1 = lambda x: "" if x in ("", "NA") else f"{float(x):.1f}"
rows = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in [r["CellLineName"], GZ.get(r["group"], r["group"]), f1(r["score"]), Y(r["mut_data"]), Y(r["cn_data"]),
    f1(r["MSIScore"]), f1(r["TMB"]), Y(r["HRR_olaparib"]), Y(r["HRR_talazoparib"]), Y(r["MMR"]), Y(r["MSI_H"]), Y(r["TMB_H"]), Y(r["agnostic"]), SZ[r["status"]], Y(r["PTEN_loss"])]) + "</tr>" for r in st)
head = "".join(f"<th>{c}</th>" for c in ["細胞株", "分組（第 1 步）", "分數", "突變資料", "拷貝數資料", "MSIScore", "TMB（/Mb）", "HRR olaparib 清單", "HRR talazoparib 清單",
                                          "MMR 基因（dMMR 代理）", "MSI-H", "TMB-H", "腫瘤不分類型標的", "判定", "PTEN loss（參考）"])
arows = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in [r["CellLineName"], r["gene"], r["type"], r["alteration"]]) + "</tr>" for r in al)
html = f"""<!doctype html><html lang="zh-Hant"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>CCLE Non-Major Status</title>{CSS}</head><body><main>
<h1>支線：攝護腺細胞株是否符合 non-major</h1>
<p class="sub">Non-major risk PRAD · CCLE 支線第 3 步 · 2026-11-17 · DepMap 24Q4 multi-omics，條件與主線 TCGA 定義相同</p>
<div class="kpis">
<div class="kpi"><b>1 / 6</b><span>腺癌株符合 non-major（只有 PC-3）</span></div>
<div class="kpi"><b>4 / 6</b><span>腺癌株為 MSI-H 且 TMB-H（MDA PCa 2b、22Rv1、DU 145、LNCaP）</span></div>
<div class="kpi"><b>0 / 6</b><span>若再排除 PTEN loss（capivasertib），沒有腺癌株符合</span></div>
</div>
<h2>方法</h2>
<ul>
<li>資料：DepMap 24Q4（figshare 27993248）<code>OmicsSomaticMutations.csv</code>、<code>OmicsAbsoluteCNGene.csv</code>、<code>OmicsSignatures.csv</code>（MSIScore）、<code>OmicsFusionFiltered.csv</code>。</li>
<li>條件同主線 TCGA（NCCN v5.2026 + FDA 標籤）：HRR olaparib 14 基因與 talazoparib 12 基因、MMR 4 基因（dMMR 代理）的有害變異；MSI-H；TMB-H；腫瘤不分類型標的（NTRK／RET 融合、BRAF V600E、ERBB2 擴增）。</li>
<li>有害變異：截斷型（nonsense、frameshift、splice donor／acceptor、start／stop lost），或 hotspot、ClinVar 致病／可能致病的 missense／in-frame（主線 ac1 規則）；deep deletion = 絕對拷貝數 0（&lt; 0.5，對應 GISTIC −2）；單一等位基因也算。</li>
<li>MSI-H = MSIScore &gt; 10（主線 MSIsensor 規則）；TMB = 非同義編碼突變數 ÷ 30 Mb（主線 CPC-GENE 的算法），≥ 10 為 TMB-H；ERBB2 擴增 = 絕對拷貝數 ≥ 2 倍倍體。</li>
<li>細胞株沒有配對正常組織，DepMap 已濾除常見 germline 變異，罕見 germline 變異可能仍在；FDA 標籤 germline 或 somatic 都算，所以照算。</li>
<li>判定：任一可用資料顯示有可用藥標記 → major；突變與拷貝數資料都有且都沒發現 → non-major；缺資料則如實標示。PTEN loss 另列，不屬於主線定義。</li>
</ul>
<h2>結果</h2>
<div class="tw"><table><tr>{head}</tr>{rows}</table></div>
<h3>偵測到的變異</h3>
<div class="tw"><table><tr><th>細胞株</th><th>基因</th><th>類型</th><th>變異</th></tr>{arows}</table></div>
<h2>判讀</h2>
<ul>
<li><b>腺癌株中只有 PC-3 符合 non-major。</b>但 PC-3 有 PTEN deep deletion，依 2026 年 FDA 核准的 capivasertib（PTEN 缺失），若主線定義加入 PTEN，PC-3 也不符合。</li>
<li><b>MDA PCa 2b、22Rv1、DU 145、LNCaP 都是 MSI-H（MSIScore 55–83）且 TMB-H（35–88／Mb）</b>，屬 pembrolizumab 適應症；並各有 MMR 或 HRR 基因變異（DU 145 MLH1 splice 同型合子、LNCaP MSH2 deep deletion、22Rv1 BRCA2 frameshift、MDA PCa 2b PALB2／BARD1 frameshift）。這些 HRR frameshift 出現在高突變背景中，可能是 MSI 造成的伴隨突變，但依主線規則仍算 major。22Rv1 沒有拷貝數資料，但突變資料已足以判定為 major。</li>
<li><b>VCaP 的判定只來自一個 MSH6 frameshift</b>（p.F1088LfsTer5，c.3261dup，ClinVar 致病，VAF 0.68）。VCaP 本身 MSS（MSIScore 0.8）、TMB 4.2，MMR 功能看起來沒有喪失；依主線「MMR 基因有害變異 = dMMR 代理」的規則是 major，但這個規則在 VCaP 可能過嚴，是否視為 non-major 需要決定。</li>
<li>非癌對照（BPH-1、P4E6、WPE1-NA22、Shmac 4、PWR-1E）都沒有可用藥標記；Shmac 5 缺拷貝數資料、PrEC LH 沒有突變／拷貝數資料。NCI-H660 為 non-major 但屬神經內分泌癌，且有 PTEN deep deletion。</li>
<li><b>對挑選驗證細胞株的影響：</b>第 1 步的 high-score（PC-3、VCaP、MDA PCa 2b）與 low-score（22Rv1、DU 145、LNCaP）中，嚴格符合 non-major 的只有 PC-3；low-score 三株全部是 MSI-H／TMB-H。用現有攝護腺細胞株做 non-major 的 high vs low 比較，選擇非常有限。</li>
</ul>
<p class="sub">程式：<code>scripts/cl5_celline_actionability.R</code>、<code>scripts/cl6_build_status_page.py</code>；結果 <code>results/ccle/cl5_celline_status.tsv</code>、<code>cl5_alterations.tsv</code>。</p>
</main></body></html>"""
open(OUT, "w").write(html)
print(OUT, len(html))
```

### `scripts/cl7_build_discussion.py`

*113 lines.*


```python
#!/usr/bin/env python3
"""CCLE side branch: discussion report (user request 2026-11-17) - the user's revised logic for the cell-line validation and the review
of that logic, with the supporting numbers from cl1, cl3, cl5 and DepMap CRISPR. Output: non-major-risk-PRAD/branch_CCLE/report_CCLE_discussion.html."""
import re

R = "/mnt/raid5/martinliu/PRAD"
OUT = f"{R}/non-major-risk-PRAD/branch_CCLE/report_CCLE_discussion.html"
CSS = re.search(r"<style>.*?</style>", open(f"{R}/non-major-risk-PRAD/research_log.html").read(), re.S).group(0)
CSS = CSS.replace("</style>", ".q{background:var(--accent-soft);border-left:3px solid var(--accent);padding:10px 14px;border-radius:6px;margin:12px 0}"
                  ".ok{color:var(--ok);font-weight:600}.warn{color:var(--warn);font-weight:600}</style>")
T = lambda head, rows: '<div class="tw"><table><tr>' + "".join(f"<th>{h}</th>" for h in head) + "</tr>" + "".join(
    "<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows) + "</table></div>"
html = f"""<!doctype html><html lang="zh-Hant"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Cell Line Validation Discussion</title>{CSS}</head><body><main>
<h1>討論紀錄：細胞株驗證實驗的研究邏輯</h1>
<p class="sub">Non-major risk PRAD · CCLE 支線 · 2026-11-17 · 供重新思考用；尚未決定、尚未執行任何新分析</p>

<nav class="card"><ol>
<li><a href="#bg">目前為止的結果（C1–C4）</a></li>
<li><a href="#prop">使用者提出的新邏輯</a></li>
<li><a href="#review">逐點檢查</a></li>
<li><a href="#issues">實驗設計上的問題</a></li>
<li><a href="#plan">建議的新架構</a></li>
<li><a href="#open">待決定事項</a></li>
</ol></nav>

<h2 id="bg">1. 目前為止的結果（C1–C4）</h2>
<ul>
<li><b>C1 分數：</b>DepMap 24Q4 的 13 株攝護腺細胞株，以 6 株腺癌的中位數（3.10）分組：high-score PC-3 4.94、VCaP 4.43、MDA PCa 2b 3.18；low-score 22Rv1 3.03、DU 145 2.79、LNCaP 2.36；非癌對照 0.90–2.91。所有細胞株都高於 TCGA 腫瘤切點 0.29。</li>
<li><b>C2 實測藥物反應：</b>15 個候選藥物中 14 個有 GDSC2 IC50 或 CTRP2 AUC 實測值（19 個藥物 × 資料庫組合）。high-score 株較敏感只有 5/19；PC-3 在 15/19 是腺癌株中最抗藥，VCaP 在 7/19 比所有 low-score 株敏感。MDA PCa 2b 沒有實測值。</li>
<li><b>C3 non-major 狀態：</b>6 株腺癌中只有 PC-3 依規則符合 non-major（但有 PTEN deep deletion）；MDA PCa 2b、22Rv1、DU 145、LNCaP 皆 MSI-H（MSIScore 55–83）且 TMB-H（35–88／Mb）。VCaP 只因單一 MSH6 frameshift（c.3261dup）判為 major，但本身 MSS（0.8）、TMB 4.2。</li>
<li><b>C4 決定：</b>VCaP 視為 non-major。結果：符合 non-major 的腺癌株 = PC-3、VCaP，兩株都是 high-score；沒有 non-major 的 low-score 腺癌株，無法做 non-major 內的 high vs low 細胞株比較。</li>
</ul>

<h2 id="prop">2. 使用者提出的新邏輯</h2>
<div class="q">
<ol>
<li>報告第一步先找出哪些細胞株屬於 non-major。這很重要，因為會被問為何只用 PC-3 與 VCaP。</li>
<li>雖然這兩株是 high-risk，但它們對藥物的反應應該不如非腫瘤細胞株，原因是非腫瘤細胞株本身很脆弱，隨便什麼藥物都能殺死。</li>
<li>因此要測試的應該是把 signature 基因朝反方向操作：高表現的基因若調降，對藥物反應可能變差；反之拉高表現量，對藥物反應會變好。</li>
</ol>
</div>

<h2 id="review">3. 逐點檢查</h2>
<h3>3.1 先找出 non-major 細胞株 — <span class="ok">正確</span></h3>
<p>這一步直接回答「為何只用 PC-3 與 VCaP」：其他 4 株腺癌都是 MSI-H／TMB-H，屬 pembrolizumab 適應症，且各有 MMR 或 HRR 基因變異；VCaP 的例外處理要寫明理由（單一 MSH6 frameshift、MSS、TMB 低）。另需註明：PC-3 有 PTEN deep deletion，若主線定義加入 PTEN（capivasertib），PC-3 也不符合。</p>

<h3>3.2 非腫瘤細胞株「什麼藥都能殺」— <span class="warn">只部分被資料支持</span></h3>
<p>只有 GDSC2 有非腫瘤株（BPH-1、PWR-1E）的實測值，可比較的只有 6 個組合：</p>
{T(["藥物（GDSC2）", "非腫瘤株中位數", "腫瘤株中位數", "非腫瘤株較敏感？"],
   [["Docetaxel（ID 1007）", "0.0027 µM", "0.0195 µM", "是"], ["Docetaxel（ID 1819）", "0.0093 µM", "0.0758 µM", "是"],
    ["Paclitaxel", "0.0148 µM", "0.138 µM", "是"], ["Vincristine", "0.051 µM", "0.123 µM", "是"],
    ["WIKI4", "64.6 µM", "36.7 µM", "<b>否</b>"], ["Dinaciclib", "0.140 µM", "0.099 µM", "<b>否</b>"]])}
<ul>
<li>非腫瘤株只在微管類藥物（taxane、vincristine）明顯較敏感，WIKI4 與 dinaciclib 則否；資料不支持「隨便什麼藥都能殺」。</li>
<li>較合理的解釋：這些永生化株（BPH-1、PWR-1E）分裂快，對抗有絲分裂藥物敏感。</li>
<li>更根本的理由是：不同細胞株之間的比較混雜了遺傳背景、生長速度、培養條件等差異（C2 中 PC-3 的結果即是一例）。<b>結論相同</b>——改用同一細胞株內的基因操作（isogenic perturbation）——但理由應寫成「跨株比較有干擾因子」，而不是「非腫瘤株脆弱」。</li>
</ul>

<h3>3.3 基因操作的方向 — <span class="warn">只對一半</span></h3>
<p>5 個基因的權重有正有負，方向要分開看。規則：<b>讓分數下降的操作 → 預期藥物反應變差；讓分數上升的操作 → 預期反應變好。</b></p>
{T(["基因", "權重", "在 high-risk 中", "預期反應變差的操作（分數下降）", "預期反應變好的操作（分數上升）"],
   [["FEN1", "+0.533", "偏高", "調降", "過表現"], ["RPS6KA4", "+0.527", "偏高", "調降", "過表現"],
    ["PTER", "−0.400", "偏低", "<b>過表現</b>", "<b>調降</b>"], ["GHDC", "−0.377", "偏低", "<b>過表現</b>", "<b>調降</b>"],
    ["SLC16A9", "−0.314", "偏低", "<b>過表現</b>", "<b>調降</b>"]])}
<p>「高表現的調降 → 反應變差；拉高 → 反應變好」只適用於 FEN1、RPS6KA4；PTER、GHDC、SLC16A9 在 high-risk 中偏低，方向相反。</p>

<h2 id="issues">4. 實驗設計上的問題</h2>
<h3>4.1 因果關係尚未建立</h3>
<p>signature 是以 PFI／BCR 訓練的預後模型；「high-risk 對某些藥物較敏感」來自 oncoPredict 以整個轉錄體做的預測，主要反映增殖程度，並沒有證據顯示這 5 個基因本身決定藥物反應。基因操作實驗驗證的是一個<b>新的因果假說</b>（這些基因是否影響藥物反應），報告中要這樣描述，不能寫成驗證主線結果。</p>
<h3>4.2 FEN1 不適合當主要調降標的</h3>
<ul>
<li>FEN1 是必需基因：DepMap 24Q4 CRISPR gene effect 全部細胞株中位數 −0.80，PC-3 −0.59，VCaP −0.13。調降後細胞生長變慢，對抗有絲分裂藥物會因分裂變少而「看起來較抗藥」，與基因本身的作用混在一起。</li>
<li>FEN1 是 DNA 修復（flap endonuclease）；缺少 FEN1 會讓細胞對 DNA 損傷類藥物（mitomycin-C、鉑類）更敏感，與上表預期相反。FEN1 調降的預期必須依藥物類別分開。</li>
</ul>
<h3>4.3 各操作在 PC-3、VCaP 的可行性</h3>
{T(["基因", "PC-3 log2(TPM+1)", "VCaP log2(TPM+1)", "CRISPR effect（PC-3 / VCaP）", "可行性"],
   [["FEN1", "6.23", "5.85", "−0.59 / −0.13", "可調降，但有生長與 DNA 修復干擾"],
    ["RPS6KA4", "5.75", "6.37", "−0.12 / −0.43", "非必需，調降與過表現都可做；最乾淨的標的"],
    ["PTER", "2.05", "1.54", "+0.17 / +0.13", "兩株都可過表現；調降空間有限"],
    ["GHDC", "<b>0.03</b>", "3.55", "+0.32 / +0.06", "PC-3 幾乎不表現，只能過表現；VCaP 兩向皆可"],
    ["SLC16A9", "1.84", "<b>0.29</b>", "−0.15 / −0.06", "VCaP 表現很低，只能過表現"]])}
<h3>4.4 其他</h3>
<ul>
<li><b>效果大小：</b>單一基因改變對分數的影響有限，例如 FEN1 表現降一半（log2 −1）分數只降 0.53；需與病人高低風險組的分數差距比較，評估是否足以預期可測的藥物反應變化。</li>
<li><b>藥物反應指標：</b>建議用校正生長速率的 GR50／GRmax（Hafner et al., Nat Methods 2016），避免生長變慢被誤判為抗藥。</li>
<li><b>對照：</b>non-targeting 對照、至少兩條獨立 siRNA／shRNA 或 sgRNA、rescue（把基因表現補回來）、確認蛋白量改變。</li>
<li><b>藥物選擇：</b>主線 15 個候選中，docetaxel 是唯一攝護腺癌常規治療，適合作為臨床相關的主要藥物；可加一個 DNA 損傷類（mitomycin-C）以檢查 FEN1 的方向問題。</li>
</ul>

<h2 id="plan">5. 建議的新架構（新報告）</h2>
<ol>
<li><b>為什麼選 PC-3 與 VCaP：</b>DepMap multi-omics 的 non-major 判定（C3）與 VCaP 的決定理由（C4）。</li>
<li><b>為什麼不比較不同細胞株：</b>以 C2 的實測數據說明跨株比較的干擾（PC-3 最抗藥、VCaP 常最敏感、非腫瘤株只在微管類藥物較敏感）。</li>
<li><b>電腦先驗證（尚未做）：</b>在全部約 800 株有 GDSC／CTRP 實測值的細胞株中，檢查 5 個基因各自的表現量與分數是否與候選藥物的實測反應相關，並校正增殖程度與組織來源；DepMap CRISPR 可再檢查基因剔除與藥物反應的關聯。若連這個關聯都沒有，濕實驗的預期需要修改。</li>
<li><b>基因操作設計：</b>依第 3.3 節的方向與第 4.3 節的可行性；主要標的為 RPS6KA4（兩向）與 PTER、GHDC、SLC16A9 的過表現；FEN1 為次要標的，依藥物類別分開預期。</li>
<li><b>預期結果與判讀標準：</b>事先寫下每個操作 × 藥物的預期方向與成功標準。</li>
</ol>

<h2 id="open">6. 待決定事項</h2>
<ul>
<li>是否接受第 3.2 節的理由修正（跨株干擾，而非非腫瘤株脆弱）。</li>
<li>是否接受第 3.3 節的方向表（負權重基因方向相反）。</li>
<li>FEN1 的定位：主要標的、次要標的，或排除。</li>
<li>是否先做第 5 節第 3 步的電腦驗證，再寫新報告。</li>
<li>主要測試的藥物（docetaxel 為主？是否加 DNA 損傷類）。</li>
<li>PC-3 的 PTEN 缺失如何處理（主線定義目前不含 PTEN）。</li>
</ul>
<p class="sub">資料來源：<code>results/ccle/cl1_prostate_scores.tsv</code>、<code>cl3_drug_summary.tsv</code>、<code>cl3_drug_values.tsv</code>、<code>cl5_celline_status.tsv</code>；DepMap 24Q4 <code>CRISPRGeneEffect.csv</code>。程式 <code>scripts/cl7_build_discussion.py</code>。</p>
</main></body></html>"""
open(OUT, "w").write(html)
print(OUT, len(html))
```

### `scripts/cl8_status_evidence.R`

*53 lines.*


```r
#!/usr/bin/env Rscript
# CCLE side branch: evidence tables behind the non-major calls (cl5), for the detailed status page (user request 2026-11-17).
#   cl8_data_availability.tsv  DNA / RNA profiles per line (OmicsProfiles), which files have the line
#   cl8_panel_variants.tsv     EVERY coding variant in the 22 HRR / MMR genes, PTEN and BRAF in the prostate lines, with the reason it is or is
#                              not called deleterious (same rule as cl5 / ac1), so the reader can see what was checked and rejected
#   cl8_line_features.tsv      per line: MSIScore, nonsynonymous count and TMB, ERBB2 CN / ploidy, number of fusions screened and any
#                              NTRK / RET fusion, minimum absolute CN over the 22 genes
suppressPackageStartupMessages({ library(data.table) })
R <- "/mnt/raid5/martinliu/PRAD"; DM <- file.path(R, "data/raw/depmap_24q4"); OUT <- file.path(R, "results/ccle")
hrr_o <- c("BRCA1", "BRCA2", "ATM", "BARD1", "BRIP1", "CDK12", "CHEK1", "CHEK2", "FANCL", "PALB2", "RAD51B", "RAD51C", "RAD51D", "RAD54L")
hrr_t <- c("ATM", "ATR", "BRCA1", "BRCA2", "CDK12", "CHEK2", "FANCA", "MLH1", "MRE11", "NBN", "PALB2", "RAD51C")
mmr <- c("MLH1", "MSH2", "MSH6", "PMS2"); g22 <- unique(c(hrr_o, hrr_t, mmr))
st <- fread(file.path(OUT, "cl5_celline_status.tsv")); ids <- st$ModelID; nmL <- setNames(st$CellLineName, st$ModelID)
## availability
pr <- fread(file.path(DM, "OmicsProfiles.csv"))[ModelID %in% ids]
av <- pr[, .(dna_profiles = paste(sort(unique(paste0(toupper(Datatype), " (", Source, ")")[Datatype != "rna"])), collapse = ", "),
             rna = any(Datatype == "rna")), by = ModelID]
av <- merge(st[, .(ModelID, CellLineName, mut_data, cn_data)], av, by = "ModelID", all.x = TRUE)
sig <- fread(file.path(DM, "OmicsSignatures.csv")); setnames(sig, 1, "ModelID")
av[, msi_data := ModelID %in% sig[!is.na(MSIScore), ModelID]]
fu <- fread(file.path(DM, "OmicsFusionFiltered.csv")); av[, fusion_data := ModelID %in% fu$ModelID]
fwrite(av, file.path(OUT, "cl8_data_availability.tsv"), sep = "\t")
## panel variants
mu <- fread(file.path(DM, "OmicsSomaticMutations.csv"), select = c("ModelID", "HugoSymbol", "VariantInfo", "ProteinChange", "DNAChange", "Hotspot",
           "VepClinSig", "AF", "GnomadeAF"))[ModelID %in% ids]
tr <- "stop_gained|frameshift_variant|splice_acceptor_variant|splice_donor_variant|start_lost|stop_lost"
ns <- paste0(tr, "|missense_variant|inframe_deletion|inframe_insertion")
mu[, `:=`(trunc = grepl(tr, VariantInfo), nonsyn = grepl(ns, VariantInfo), clin = grepl("pathogenic", VepClinSig) & !grepl("benign|conflicting", VepClinSig))]
pv <- mu[HugoSymbol %in% c(g22, "PTEN", "BRAF") & nonsyn]
pv[, reason := fifelse(trunc, "truncating", fifelse(Hotspot == TRUE, "hotspot", fifelse(clin, "ClinVar pathogenic / likely pathogenic",
                fifelse(VepClinSig == "", "missense / in-frame, no hotspot, no ClinVar entry: not called", paste0("missense / in-frame, ClinVar '", VepClinSig, "': not called")))))]
pv[, deleterious := trunc | Hotspot == TRUE | clin]
pv[HugoSymbol == "BRAF", `:=`(deleterious = ProteinChange == "p.V600E", reason = fifelse(ProteinChange == "p.V600E", "BRAF V600E", "BRAF, not V600E: not called"))]
pv[, gene_set := fifelse(HugoSymbol %in% mmr & HugoSymbol %in% hrr_t, "MMR + HRR (talazoparib list)", fifelse(HugoSymbol %in% mmr, "MMR",
                 fifelse(HugoSymbol %in% g22, "HRR", fifelse(HugoSymbol == "PTEN", "PTEN (reference)", "tumour-agnostic"))))]
pv[, CellLineName := nmL[ModelID]]
fwrite(pv[order(CellLineName, -deleterious, HugoSymbol), .(CellLineName, gene = HugoSymbol, gene_set, ProteinChange, DNAChange, VariantInfo, AF, Hotspot, VepClinSig, GnomadeAF,
          deleterious, reason)], file.path(OUT, "cl8_panel_variants.tsv"), sep = "\t")
## per-line features
hdr <- names(fread(file.path(DM, "OmicsAbsoluteCNGene.csv"), nrows = 0)); sym <- sub(" \\(.*", "", hdr)
cn <- fread(file.path(DM, "OmicsAbsoluteCNGene.csv"), select = c(1, which(sym %in% c(g22, "ERBB2", "PTEN")))); setnames(cn, c("ModelID", sym[sym %in% c(g22, "ERBB2", "PTEN")]))
cn <- cn[ModelID %in% ids]
cl <- melt(cn, id.vars = "ModelID", variable.name = "gene", value.name = "CN")[, gene := as.character(gene)]
mn <- cl[gene %in% g22, .(min_CN_22 = min(CN, na.rm = TRUE), gene_min = gene[which.min(CN)], n_CN0 = sum(CN < 0.5, na.rm = TRUE)), by = ModelID]
fl <- fu[ModelID %in% ids][, `:=`(L = sub(" \\(.*", "", LeftGene), Rg = sub(" \\(.*", "", RightGene))]
ff <- fl[, .(n_fusions = .N, ntrk_ret = paste(FusionName[L %in% c("NTRK1", "NTRK2", "NTRK3", "RET") | Rg %in% c("NTRK1", "NTRK2", "NTRK3", "RET")], collapse = "; ")), by = ModelID]
nsy <- mu[, .(n_nonsyn = sum(nonsyn), n_trunc = sum(trunc)), by = ModelID]
lf <- Reduce(function(a, b) merge(a, b, by = "ModelID", all.x = TRUE), list(st[, .(ModelID, CellLineName, group)], sig[, .(ModelID, MSIScore, Ploidy)], nsy,
             cl[gene == "ERBB2", .(ModelID, ERBB2_CN = CN)], cl[gene == "PTEN", .(ModelID, PTEN_CN = CN)], mn, ff))
lf[, TMB := n_nonsyn / 30]
fwrite(lf, file.path(OUT, "cl8_line_features.tsv"), sep = "\t")
options(width = 230); print(av); print(lf, digits = 3); print(pv[, .N, by = .(CellLineName, deleterious)][order(CellLineName)])
```
