# 06. Is the signature just PSA, or just tumour-microenvironment composition?

Corresponds to v12 **Supplementary S6** ("Signature 是否只反映 PSA") and **S7** ("Signature 與腫瘤微環境 TME 的關係").

## S6 — PSA (`ml16_psa_independence.R`, section assembled by `ml17`? — see note)

Patients with pre-operative PSA only; same 60-month truncation and cohort-median risk groups as the main analysis. Per cohort:
PSA by group (Wilcoxon, Cliff's delta, Welch t-test on log2(PSA), GG-adjusted rank regression), Spearman rho of the continuous
score (ours, GPS, CCP) with log2(PSA + 1), and Cox models with/without log2(PSA) adjustment. TCGA's pre-operative PSA comes from
`cBioPortal prad_tcga_pub` (only 159/385 patients have it, a biased subset used only for reference). **Result**: the 5-gene score
correlates with PSA only in DKFZ (rho +0.22) vs. GPS (2/4 cohorts) and CCP (3/4 cohorts); adjusting for log2(PSA) does not shrink
the pooled validation HR (2.45 -> 2.87).

## S7 — tumour microenvironment (`ml18_tme_independence.R`, plus the gene-origin scripts `ce1`-`ce4`)

`ml18` runs four checks for the signature, GPS and CCP in parallel: (1) Spearman rho with ESTIMATE purity/immune/stromal score
(`tm1`, all 4 cohorts) and TCGA ABSOLUTE purity (DNA-based, independent of expression); (2) R^2 of score ~ purity+immune+stromal;
(3) Spearman rho with every one of the 112 Aim-1 TME features (`tm1`+`tm2`, 8 deconvolution tools); (4) Cox HR of the risk group
before/after adjusting for each TME measure. `tm1_deconv.R` is the underlying digital-cytometry run (TIMER, CIBERSORT [excluded
from this repository, Stanford licence — see `download/06_cibersort_manual.md` of the public package], quanTIseq, MCP-counter,
EPIC, xCell, ESTIMATE) and `tm2_tide_prep.R` / `tm2_tide.py` the TIDE run, both on the frozen expression scale.

`ce1`-`ce4` ask the complementary single-gene question "which cells make each of the 5 transcripts":
- `ce1_purity_correlation.R`: bulk gene-level Spearman rho vs ESTIMATE/ABSOLUTE purity and immune score, with KLK3/CD3E/COL1A1
  as epithelial/T-cell/fibroblast reference genes (S7.2 table).
- `ce2_tisch_scrna.R`: public TISCH2-curated prostate scRNA (**GSE141445** 12 patients/33,440 cells, **GSE176031** 11
  patients/18,807 cells [mislabelled "PAAD\_" by TISCH2 but confirmed prostate], **GSE137829** CRPC 6 patients) — mean
  expression and estimated transcript-contribution share per cell type (S7.3).
- `ce3_hpa.py`: Human Protein Atlas single-cell RNA (nCPM by cell type) and IHC classification text (S7.4).
- `ce4_hpa_images.py`: fetches the specific HPA IHC images cited in S7.4 (antibody IDs, patient IDs, staining calls), CC BY-SA 4.0.

**Result**: the score's correlation with purity/immune/stromal score is weak (|rho| <= 0.28, R^2 4-11%) and adjusting for any of
them does not shrink the HR; GPS correlates moderately with the stromal score (rho up to +0.58). All 5 genes are expressed
predominantly in tumour/epithelial cells in both TISCH2 datasets and HPA single-cell RNA, with RPS6KA4 the one partial
exception (highest mean expression in monocyte/macrophage).


---

## Source code

### `scripts/ml16_psa_independence.R`

*42 lines.*


```r
#!/usr/bin/env Rscript
# Report v4 (user request 2026-11-13): is the signature only a surrogate of PSA? Patients with pre-operative PSA, follow-up truncated at
# TRUNC_M months (default 60, as v3); risk groups as in ml14 (score > cohort median = high). Per cohort:
#   PSA by group (ng/mL): median (IQR), Wilcoxon p, Cliff's delta, mean (SD) of log2(PSA) and Welch two-sample t-test p on log2(PSA) (user request 2026-11-13: t-test on log2 PSA, no +1; all PSA > 0), GG-adjusted rank regression p (rank(PSA) ~ group + GG);
#   Spearman rho of the continuous score and log2(PSA + 1), for the signature and the competing GPS and CCP scores (user request
#   2026-11-13: a PSA association of GPS / CCP but not of ours would be a feature of our signature);
#   Cox: group alone; group + log2 PSA (HR of the group and of PSA per doubling); PSA alone; Harrell C of the PSA model vs PSA + group.
# Pooled validation (Stockholm, CamCaP, DKFZ): REML of the group log HR without and with PSA adjustment, on the same patients.
# TCGA PSA = PREOPERATIVE_PSA of cBioPortal prad_tcga_pub (bk1), available for a subset only; endpoint PFI as in v3.
# Output: results/ml/ml16_psa_per_cohort_<TRUNC_M>m.tsv, results/ml/ml16_psa_pooled_<TRUNC_M>m.tsv.
suppressPackageStartupMessages({ library(data.table); library(survival); library(metafor) })
R <- "/mnt/raid5/martinliu/PRAD"; OUT <- file.path(R, "results/ml"); TRUNC_M <- as.numeric(Sys.getenv("TRUNC_M", "60"))
D <- readRDS(file.path(R, "data/proc/ml/ml0_data.rds"))$D
al <- fread(file.path(OUT, "ml12_scores_all.tsv"))[cohort %in% c("TCGA", "Stockholm", "CamCaP", "DKFZ")]
al[, hi := as.integer(Signature > median(Signature)), by = cohort]
al[, `:=`(event = as.integer(event == 1 & time <= TRUNC_M), time = pmin(time, TRUNC_M))]
cliff <- function(x, y) mean(sign(outer(x, y, "-")))
per <- rbindlist(lapply(c("TCGA", "Stockholm", "CamCaP", "DKFZ"), function(k) {
    a <- merge(al[cohort == k, .(sample, Signature, GPS, CCP, hi, time, event)], D[[k]]$clin[, .(sample, gg, lpsa)], by = "sample")
    d <- a[!is.na(lpsa)]; d[, psa := 2^lpsa - 1]; h <- d[hi == 1, psa]; l <- d[hi == 0, psa]; dg <- d[!is.na(gg)]
    ap <- summary(lm(rank(psa) ~ hi + factor(pmin(gg, 5)), dg))$coefficients["hi", 4]
    m1 <- summary(coxph(Surv(time, event) ~ hi, d))$coefficients; m2 <- coxph(Surv(time, event) ~ hi + lpsa, d); s2 <- summary(m2)$coefficients
    m0 <- coxph(Surv(time, event) ~ lpsa, d); s0 <- summary(m0)$coefficients
    data.table(cohort = k, n_total = nrow(a), n = nrow(d), events = sum(d$event), n_high = length(h), n_low = length(l),
               psa_med_high = median(h), psa_q1_high = quantile(h, 0.25), psa_q3_high = quantile(h, 0.75),
               psa_med_low = median(l), psa_q1_low = quantile(l, 0.25), psa_q3_low = quantile(l, 0.75),
               psa_wilcox_p = wilcox.test(h, l, exact = FALSE)$p.value,
               lpsa_mean_high = mean(log2(h)), lpsa_sd_high = sd(log2(h)), lpsa_mean_low = mean(log2(l)), lpsa_sd_low = sd(log2(l)),
               lpsa_t = t.test(log2(h), log2(l))$statistic, lpsa_t_p = t.test(log2(h), log2(l))$p.value, psa_cliff = cliff(h, l), psa_gg_adj_p = ap,
               rho = cor(d$Signature, d$lpsa, method = "spearman"), rho_p = suppressWarnings(cor.test(d$Signature, d$lpsa, method = "spearman")$p.value),
               rho_GPS = cor(d$GPS, d$lpsa, method = "spearman"), rho_GPS_p = suppressWarnings(cor.test(d$GPS, d$lpsa, method = "spearman")$p.value),
               rho_CCP = cor(d$CCP, d$lpsa, method = "spearman"), rho_CCP_p = suppressWarnings(cor.test(d$CCP, d$lpsa, method = "spearman")$p.value),
               logHR = m1[1, 1], se = m1[1, 3], p = m1[1, 5], adj_logHR = s2["hi", 1], adj_se = s2["hi", 3], adj_p = s2["hi", 5],
               psa_logHR_alone = s0[1, 1], psa_p_alone = s0[1, 5], psa_logHR_adj = s2["lpsa", 1], psa_p_adj = s2["lpsa", 5],
               C_psa = concordance(m0)$concordance, C_psa_group = concordance(m2)$concordance) }))
fwrite(per, file.path(OUT, sprintf("ml16_psa_per_cohort_%gm.tsv", TRUNC_M)), sep = "\t")
v <- per[cohort != "TCGA"]; a <- rma(yi = v$logHR, sei = v$se, method = "REML"); b <- rma(yi = v$adj_logHR, sei = v$adj_se, method = "REML")
pool <- data.table(n = sum(v$n), events = sum(v$events), HR = exp(a$b[1]), lo = exp(a$ci.lb), hi = exp(a$ci.ub), p = a$pval, I2 = a$I2,
                   adj_HR = exp(b$b[1]), adj_lo = exp(b$ci.lb), adj_hi = exp(b$ci.ub), adj_p = b$pval, adj_I2 = b$I2)
fwrite(pool, file.path(OUT, sprintf("ml16_psa_pooled_%gm.tsv", TRUNC_M)), sep = "\t")
options(width = 250); print(per, digits = 3); print(pool, digits = 3)
```

### `scripts/ml17_cellorigin_section.py`

*217 lines.*


```python
"""Report v5 section (imported by ml15_build_report_v2.py when V5=1): which cells express the 5 signature genes (user request
2026-11-13). Reads ce1 (bulk purity correlation), ce2 (TISCH2 scRNA), ce3 (HPA single-cell RNA and IHC) and ce4 (HPA images);
returns the HTML of the section. Figures are embedded as base64."""
import base64, csv, html

R = "/mnt/raid5/martinliu/PRAD"
CE, FG = f"{R}/results/cellexpr", f"{R}/figures/cellexpr"
SIG = ["FEN1", "RPS6KA4", "PTER", "GHDC", "SLC16A9"]
W = {"FEN1": "+0.533", "RPS6KA4": "+0.527", "PTER": "−0.400", "GHDC": "−0.377", "SLC16A9": "−0.314"}


def rd(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def b64(path, mime):
    with open(path, "rb") as f:
        return f"data:{mime};base64,{base64.b64encode(f.read()).decode()}"


def table(head, rows, num_from=1):
    h = "".join(f'<th{" class=n" if i >= num_from else ""}>{c}</th>' for i, c in enumerate(head))
    b = "".join("<tr>" + "".join(f'<td{" class=n" if i >= num_from else ""}>{c}</td>' for i, c in enumerate(r)) + "</tr>" for r in rows)
    return f'<div class="tw"><table><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table></div>'


LABS = {"Signature": "5-gene signature", "GPS": "GPS", "CCP": "CCP"}
ML = f"{R}/results/ml"
r2rng = ""


def score_part():
    global r2rng
    gr = rd(f"{ML}/ml18_tme_global_rho.tsv")
    G = {(r["cohort"], r["measure"], r["score"]): r for r in gr}
    cols = [("TCGA", "ABSOLUTE purity"), ("TCGA", "ESTIMATE purity"), ("Stockholm", "ESTIMATE purity"), ("CamCaP", "ESTIMATE purity"), ("DKFZ", "ESTIMATE purity"),
            ("TCGA", "ESTIMATE immune"), ("Stockholm", "ESTIMATE immune"), ("CamCaP", "ESTIMATE immune"), ("DKFZ", "ESTIMATE immune"),
            ("TCGA", "ESTIMATE stromal"), ("Stockholm", "ESTIMATE stromal"), ("CamCaP", "ESTIMATE stromal"), ("DKFZ", "ESTIMATE stromal")]
    cell = lambda r: f'{float(r["rho"]):+.2f}' + ("*" if float(r["p"]) < 0.05 else "")
    ta = table(["分數"] + [f"{k}<br>{m.replace('ESTIMATE ', '').replace(' purity', ' 純度').replace('purity', '純度').replace('immune', '免疫').replace('stromal', '基質')}" for k, m in cols],
               [[LABS[s]] + [cell(G[(k, m, s)]) for k, m in cols] for s in ("Signature", "GPS", "CCP")])
    r2 = rd(f"{ML}/ml18_tme_r2.tsv"); R2 = {(r["score"], r["cohort"]): float(r["R2"]) for r in r2}
    CO = ["TCGA", "Stockholm", "CamCaP", "DKFZ"]
    tb = table(["分數"] + CO, [[LABS[s]] + [f"{100 * R2[(s, k)]:.0f}%" for k in CO] for s in ("Signature", "GPS", "CCP")])
    sv = [R2[("Signature", k)] for k in CO]; r2rng = f"{100 * min(sv):.0f}–{100 * max(sv):.0f}%"
    af = rd(f"{ML}/ml18_tme_allfeatures.tsv")
    rows = []
    for s in ("Signature", "GPS", "CCP"):
        r = [LABS[s]]
        for k in CO:
            x = [y for y in af if y["score"] == s and y["cohort"] == k]
            top = max(x, key=lambda y: abs(float(y["rho"])))
            r.append(f'{float(top["rho"]):+.2f}（{esc(top["feature"])}）；|ρ| ≥ 0.5：{sum(abs(float(y["rho"])) >= 0.5 for y in x)}／≥ 0.3：{sum(abs(float(y["rho"])) >= 0.3 for y in x)}，共 {len(x)}')
        rows.append(r)
    tc = table(["分數"] + CO, rows, num_from=99)
    cx = rd(f"{ML}/ml18_tme_cox_pooled_60m.tsv"); C = {(r["score"], r["adjust"]): r for r in cx}
    ct = rd(f"{ML}/ml18_tme_cox_60m.tsv"); T = {(r["score"], r["adjust"]): r for r in ct if r["cohort"] == "TCGA"}
    import math
    hr = lambda r: f'{float(r["HR"]):.2f}（{float(r["lo"]):.2f}–{float(r["hi"]):.2f}），p {pv(r["p"])}'
    th = lambda r: f'{math.exp(float(r["logHR"])):.2f}，p {pv(r["p"])}'
    AD = [("none", "未校正"), ("purity", "校正 ESTIMATE 純度"), ("immune", "校正免疫分數"), ("stromal", "校正基質分數"), ("absolute", "校正 ABSOLUTE 純度")]
    td_ = table(["分數"] + [f"{l}<br>（TCGA）" for _, l in AD] + [f"{l}<br>（validation 合併）" for _, l in AD[:4]],
                [[LABS[s]] + [th(T[(s, a)]) for a, _ in AD] + [hr(C[(s, a)]) for a, _ in AD[:4]] for s in ("Signature", "GPS", "CCP")], num_from=99)
    img = f'<figure><img src="{b64(f"{R}/figures/ml/ml18_tme_rho.png", "image/png")}" alt="Score vs TME correlations"></figure>'
    return f"""
<h3>5.1 Signature 分數與 TME（主要分析）</h3>
<p><b>方法</b>（<code>scripts/ml18_tme_independence.R</code>）：三個分數（連續值）在 non-major 腫瘤中，(1) 與整體 TME 指標的 Spearman ρ：ESTIMATE 腫瘤純度、免疫分數、基質分數（4 個 cohort），以及 TCGA 的 ABSOLUTE 純度（DNA 推算）；(2) 純度、免疫、基質分數三者合計對分數變異的解釋比例（線性迴歸 R²）；(3) 與 Aim 1 全部 TME 特徵（8 種工具，最多 112 個；晶片 cohort 沒有 quanTIseq、EPIC）的 Spearman ρ；(4) Cox：風險分組（cohort 中位數，同第三版）分別校正純度、免疫分數、基質分數（連續變項，一次一個），追蹤截斷在 60 個月；validation 以 REML 合併。</p>
<p><b>(1) 與整體 TME 指標的相關</b>（* p &lt; 0.05）</p>
{img}
{ta}
<p><b>(2) 純度＋免疫＋基質分數合計解釋的分數變異（R²）</b></p>
{tb}
<p><b>(3) 與 Aim 1 全部 TME 特徵的相關：</b>每格為絕對值最大的 ρ（對應特徵），以及 |ρ| ≥ 0.5 與 ≥ 0.3 的特徵數。</p>
{tc}
<p><b>(4) 校正 TME 後的分組 HR（high vs low）</b></p>
{td_}
<ul>
<li>本研究 signature 與純度、免疫、基質分數的相關都弱（|ρ| ≤ 0.28），三者合計只解釋分數變異的 {r2rng}。GPS 與基質分數中度正相關（+0.34 至 +0.58）、與 ESTIMATE 純度負相關（−0.29 至 −0.38），TME 解釋 GPS 變異的 {100 * min(R2[("GPS", k)] for k in CO):.0f}–{100 * max(R2[("GPS", k)] for k in CO):.0f}%；CCP 與 TME 的相關也弱。</li>
<li>校正純度、免疫或基質分數後，本研究 signature 分組的 HR 都沒有變小（validation 合併 {float(C[("Signature", "none")]["HR"]):.2f} → {float(C[("Signature", "purity")]["HR"]):.2f}／{float(C[("Signature", "immune")]["HR"]):.2f}／{float(C[("Signature", "stromal")]["HR"]):.2f}；TCGA 校正 ABSOLUTE 純度 {math.exp(float(T[("Signature", "absolute")]["logHR"])):.2f}）。</li>
<li>個別特徵：TCGA 中與 signature 相關最強的是 TIDE MDSC（+0.42），沒有 |ρ| ≥ 0.5 的特徵；DKFZ 有 8 個特徵 |ρ| ≥ 0.5，最強為 TIDE MSI 表現分數（−0.72）與 TIMER／EPIC 的 CD8⁺ T 細胞（−0.64、−0.63）。但 CD8⁺ T 的相關依方法而異：同一 cohort 中 CIBERSORT、MCP-counter、quanTIseq、xCell、TIDE 的 CD8⁺ T 估計與 signature 的 ρ 都在 +0.07 至 +0.14 之間。GPS 在 DKFZ 與 EPIC CAF 的 ρ 達 +0.78。</li>
</ul>
"""


def pv(x):
    x = float(x)
    if x < 1e-3:
        m, e = f"{x:.1e}".split("e")
        return f"{m}×10<sup>{int(e)}</sup>"
    return f"{x:.3f}" if x < 0.1 else f"{x:.2f}"


def build():
    # ---- ce1 purity
    c1 = {(r["cohort"], r["measure"], r["gene"]): float(r["rho"]) for r in rd(f"{CE}/ce1_purity_correlation.tsv")}
    cols = [("TCGA", "ABSOLUTE purity"), ("TCGA", "ESTIMATE purity"), ("Stockholm", "ESTIMATE purity"), ("CamCaP", "ESTIMATE purity"),
            ("DKFZ", "ESTIMATE purity"), ("TCGA", "ESTIMATE immune"), ("Stockholm", "ESTIMATE immune"), ("CamCaP", "ESTIMATE immune"),
            ("DKFZ", "ESTIMATE immune")]
    f = lambda k: f"{c1[k]:+.2f}" if k in c1 else "–"
    rows1 = [[f"{g}" + (" <span class=tag>參考：上皮</span>" if g == "KLK3" else " <span class=tag>參考：T 細胞</span>" if g == "CD3E" else
                        " <span class=tag>參考：纖維母細胞</span>" if g == "COL1A1" else ""), *[f((k, m, g)) for k, m in cols]]
             for g in SIG + ["KLK3", "CD3E", "COL1A1"]]
    t1 = table(["基因", "TCGA ABSOLUTE 純度", "TCGA ESTIMATE 純度", "Stockholm 純度", "CamCaP 純度", "DKFZ 純度",
                "TCGA 免疫分數", "Stockholm 免疫", "CamCaP 免疫", "DKFZ 免疫"], rows1)
    mx = max(abs(v) for (k, m, g), v in c1.items() if g in SIG)
    # ---- ce2 TISCH2
    c2 = rd(f"{CE}/ce2_tisch_celltype_mean.tsv")
    DS = [("GSE141445", "原發 PCa（GSE141445）"), ("GSE176031", "原發 PCa（GSE176031）"), ("GSE137829", "CRPC（GSE137829）")]
    rows2 = []
    for g in SIG:
        r = [g]
        for ds, _ in DS:
            x = [y for y in c2 if y["dataset"] == ds and y["gene"] == g]
            top = max(x, key=lambda y: float(y["mean_expr"]))["cell_type"]
            ep = sum(float(y["share"]) for y in x if y["compartment"] == "Tumour / epithelial")
            im = sum(float(y["share"]) for y in x if y["compartment"] == "Immune")
            r += [esc(top), f"{100 * ep:.0f}%", f"{100 * im:.0f}%"]
        rows2.append(r)
    t2 = table(["基因"] + [f"{lab}：{h}" for _, lab in DS for h in ("平均表現最高", "腫瘤／上皮佔比", "免疫佔比")], rows2)
    # ---- ce3 HPA single cell + IHC
    sc = {r["gene"]: r for r in rd(f"{CE}/ce3_hpa_singlecell.tsv")}
    sct = ["prostatic glandular cells", "basal prostatic cells", "fibroblasts", "smooth muscle cells", "t-cells", "b-cells", "macrophages", "monocytes"]
    scl = ["攝護腺腺體細胞", "攝護腺基底細胞", "纖維母細胞", "平滑肌細胞", "T 細胞", "B 細胞", "巨噬細胞", "單核球"]
    t3 = table(["基因"] + scl, [[g] + [sc[g][c] for c in sct] for g in SIG + ["KLK3", "CD3E", "CD68"]])
    ihc = rd(f"{CE}/ce3_hpa_ihc_cancer.tsv")
    nor = rd(f"{CE}/ce3_hpa_ihc_normal.tsv")
    lv = lambda g, t, c: next((r["level"] for r in nor if r["gene"] == g and r["antibody"] == "consensus" and r["tissue"] == t and r["cell_type"] == c), "–")
    rel = lambda g: next((r["reliability"] for r in nor if r["gene"] == g and r["antibody"] == "consensus"), "–")
    rows4 = []
    for g in SIG:
        abs_ = [r for r in ihc if r["gene"] == g]
        pc = "；".join(f'{r["antibody"]}：{int(r["high"]) + int(r["medium"]) + int(r["low"])}/{int(r["high"]) + int(r["medium"]) + int(r["low"]) + int(r["not_detected"])}'
                      f'（高 {r["high"]}、中 {r["medium"]}、低 {r["low"]}、無 {r["not_detected"]}）' for r in abs_)
        rows4.append([g, rel(g), lv(g, "Prostate", "Glandular cells"), pc, lv(g, "Lymph node", "Germinal center cells") + " / " + lv(g, "Lymph node", "Non-germinal center cells")])
    t4 = table(["基因", "HPA 可靠度", "正常攝護腺腺體細胞", "攝護腺癌腫瘤細胞染色（陽性 / 病人數）", "淋巴結：生發中心 / 非生發中心"], rows4, num_from=99)
    # ---- ce4 images
    im = rd(f"{CE}/ce4_hpa_images.tsv")
    gi = lambda g, t: next((r for r in im if r["gene"] == g and r["tissue"] == t), None)
    TL = {"Prostate cancer": "攝護腺癌", "Prostate": "正常攝護腺", "Lymph node": "淋巴結"}

    def fig(r, zoom, title):
        if r is None:
            return '<figure class="ihc"><figcaption>無可用影像</figcaption></figure>'
        p = f'{R}/{r["file"]}'.replace(".jpg", "_zoom.jpg") if zoom else f'{R}/{r["file"]}'
        st = "、".join(x for x in [f'染色 {r["staining"]}', f'強度 {r["intensity"]}', esc(r["quantity"]), esc(r["location"])]
                      if x and x.lower() not in ("none", "")) if r["tissue"] == "Prostate cancer" else ""
        cap = f'<b>{title}</b><br>{esc(r["antibody"])} · 病人 {r["patient"]} · {esc(r["diagnosis"])}' + (f"<br>{st}" if st else "") + \
              f'<br><a href="{esc(r["url"])}">原圖</a>'
        return f'<figure class="ihc"><img src="{b64(p, "image/jpeg")}" alt="HPA IHC {r["gene"]} {r["tissue"]}"><figcaption>{cap}</figcaption></figure>'

    grid = ""
    for g in SIG:
        c, n, l = gi(g, "Prostate cancer"), gi(g, "Prostate"), gi(g, "Lymph node")
        grid += (f'<h4>{g}（權重 {W[g]}；抗體 {esc(c["antibody"])}，可靠度 {esc(c["reliability"])}；癌組織最常見染色：{esc(c["mode_staining"])}，'
                 f'{c["n_patients"]} 位病人）</h4><div class="ihcgrid">{fig(c, False, "攝護腺癌（整個組織圓片）")}{fig(c, True, "攝護腺癌（中央放大）")}'
                 f'{fig(n, True, "正常攝護腺（中央放大）")}{fig(l, True, "淋巴結（免疫細胞參考，中央放大）")}</div>')
    grid += (f'<h4>參考：KLK3（腫瘤／上皮細胞）與 CD68（巨噬細胞）</h4><div class="ihcgrid">{fig(gi("KLK3", "Prostate cancer"), False, "KLK3 攝護腺癌")}'
             f'{fig(gi("KLK3", "Prostate cancer"), True, "KLK3 攝護腺癌（中央放大）")}{fig(gi("CD68", "Prostate cancer"), False, "CD68 攝護腺癌")}'
             f'{fig(gi("CD68", "Prostate cancer"), True, "CD68 攝護腺癌（中央放大）")}</div>')
    img = lambda n, a: f'<figure><img src="{b64(f"{FG}/{n}", "image/png")}" alt="{a}"></figure>'
    return f"""
<h2 id="cellorigin">5. Signature 與腫瘤微環境（TME）的關係（第五版新增）</h2>
<p>問題：signature 分數是否只是反映腫瘤純度或免疫、基質浸潤程度？若是，直接看純度或浸潤程度就夠了，不需要這個 signature。主要分析是 <b>signature 分數</b>與 TME 的關係（5.1），並以相同方法分析競爭 signature GPS 與 CCP 作對照；5.2–5.4 再看 5 個基因各自由哪些細胞表現。個別基因的分析以已知細胞類型的基因作對照：上皮 KLK3、EPCAM、AR；免疫 PTPRC、CD3E（T 細胞）、CD68（巨噬細胞）；纖維母細胞 COL1A1。本節不使用本研究自有的 scRNA 與空間轉錄體資料。</p>

{score_part()}
<h3>5.2 個別基因：bulk 表現量與腫瘤純度、免疫分數的相關</h3>
<p><b>方法：</b>non-major 腫瘤中，計算每個基因的表現量（與 signature 相同的尺度）與腫瘤純度、ESTIMATE 免疫分數、基質分數的 Spearman ρ。純度使用 ESTIMATE（4 個 cohort）與 TCGA 的 ABSOLUTE（由 DNA 拷貝數推算，與表現量獨立）。由腫瘤細胞表現的基因應與純度正相關；由免疫細胞表現的基因應與純度負相關、與免疫分數正相關。ESTIMATE 純度本身由免疫與基質基因算出，對免疫基因有部分循環；ABSOLUTE 沒有這個問題，但只有 TCGA 有。</p>
{t1}
{img("ce1_purity_heatmap.png", "Gene vs purity and TME score correlations")}
<ul>
<li>免疫參考基因呈現典型模式：CD3E 與純度強烈負相關、與免疫分數強烈正相關（ABSOLUTE −0.42）。</li>
<li>上皮參考基因 KLK3 與 ESTIMATE 純度正相關（+0.21 至 +0.41），但與 ABSOLUTE 純度幾乎無關（+0.06；EPCAM +0.14）。因此這個方法能可靠辨認「免疫或基質細胞表現」的模式，卻無法單獨證明一個基因由腫瘤細胞表現；腫瘤細胞表現的直接證據來自 5.3 與 5.4。</li>
<li>5 個 signature 基因與所有指標的相關都弱（|ρ| ≤ {mx:.2f}），沒有免疫基因的模式；與 ABSOLUTE 純度的 ρ 介於 −0.13 與 +0.10 之間。</li>
<li>RPS6KA4 只在 CamCaP、DKFZ 與免疫分數弱正相關（+0.20、+0.25），TCGA、Stockholm 接近 0。</li>
<li>TCGA 的 CD68 在 GDC STAR TPM 原始檔中接近 0（原始資料的數值，不是基因對應錯誤），因此 TCGA 沒有 CD68 結果。</li>
</ul>

<h3>5.3 公開攝護腺癌單細胞 RNA-seq（TISCH2）</h3>
<p><b>方法：</b>TISCH2（tisch.compbio.cn）以統一流程處理並標註細胞類型的公開 scRNA 資料。主要分析兩個原發攝護腺癌資料集：GSE141445（Chen et al. 2021，12 位病人，33,440 個細胞）、GSE176031（11 位病人，18,807 個細胞）；CRPC 資料集 GSE137829（Dong et al. 2020，6 位病人）為補充。TISCH2 公開的是各細胞類型的平均標準化表現量（單細胞矩陣無法下載），因此本節比較各細胞類型的平均表現，並以「平均表現 × 細胞數」估計各細胞類型對該基因轉錄本的貢獻比例。GSE176031 的 TISCH2 檔名誤標為 PAAD，內容已確認為攝護腺（上皮細胞 KLK3、MSMB 高，胰臟標記 PRSS1、CPA1 ≈ 0）。</p>
{img("ce2_tisch_heatmap.png", "TISCH2 cell-type mean expression")}
{t2}
<ul>
<li><b>SLC16A9：</b>三個資料集都以腫瘤／上皮細胞最高，免疫細胞幾乎為 0（上皮特異）。</li>
<li><b>FEN1：</b>腫瘤／上皮最高，T 細胞與巨噬細胞也有表現（增殖相關基因）。</li>
<li><b>PTER、GHDC：</b>各細胞類型都有表現，最高的細胞類型因資料集而異（腫瘤、mast cell、內皮），不專屬免疫細胞。</li>
<li><b>RPS6KA4：</b>三個資料集都以單核球／巨噬細胞的平均表現最高，腫瘤／上皮也有表現；GSE176031 中約 {next(r for r in rows2 if r[0] == "RPS6KA4")[6]} 的轉錄本來自免疫細胞。</li>
<li>轉錄本佔比受解離後細胞組成影響（scRNA 捕捉到的細胞比例與組織中不同），只作參考。</li>
</ul>

<h3>5.4 Human Protein Atlas：單細胞 RNA 與免疫組織化學（IHC）</h3>
<p><b>方法：</b>HPA（proteinatlas.org）。(1) 單細胞 RNA：HPA single cell type（正常組織 scRNA，各細胞類型 nCPM）。(2) IHC：每個基因的組織染色。攝護腺癌切片的 HPA 判讀只針對腫瘤細胞；免疫細胞的染色以淋巴結（富含免疫細胞）為參考。HPA 可靠度依序為 enhanced &gt; supported &gt; approved &gt; uncertain。</p>
<p><b>單細胞 RNA（nCPM）：</b></p>
{t3}
<p><b>IHC 判讀：</b></p>
{t4}
<p><b>IHC 影像：</b>影像選取規則在看圖前訂定：每個基因選有攝護腺癌資料、可靠度最高的抗體；攝護腺癌取染色程度等於該抗體最常見染色程度的第一位病人；正常攝護腺與淋巴結取該抗體的第一位病人；組織面積少於影像 30% 的切片（破損或幾乎空白）跳過。每張影像提供整個組織圓片與中央 1/3 區域的放大。棕色 = 抗體染色，藍色 = 細胞核對比染色。</p>
{grid}
<p class="sub">影像來源：Human Protein Atlas（proteinatlas.org；Uhlén et al., Science 2015），CC BY-SA 4.0；點「原圖」連到 HPA 原始影像。腳本：<code>scripts/ce4_hpa_images.py</code>。</p>
<ul>
<li><b>FEN1：</b>攝護腺癌腫瘤細胞核染色（11/11 位病人陽性）；淋巴結的增殖細胞（生發中心）也強染色。</li>
<li><b>RPS6KA4：</b>腫瘤細胞染色（8/10），基質與淋巴結也有染色。</li>
<li><b>PTER：</b>腫瘤細胞胞質染色（兩個抗體 8/10、8/11）。</li>
<li><b>GHDC：</b>腫瘤細胞染色（11/11），但 HPA 可靠度為 uncertain。</li>
<li><b>SLC16A9：</b>攝護腺癌腫瘤細胞 0/9 陽性，淋巴結也未偵測到；但 RNA 在攝護腺腺體細胞最高（HPA 單細胞 30.2 nCPM、TISCH2 三個資料集皆為上皮最高），因此較可能是抗體靈敏度不足，而非蛋白不表現。</li>
<li>對照：CD68 在攝護腺癌中腫瘤細胞陰性、只有散在的巨噬細胞染色，代表免疫細胞專屬基因的染色模式；5 個 signature 基因都沒有這種模式。</li>
</ul>

<h3>5.5 結論</h3>
<div class="note"><b>signature 不是 TME 的替代指標，主要反映腫瘤細胞本身的特性。</b>(0) signature 分數與腫瘤純度、免疫與基質分數的相關都弱（三者合計只解釋分數變異的 {r2rng}），校正任一項後分組的預後 HR 都沒有變小；GPS 則與基質分數中度相關（ρ 最高 +0.58）。(1) 5 個基因與腫瘤純度、免疫與基質分數的相關都很弱，沒有免疫或基質基因的模式；(2) 單細胞資料與 HPA 都顯示 5 個基因在腫瘤／上皮細胞有表現，bulk 中的轉錄本大部分來自腫瘤／上皮細胞；(3) 權重最大的 FEN1 主要表現於腫瘤細胞（增殖相關），SLC16A9 為上皮特異。唯一的保留是 RPS6KA4：它在單核球／巨噬細胞的平均表現最高，部分訊號可能來自骨髓系細胞，但它與純度、免疫分數的相關在 TCGA 與 Stockholm 接近 0，對整體分數的影響有限。</div>
<p><b>限制：</b>個別 TME 特徵中，signature 在 DKFZ 與 TIDE MSI 表現分數（−0.72）、TIMER／EPIC 的 CD8⁺ T 細胞（−0.64、−0.63）中度相關，但其他方法的 CD8⁺ T 估計沒有相關（例如 CIBERSORT +0.14、MCP-counter +0.10），與 Aim 1 中 CD8⁺ T 結果依方法而異一致；TISCH2 只有細胞類型平均值，無法計算表現細胞比例；scRNA 的細胞組成受解離影響；HPA 每個基因的攝護腺癌病人只有 9–11 位，抗體品質不一（GHDC uncertain，SLC16A9 IHC 與 RNA 不一致）；影像為單一病人的代表影像，不代表所有病人。</p>
"""


def esc(x):
    return html.escape(str(x))
```

### `scripts/ml18_tme_independence.R`

*79 lines.*


```r
#!/usr/bin/env Rscript
# Report v5 (user request 2026-11-13): is the signature SCORE only a read-out of the TME (tumour purity / immune or stromal infiltration)?
# Done for our signature and the competing GPS and CCP (same data, own genes and weights), as the PSA analysis (ml16):
#   (1) Spearman rho of each continuous score with the global TME measures: ESTIMATE tumour purity, immune score, stromal score (4 cohorts,
#       tm1) and ABSOLUTE purity (TCGA only, DNA-based; PanCanAtlas mastercalls, "called", primary tumour); variance of the score
#       explained by purity + immune + stromal score together (R^2 of a linear model, ESTIMATE measures).
#   (2) Spearman rho with every Aim 1 TME feature (112 features: TIMER, CIBERSORT, quanTIseq, MCP-counter, EPIC, xCell, ESTIMATE, TIDE;
#       quanTIseq / EPIC on RNA-seq cohorts only): per score and cohort, the largest |rho| and the number of features with |rho| >= 0.5.
#   (3) Cox (follow-up truncated at TRUNC_M = 60 months, as v3; TCGA PFI, validation BCR): risk group (cohort median, as ml14) alone and
#       adjusted, one at a time, for ESTIMATE purity, immune score, stromal score (continuous); TCGA also ABSOLUTE purity. Pooled
#       validation = REML of the group log HR.
# Output: results/ml/ml18_tme_global_rho.tsv, ml18_tme_r2.tsv, ml18_tme_allfeatures.tsv, ml18_tme_cox_60m.tsv, ml18_tme_cox_pooled_60m.tsv,
#   figures/ml/ml18_tme_rho.png.
suppressPackageStartupMessages({ library(data.table); library(survival); library(metafor); library(ggplot2) })
R <- "/mnt/raid5/martinliu/PRAD"; OUT <- file.path(R, "results/ml"); TM <- file.path(R, "results/tme"); TRUNC_M <- as.numeric(Sys.getenv("TRUNC_M", "60"))
CO <- c("TCGA", "Stockholm", "CamCaP", "DKFZ"); VC <- CO[-1]; SC <- c("Signature", "GPS", "CCP")
LAB <- c(Signature = "5-gene signature", GPS = "GPS", CCP = "CCP")
g <- fread(file.path(OUT, "ml12_scores_all.tsv"))[cohort %in% CO]
g[, hi := as.integer(Signature > median(Signature)), by = cohort]
for (s in SC) g[, paste0(s, "_hi") := as.integer(get(s) > median(get(s))), by = cohort]
## TME measures
dc <- fread(file.path(TM, "tm1_deconv_long.tsv"))[tpm_method_on_array == FALSE][, feature := paste0(method, ": ", cell_type)]
td <- melt(fread(file.path(TM, "tm2_tide.tsv"))[, -c("No benefits", "Responder", "CTL.flag")], id.vars = c("cohort", "sample"), variable.name = "cell_type")
td[, `:=`(feature = paste0("tide: ", cell_type), value = as.numeric(value))]
feat <- rbind(dc[, .(cohort, sample, feature, value)], td[, .(cohort, sample, feature, value)])
GL <- c(`estimate: tumor purity` = "ESTIMATE purity", `estimate: immune score` = "ESTIMATE immune", `estimate: stroma score` = "ESTIMATE stromal")
ab <- fread(file.path(R, "data/raw/tcga/pancanatlas/TCGA_mastercalls.abs_tables_JSedit.fixed.txt"))[`call status` == "called" & grepl("-01$", array)]
ab <- ab[, .(cohort = "TCGA", sample = substr(array, 1, 12), feature = "ABSOLUTE purity", value = purity)][!duplicated(sample)]
glob <- rbind(feat[feature %in% names(GL)][, feature := GL[feature]], ab)
sp <- function(x, y) { ok <- !is.na(x) & !is.na(y); r <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman")); c(r$estimate, r$p.value, sum(ok)) }
## (1) global measures
gr <- rbindlist(lapply(CO, function(k) rbindlist(lapply(unique(glob[cohort == k, feature]), function(m) { v <- glob[cohort == k & feature == m]
    d <- merge(g[cohort == k], v[, .(sample, value)], by = "sample")
    rbindlist(lapply(SC, function(s) { a <- sp(d[[s]], d$value); data.table(cohort = k, measure = m, score = s, n = a[3], rho = a[1], p = a[2]) })) }))))
fwrite(gr, file.path(OUT, "ml18_tme_global_rho.tsv"), sep = "\t")
w <- dcast(glob[feature %in% GL], cohort + sample ~ feature, value.var = "value")
setnames(w, GL, c("purity", "immune", "stromal"))
r2 <- rbindlist(lapply(CO, function(k) { d <- merge(g[cohort == k], w[cohort == k, -"cohort"], by = "sample")
    rbindlist(lapply(SC, function(s) data.table(cohort = k, score = s, n = nrow(d),
        R2 = summary(lm(as.formula(paste(s, "~ purity + immune + stromal")), d))$r.squared))) }))
fwrite(r2, file.path(OUT, "ml18_tme_r2.tsv"), sep = "\t")
## (2) all Aim 1 features
af <- rbindlist(lapply(CO, function(k) { d0 <- g[cohort == k]
    rbindlist(lapply(unique(feat[cohort == k, feature]), function(f) { v <- feat[cohort == k & feature == f]; d <- merge(d0, v[, .(sample, value)], by = "sample")
        if (sd(d$value, na.rm = TRUE) == 0) return(NULL)
        rbindlist(lapply(SC, function(s) { a <- sp(d[[s]], d$value); data.table(cohort = k, feature = f, score = s, rho = a[1], p = a[2]) })) })) }))
fwrite(af, file.path(OUT, "ml18_tme_allfeatures.tsv"), sep = "\t")
## (3) Cox
cx <- copy(g)[, `:=`(event = as.integer(event == 1 & time <= TRUNC_M), time = pmin(time, TRUNC_M))]
cx <- merge(cx, w[, .(cohort, sample, purity, immune, stromal)], by = c("cohort", "sample"), all.x = TRUE)
cx <- merge(cx, ab[, .(cohort, sample, absolute = value)], by = c("cohort", "sample"), all.x = TRUE)
adj <- c(none = "", purity = "purity", immune = "immune", stromal = "stromal", absolute = "absolute")
cox <- rbindlist(lapply(CO, function(k) rbindlist(lapply(SC, function(s) rbindlist(lapply(names(adj), function(a) {
    if (a == "absolute" && k != "TCGA") return(NULL)
    d <- cx[cohort == k]; if (a != "none") d <- d[!is.na(get(adj[[a]]))]
    x <- paste0(s, "_hi"); f <- as.formula(paste("Surv(time, event) ~", x, if (a != "none") paste("+", adj[[a]])))
    m <- summary(coxph(f, d))$coefficients
    data.table(cohort = k, score = s, adjust = a, n = nrow(d), events = sum(d$event), logHR = m[x, 1], se = m[x, 3], p = m[x, 5]) }))))))
fwrite(cox, file.path(OUT, sprintf("ml18_tme_cox_%gm.tsv", TRUNC_M)), sep = "\t")
pool <- rbindlist(lapply(split(cox[cohort %in% VC], by = c("score", "adjust")), function(x) { m <- rma(yi = x$logHR, sei = x$se, method = "REML")
    data.table(score = x$score[1], adjust = x$adjust[1], n = sum(x$n), events = sum(x$events), HR = exp(m$b[1]), lo = exp(m$ci.lb), hi = exp(m$ci.ub),
               p = m$pval, I2 = m$I2) }))
fwrite(pool, file.path(OUT, sprintf("ml18_tme_cox_pooled_%gm.tsv", TRUNC_M)), sep = "\t")
## figure: global rho
gr[, `:=`(score = factor(LAB[score], rev(LAB)), cohort = factor(cohort, CO),
          measure = factor(sub("ABSOLUTE purity", "ABSOLUTE\npurity", measure), c("ABSOLUTE\npurity", "ESTIMATE purity", "ESTIMATE immune", "ESTIMATE stromal")))]
p1 <- ggplot(gr, aes(cohort, score, fill = rho)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f%s", rho, ifelse(p < 0.05, "*", ""))), size = 2.8) +
    scale_fill_gradient2(low = "#2b6cb0", mid = "white", high = "#c0392b", limits = c(-1, 1), name = "Spearman rho") +
    facet_grid(. ~ measure, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = NULL, caption = "* p < 0.05") + theme_minimal(base_size = 9.5) +
    theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 30, hjust = 1), strip.text = element_text(face = "bold"))
ggsave(file.path(R, "figures/ml/ml18_tme_rho.png"), p1, width = 10, height = 2.9, dpi = 150)
options(width = 220)
print(dcast(gr, score ~ measure + cohort, value.var = "rho"), digits = 2)
print(dcast(r2, score ~ cohort, value.var = "R2"), digits = 2)
print(af[, .(max_abs_rho = max(abs(rho)), feature_max = feature[which.max(abs(rho))], n_ge_0.5 = sum(abs(rho) >= 0.5), n_ge_0.3 = sum(abs(rho) >= 0.3), n = .N), by = .(score, cohort)][order(score, cohort)])
print(pool[, .(score, adjust, HR = round(HR, 2), ci = sprintf("%.2f-%.2f", lo, hi), p = signif(p, 2))])
print(cox[cohort == "TCGA", .(score, adjust, n, HR = round(exp(logHR), 2), p = signif(p, 2))])
```

### `scripts/ce1_purity_correlation.R`

*42 lines.*


```r
#!/usr/bin/env Rscript
# Which cells express the 5 signature genes? (user request 2026-11-13) Part 1: bulk correlation with tumour purity and TME scores.
# Genes made by tumour (epithelial) cells rise with purity; genes made by immune / stromal cells fall with purity and rise with the
# immune / stromal score. Non-major tumours of TCGA, Stockholm, CamCaP, DKFZ; expression = frozen scale (tm_expr_log2.rds).
#   Purity: ESTIMATE tumour purity, immune score, stromal score (tm1, all 4 cohorts); TCGA also ABSOLUTE purity (DNA-based, independent of
#   expression; PanCanAtlas TCGA_mastercalls.abs_tables_JSedit.fixed.txt, call status "called", primary tumour -01).
#   Spearman rho of each gene vs each measure, per cohort; percentile of the gene's rho among all expressed genes of that cohort
#   (RNA-seq: mean log2 > 1) as calibration.
#   Reference genes: epithelial / luminal KLK3, EPCAM, AR; immune PTPRC, CD3E, CD68; fibroblast COL1A1.
# Output: results/cellexpr/ce1_purity_correlation.tsv, figures/cellexpr/ce1_purity_heatmap.png.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
R <- "/mnt/raid5/martinliu/PRAD"; OUT <- file.path(R, "results/cellexpr"); FG <- file.path(R, "figures/cellexpr")
dir.create(OUT, showWarnings = FALSE); dir.create(FG, showWarnings = FALSE, recursive = TRUE)
SIG <- c("FEN1", "RPS6KA4", "PTER", "GHDC", "SLC16A9")
REF <- c(KLK3 = "Epithelial", EPCAM = "Epithelial", AR = "Epithelial", PTPRC = "Immune", CD3E = "Immune", CD68 = "Immune", COL1A1 = "Fibroblast")
CO <- c("TCGA", "Stockholm", "CamCaP", "DKFZ")
E <- readRDS(file.path(R, "data/proc/ml/tm_expr_log2.rds"))
g <- fread(file.path(R, "results/ml/ml12_scores_all.tsv"))[cohort %in% CO]
dc <- fread(file.path(R, "results/tme/tm1_deconv_long.tsv"))[method == "estimate" & cell_type %in% c("tumor purity", "immune score", "stroma score")]
dc[, measure := c(`tumor purity` = "ESTIMATE purity", `immune score` = "ESTIMATE immune", `stroma score` = "ESTIMATE stromal")[cell_type]]
ab <- fread(file.path(R, "data/raw/tcga/pancanatlas/TCGA_mastercalls.abs_tables_JSedit.fixed.txt"))[`call status` == "called" & grepl("-01$", array)]
ab <- ab[, .(cohort = "TCGA", sample = substr(array, 1, 12), measure = "ABSOLUTE purity", value = purity)][!duplicated(sample)]
M <- rbind(dc[, .(cohort, sample, measure, value)], ab)
res <- rbindlist(lapply(CO, function(k) { x <- E[[k]][, g[cohort == k, sample]]
    if (k %in% c("TCGA", "DKFZ")) x <- x[rowMeans(x) > 1, ]
    rbindlist(lapply(unique(M[cohort == k, measure]), function(m) { mm <- M[cohort == k & measure == m]; s <- intersect(colnames(x), mm$sample)
        v <- mm$value[match(s, mm$sample)]; rk <- apply(x[, s], 1, rank); r_all <- cor(rk, rank(v))[, 1]
        gs <- intersect(c(SIG, names(REF)), rownames(x))
        data.table(cohort = k, measure = m, n = length(s), gene = gs, rho = r_all[gs],
                   p = sapply(gs, function(z) suppressWarnings(cor.test(x[z, s], v, method = "spearman")$p.value)),
                   percentile = 100 * ecdf(r_all)(r_all[gs]), n_genes = length(r_all)) })) }))
res[, class := fifelse(gene %in% SIG, "Signature", REF[gene])]
fwrite(res, file.path(OUT, "ce1_purity_correlation.tsv"), sep = "\t")
options(width = 200); print(dcast(res, class + gene ~ measure + cohort, value.var = "rho")[order(class)], digits = 2)
h <- copy(res); h[, col := factor(paste(measure, cohort, sep = "\n"), unique(paste(measure, cohort, sep = "\n")[order(factor(measure, c("ABSOLUTE purity", "ESTIMATE purity", "ESTIMATE immune", "ESTIMATE stromal")), factor(cohort, CO))]))]
h[, gene := factor(gene, rev(c(SIG, names(REF))))]
p1 <- ggplot(h, aes(col, gene, fill = rho)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", rho)), size = 2.6) +
    scale_fill_gradient2(low = "#2b6cb0", mid = "white", high = "#c0392b", limits = c(-1, 1), name = "Spearman rho") +
    facet_grid(factor(class, c("Signature", "Epithelial", "Immune", "Fibroblast")) ~ ., scales = "free_y", space = "free_y") +
    labs(x = NULL, y = NULL) + theme_minimal(base_size = 9) + theme(panel.grid = element_blank(), strip.text.y = element_text(angle = 0, face = "bold"))
ggsave(file.path(FG, "ce1_purity_heatmap.png"), p1, width = 11, height = 4.8, dpi = 150)
```

### `scripts/ce2_tisch_scrna.R`

*51 lines.*


```r
#!/usr/bin/env Rscript
# Which cells express the 5 signature genes? (user request 2026-11-13) Part 2: public prostate-cancer scRNA-seq curated by TISCH2
# (tisch.compbio.cn; uniform processing and cell-type annotation by MAESTRO), downloaded 2026-11-13 to data/raw/tisch2:
#   PRAD_GSE141445 (Chen et al. 2021, primary prostate cancer, 12 patients) and PRAD_GSE176031 (primary prostate cancer, 11 patients)
#   = main; PRAD_GSE137829 (Dong et al. 2020, castration-resistant prostate cancer, 6 patients) = supplementary.
#   Not used: GSE172301 (benign prostatic hyperplasia), GSE143791 (bone metastases), GSE150692 (no malignant-cell annotation).
# TISCH2 distributes, per dataset, the mean normalised expression of every gene in each major-lineage cell type (no per-cell matrix
# is downloadable; the per-cell .h5 URL timed out), so the fraction of expressing cells cannot be computed here.
# Per gene and dataset: mean expression per cell type, scaled to the maximum over cell types (1 = highest), and the cell type with the
# highest mean. Cell numbers per type from the CellMetainfo tables; share = mean x cell number / sum over cell types = approximate share
# of the gene's transcripts in the dataset contributed by each cell type (depends on the cell-type mix captured after dissociation).
# Reference genes as in ce1.
# Output: results/cellexpr/ce2_tisch_celltype_mean.tsv, figures/cellexpr/ce2_tisch_heatmap.png.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
R <- "/mnt/raid5/martinliu/PRAD"; T2 <- file.path(R, "data/raw/tisch2"); OUT <- file.path(R, "results/cellexpr"); FG <- file.path(R, "figures/cellexpr")
SIG <- c("FEN1", "RPS6KA4", "PTER", "GHDC", "SLC16A9")
REF <- c(KLK3 = "Epithelial", EPCAM = "Epithelial", AR = "Epithelial", PTPRC = "Immune", CD3E = "Immune", CD68 = "Immune", COL1A1 = "Fibroblast")
DS <- c(GSE141445 = "Primary PCa (GSE141445)", GSE176031 = "Primary PCa (GSE176031)", GSE137829 = "CRPC (GSE137829)")
CLS <- c(Malignant = "Tumour / epithelial", Epithelial = "Tumour / epithelial", Fibroblasts = "Stromal", Myofibroblasts = "Stromal",
         Endothelial = "Stromal", SMC = "Stromal", Progenitor = "Other")
res <- rbindlist(lapply(names(DS), function(id) {
    f <- Sys.glob(file.path(T2, sprintf("*_%s_Expression/*_%s_expression_Celltype_majorlineage.txt", id, id)))  # GSE176031 zip is named
    hd <- strsplit(readLines(f, n = 1), "\t")[[1]]                                    # PAAD_ inside; content verified prostate (KLK3, MSMB)
    x <- fread(f, skip = 1, header = FALSE)  # the header lacks the gene-column name: one fewer field than the rows
    stopifnot(ncol(x) == length(hd) + 1); setnames(x, c("gene", hd)); x <- x[gene %in% c(SIG, names(REF))]
    if (anyDuplicated(x$gene)) stop(id, ": duplicated gene rows: ", paste(x$gene[duplicated(x$gene)], collapse = ", "))
    mt <- fread(file.path(T2, sprintf("PRAD_%s_CellMetainfo_table.tsv", id)))[, .N, by = .(cell_type = `Celltype (major-lineage)`)]
    l <- melt(x, id.vars = "gene", variable.name = "cell_type", value.name = "mean_expr")[, cell_type := as.character(cell_type)]
    l <- merge(l, mt, by = "cell_type", all.x = TRUE)[, `:=`(dataset = id, label = DS[[id]])]
    l[, scaled := if (max(mean_expr) > 0) mean_expr / max(mean_expr) else 0, by = gene]
    l[, top := cell_type[which.max(mean_expr)], by = gene]
    l[, share := mean_expr * N / sum(mean_expr * N), by = gene] }))  # share of the gene's transcripts in the dataset (mean x cells)
res[, compartment := fifelse(cell_type %in% names(CLS), CLS[cell_type], "Immune")]
res[, class := fifelse(gene %in% SIG, "Signature", REF[gene])]
fwrite(res, file.path(OUT, "ce2_tisch_celltype_mean.tsv"), sep = "\t")
options(width = 220)
print(dcast(res[class == "Signature"], dataset + gene + top ~ cell_type, value.var = "scaled"), digits = 2)
print(dcast(res, dataset + gene ~ compartment, value.var = "share", fun.aggregate = sum), digits = 2)
ord <- c("Malignant", "Epithelial", "Fibroblasts", "Myofibroblasts", "SMC", "Endothelial", "Progenitor", "CD8T", "CD8Tex", "Treg", "B", "Plasma",
         "Mono/Macro", "Mast")
res[, cell_type := factor(cell_type, intersect(ord, unique(cell_type)))]
res[, gene := factor(gene, rev(c(SIG, names(REF))))]
p <- ggplot(res, aes(cell_type, gene, fill = scaled)) + geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f", mean_expr)), size = 2.2) +
    scale_fill_gradient(low = "white", high = "#c0392b", limits = c(0, 1), name = "Scaled to the\nhighest cell type") +
    facet_grid(factor(class, c("Signature", "Epithelial", "Immune", "Fibroblast")) ~ factor(label, DS), scales = "free", space = "free") +
    labs(x = NULL, y = NULL, caption = "Numbers = mean normalised expression (TISCH2); colour = mean scaled to the gene's highest cell type in that dataset") +
    theme_minimal(base_size = 9) + theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1),
                                         strip.text.y = element_text(angle = 0, face = "bold"))
ggsave(file.path(FG, "ce2_tisch_heatmap.png"), p, width = 12, height = 5.2, dpi = 150)
```

### `scripts/ce3_hpa.py`

*78 lines.*


```python
#!/usr/bin/env python3
"""Which cells express the 5 signature genes? (user request 2026-11-13) Part 3: Human Protein Atlas (proteinatlas.org, downloaded
2026-11-13 to data/raw/hpa).
  (a) RNA single cell type (rna_single_cell_type.tsv: HPA single-cell atlas, nCPM per cell type pooled over normal tissues): prostate
      epithelial types (glandular, basal, club, hillock), stromal (fibroblasts, smooth muscle, endothelial) and immune types.
  (b) Immunohistochemistry (per-gene XML, https://www.proteinatlas.org/<ENSG>.xml): gene-level (consensus) staining of normal prostate
      glandular cells and of lymphoid tissues (lymph node, tonsil, spleen: where immune cells are stained), prostate cancer tumour-cell
      staining (patients with high / medium / low / not detected) per antibody, and the antibody reliability.
  HPA IHC of cancer tissue scores tumour cells only; immune-cell staining is read from the lymphoid tissues.
Reference genes as in ce1: KLK3, EPCAM, AR (epithelial); PTPRC, CD3E, CD68 (immune); COL1A1 (fibroblast).
Output: results/cellexpr/ce3_hpa_singlecell.tsv, ce3_hpa_ihc_normal.tsv, ce3_hpa_ihc_cancer.tsv."""
import csv, xml.etree.ElementTree as ET

R = "/mnt/raid5/martinliu/PRAD"
H, OUT = f"{R}/data/raw/hpa", f"{R}/results/cellexpr"
GENES = ["FEN1", "RPS6KA4", "PTER", "GHDC", "SLC16A9", "KLK3", "EPCAM", "AR", "PTPRC", "CD3E", "CD68", "COL1A1"]
CT = ["prostatic glandular cells", "basal prostatic cells", "prostatic club cells", "prostatic hillock cells", "fibroblasts",
      "smooth muscle cells", "vascular endothelial cells", "t-cells", "b-cells", "nk-cells", "plasma cells", "macrophages", "monocytes",
      "mast cells", "cdcs"]
TIS = ["Prostate", "Lymph node", "Tonsil", "Spleen"]

# (a) single cell type
sc = {}
with open(f"{H}/rna_single_cell_type.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["Gene name"] in GENES and r["Cell type"] in CT:
            sc[(r["Gene name"], r["Cell type"])] = float(r["nCPM"])
with open(f"{OUT}/ce3_hpa_singlecell.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["gene"] + CT)
    for g in GENES:
        w.writerow([g] + [sc.get((g, c), "") for c in CT])


def cells(d):
    out = {}
    for c in d.findall("tissueCell"):
        lv = {l.get("type"): l.text for l in c.findall("level")}
        out[c.find("cellType").text] = lv.get("expression") or lv.get("staining") or ""
    return out


normal, cancer = [], []
for g in GENES:
    root = ET.parse(f"{H}/xml/{g}.xml").getroot().find("entry")
    te = root.find("tissueExpression")  # gene-level consensus over antibodies
    if te is not None and te.get("assayType") == "tissue":
        v = te.find("verification")
        for d in te.findall("data"):
            t = d.find("tissue")
            if t is not None and t.text in TIS:
                for c, lv in cells(d).items():
                    normal.append([g, "consensus", v.text if v is not None else "", t.text, c, lv])
    for ab in root.findall("antibody"):
        for te in ab.findall("tissueExpression"):
            v = te.find("verification")
            for d in te.findall("data"):
                t = d.find("tissue")
                if t is None:
                    continue
                if te.get("assayType") == "cancer" and t.text == "Prostate cancer":
                    for c in d.findall("tissueCell"):
                        n = {l.text: int(l.get("count")) for l in c.findall("level") if l.get("type") == "staining" and l.get("count")}
                        cancer.append([g, ab.get("id"), c.find("cellType").text, n.get("high", 0), n.get("medium", 0), n.get("low", 0),
                                       n.get("not detected", 0), (te.find("summary").text or "") if te.find("summary") is not None else ""])
                elif te.get("assayType") == "tissue" and t.text == "Prostate":
                    for c, lv in cells(d).items():
                        normal.append([g, ab.get("id"), v.text if v is not None else "", t.text, c, lv])
with open(f"{OUT}/ce3_hpa_ihc_normal.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["gene", "antibody", "reliability", "tissue", "cell_type", "level"]); w.writerows(normal)
with open(f"{OUT}/ce3_hpa_ihc_cancer.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["gene", "antibody", "cell_type", "high", "medium", "low", "not_detected", "summary"]); w.writerows(cancer)
print("single cell:", len(sc), "values; IHC normal rows:", len(normal), "; IHC cancer rows:", len(cancer))
for r in normal:
    if r[1] == "consensus":
        print(*r, sep="\t")
for r in cancer:
    print(*r[:7], r[7][:90], sep="\t")
```

### `scripts/ce4_hpa_images.py`

*97 lines.*


```python
#!/usr/bin/env python3
"""HPA immunohistochemistry images for the 5 signature genes (report v5, user request 2026-11-13), from the per-gene XML (ce3) and
images.proteinatlas.org (Human Protein Atlas, CC BY-SA 4.0).
Selection rule, fixed before looking at the images:
  antibody: per gene, the antibody with prostate-cancer data and the best reliability in normal tissue (enhanced > supported > approved >
    uncertain; ties: XML order);
  prostate cancer: the first patient (XML order) whose tumour-cell staining equals the most frequent staining level of that antibody;
  normal prostate and lymph node (immune-cell reference): the first patient of that antibody;
  in each case the first image of a sample, skipping samples whose core covers < 30% of the image (tissue fraction = share of pixels
  darker than 92% grey on a 200 px copy; a full round core covers about 30-65%), so that a torn or almost empty core is not shown.
Two versions per image: the whole core resized to 600 px, and the central 1000 x 1000 px of the 3000 px original resized to 600 px
(cell-level view).
Reference genes KLK3 (tumour / epithelial) and CD68 (macrophages): prostate cancer only.
JPEG quality 85 (ImageMagick).
Output: figures/cellexpr/hpa/<gene>_<tissue>.jpg and <gene>_<tissue>_zoom.jpg, results/cellexpr/ce4_hpa_images.tsv."""
import collections, csv, os, subprocess, urllib.request, xml.etree.ElementTree as ET

R = "/mnt/raid5/martinliu/PRAD"
H, OUT, FG = f"{R}/data/raw/hpa", f"{R}/results/cellexpr", f"{R}/figures/cellexpr/hpa"
RAW = f"{H}/images"
os.makedirs(FG, exist_ok=True); os.makedirs(RAW, exist_ok=True)
SIG, REF = ["FEN1", "RPS6KA4", "PTER", "GHDC", "SLC16A9"], ["KLK3", "CD68"]
RANK = {"enhanced": 0, "supported": 1, "approved": 2, "uncertain": 3}
ORD = {"high": 0, "medium": 1, "low": 2, "not detected": 3}


def get(url):
    raw = f"{RAW}/{os.path.basename(url)}"
    if not os.path.exists(raw):
        urllib.request.urlretrieve(url, raw)
    return raw


def tissue_frac(raw):
    r = subprocess.run(["magick", raw, "-resize", "200x200", "-colorspace", "gray", "-threshold", "92%", "-format", "%[fx:1-mean]", "info:"],
                       capture_output=True, text=True, check=True)
    return float(r.stdout)


def first_ok(ps):
    for p in ps:
        if p["url"]:
            raw = get(p["url"]); f = tissue_frac(raw)
            if f >= 0.3:
                return dict(p, tissue_fraction=round(f, 2), raw=raw)
    return None


def patients(te, tissue):
    for d in te.findall("data"):
        t = d.find("tissue")
        if t is not None and t.text == tissue:
            for pt in d.findall("patient"):
                lv = {l.get("type"): (l.text or "").lower() for l in pt.findall("level")}
                urls = [i.text for i in pt.iter("imageUrl")]
                desc = [s.get("tissueDescription") for s in pt.iter("snomed")]
                yield dict(patient=pt.findtext("patientId"), staining=lv.get("staining", ""), intensity=lv.get("intensity", ""),
                           quantity=pt.findtext("quantity") or "", location=pt.findtext("location") or "",
                           diagnosis=next((x for x in desc if "carcinoma" in x.lower()), desc[0] if desc else ""), url=urls[0] if urls else "")


rows = []
for g in SIG + REF:
    entry = ET.parse(f"{H}/xml/{g}.xml").getroot().find("entry")
    cand = []
    for i, ab in enumerate(entry.findall("antibody")):
        tes = {te.get("assayType"): te for te in ab.findall("tissueExpression")}
        if "cancer" not in tes or not list(patients(tes["cancer"], "Prostate cancer")):
            continue
        v = tes.get("tissue").find("verification") if "tissue" in tes else None
        rel = v.text if v is not None else "uncertain"
        cand.append((RANK.get(rel, 4), i, ab.get("id"), rel, tes))
    if not cand:
        print(g, "no antibody with prostate cancer data"); continue
    _, _, abid, rel, tes = sorted(cand)[0]
    pc = list(patients(tes["cancer"], "Prostate cancer"))
    cnt = collections.Counter(p["staining"] for p in pc)
    mode = sorted(cnt.items(), key=lambda kv: (-kv[1], ORD.get(kv[0], 9)))[0][0]
    pick = {"Prostate cancer": first_ok(p for p in pc if p["staining"] == mode)}
    if g in SIG and "tissue" in tes:
        for t in ("Prostate", "Lymph node"):
            pick[t] = first_ok(patients(tes["tissue"], t))
    for t, p in pick.items():
        if p is None:
            print(g, t, "no usable image"); continue
        if t != "Prostate cancer":
            p["diagnosis"] = "Normal tissue"  # SNOMED list of a normal sample can also name the patient's other diagnosis
        raw = p.pop("raw"); out = f"{FG}/{g}_{t.replace(' ', '_')}.jpg"
        subprocess.run(["magick", raw, "-resize", "600x600", "-quality", "85", out], check=True)
        subprocess.run(["magick", raw, "-gravity", "center", "-crop", "1000x1000+0+0", "+repage", "-resize", "600x600", "-quality", "85",
                        out.replace(".jpg", "_zoom.jpg")], check=True)
        rows.append(dict(gene=g, antibody=abid, reliability=rel, tissue=t, mode_staining=mode if t == "Prostate cancer" else "",
                         n_patients=len(pc) if t == "Prostate cancer" else "", **p, file=os.path.relpath(out, R)))
        print(g, abid, rel, t, p["patient"], p["staining"], p["intensity"], p["quantity"], p["location"], p["diagnosis"])
with open(f"{OUT}/ce4_hpa_images.tsv", "w") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
```

### `scripts/tm1_deconv.R`

*50 lines.*


```r
#!/usr/bin/env Rscript
# Aim 1 (TME, digital cytometry): immune / stromal cell estimates for the non-major tumours of TCGA (discovery) and Stockholm, CamCaP,
# DKFZ (validation), with the frozen signature groups (ml12 scores, high = score > cohort median).
# Input values as in the frozen analysis: TCGA log2(TPM + 1) (GDC STAR), DKFZ log2(TPM + 1) (from RPKM), Stockholm / CamCaP Illumina
# log2 expression (full gene sets: data/proc/bulk/<cohort>.rds, not the 11,754-gene ML universe of ml0); each is un-logged (2^x - 1 for TPM, 2^x for arrays) because the methods expect linear-scale input.
# Methods (immunedeconv): TIMER (indication prad), CIBERSORT relative (LM22, user-supplied CIBERSORT.R v1.02, no permutations;
# v1.02 has no absolute mode, so CIBERSORT absolute is not run), quanTIseq, MCP-counter, EPIC, xCell, ESTIMATE. arrays = TRUE for the two Illumina cohorts (quanTIseq / CIBERSORT
# quantile normalisation); quanTIseq and EPIC are designed for TPM and are flagged for the array cohorts.
# Each cohort x method runs in its own R process (quanTIseq segfaulted when run in the same session after CIBERSORT's forked workers):
#   Rscript tm1_deconv.R <cohort> <method> -> results/tme/deconv/<cohort>_<method>.tsv; Rscript tm1_deconv.R (no arguments) prepares the
#   expression, launches all runs and combines them.
# Output: results/tme/tm1_deconv_long.tsv (cohort, sample, method, cell_type, value).
suppressPackageStartupMessages({ library(data.table); library(immunedeconv) })
R <- "/mnt/raid5/martinliu/PRAD"; OUT <- file.path(R, "results/tme"); dir.create(OUT, showWarnings = FALSE)
set_cibersort_binary(file.path(R, "scripts/CIBERSORT/CIBERSORT.R")); set_cibersort_mat(file.path(R, "scripts/CIBERSORT/LM22.txt"))
a <- commandArgs(TRUE); EX <- file.path(R, "data/proc/ml/tm_expr_lin.rds"); DD <- file.path(OUT, "deconv"); dir.create(DD, showWarnings = FALSE)
meth <- c("timer", "cibersort", "quantiseq", "mcp_counter", "epic", "xcell", "estimate")
if (length(a) == 0) {
    grp <- fread(file.path(R, "results/ml/ml12_scores_all.tsv"))[cohort %in% c("TCGA", "Stockholm", "CamCaP", "DKFZ")]
    ## expression on the frozen scale
    TP <- file.path(R, "data/raw/tcga/xena_tpm"); pm <- fread(file.path(TP, "gencode.v36.annotation.gtf.gene.probemap"))
    tp <- fread(file.path(TP, "TCGA-PRAD.star_tpm.tsv.gz")); X <- as.matrix(tp[, -1]); rownames(X) <- pm$gene[match(tp$Ensembl_ID, pm$id)]
    X <- X[!is.na(rownames(X)), grepl("-01A$", colnames(X))]; X <- X[order(-rowMeans(X)), ]; X <- X[!duplicated(rownames(X)), ]
    colnames(X) <- substr(colnames(X), 1, 12); X <- X[, !duplicated(colnames(X))]
    r <- fread(file.path(R, "data/raw/cbioportal/prostate_dkfz_2018/data_mrna_seq_rpkm.txt")); r <- r[!is.na(Hugo_Symbol) & Hugo_Symbol != ""]
    m <- as.matrix(r[, -(1:2)]); m[is.na(m)] <- 0; m <- t(t(m) / colSums(m)) * 1e6; rownames(m) <- r$Hugo_Symbol
    m <- m[order(-rowMeans(m)), ]; m <- m[!duplicated(rownames(m)), ]
    E <- list(TCGA = list(x = 2^X - 1, arrays = FALSE), DKFZ = list(x = m, arrays = FALSE),
              Stockholm = list(x = 2^readRDS(file.path(R, "data/proc/bulk/Stockholm.rds"))$expr, arrays = TRUE),
              CamCaP = list(x = 2^readRDS(file.path(R, "data/proc/bulk/CamCaP.rds"))$expr, arrays = TRUE))
    for (k in names(E)) { x <- E[[k]]$x[, grp[cohort == k, sample]]; E[[k]]$x <- x[rowSums(is.na(x)) == 0, ] }  # 3 array genes carry NAs
    saveRDS(lapply(E, function(e) log2(e$x + !e$arrays)), file.path(R, "data/proc/ml/tm_expr_log2.rds"))  # log2 values reused by TIDE / pathways
    saveRDS(E, EX)
    me_path <- normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
    for (k in names(E)) for (me in meth) {
        st <- system2("/usr/local/bin/Rscript", c(me_path, k, me), stdout = file.path(DD, sprintf("%s_%s.log", k, me)), stderr = file.path(DD, sprintf("%s_%s.err", k, me)))
        message(sprintf("%-9s %-12s exit %d", k, me, st)) }
    res <- rbindlist(lapply(list.files(DD, "\\.tsv$", full.names = TRUE), fread))
    res[, tpm_method_on_array := method %in% c("quantiseq", "epic") & cohort %in% c("Stockholm", "CamCaP")]
    fwrite(res[, .(cohort, sample, method, cell_type, value, tpm_method_on_array)], file.path(OUT, "tm1_deconv_long.tsv"), sep = "\t")
    print(res[, .(n_cell_types = uniqueN(cell_type), n_samples = uniqueN(sample)), by = .(cohort, method)])
} else {
    k <- a[1]; me <- a[2]; E <- readRDS(EX); x <- E[[k]]$x
    wd <- tempfile("cbs"); dir.create(wd); setwd(wd)  # CIBERSORT.R writes CIBERSORT-Results.txt to the working directory
    t0 <- Sys.time(); o <- deconvolute(x, me, tumor = TRUE, arrays = E[[k]]$arrays, indications = rep("prad", ncol(x)))
    message(sprintf("%-9s %-14s %3d cell types  %.1f min", k, me, nrow(o), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    fwrite(melt(as.data.table(o), id.vars = "cell_type", variable.name = "sample", value.name = "value")[, `:=`(cohort = k, method = me)],
           file.path(DD, sprintf("%s_%s.tsv", k, me)), sep = "\t")
}
```

### `scripts/tm2_tide_prep.R`

*8 lines.*


```r
#!/usr/bin/env Rscript
# Writes the TIDE input for tm2_tide.py: log2 expression of the non-major tumours (tm1 output data/proc/ml/tm_expr_log2.rds), each gene
# centred on its within-cohort mean (TIDE's required normalisation), one gzipped tsv per cohort in the directory given as argument 1.
suppressPackageStartupMessages(library(data.table))
dir <- commandArgs(TRUE)[1]; E <- readRDS("/mnt/raid5/martinliu/PRAD/data/proc/ml/tm_expr_log2.rds")
for (k in names(E)) { x <- E[[k]]; x <- x[rowSums(is.na(x)) == 0 & apply(x, 1, sd) > 0, ]; x <- x - rowMeans(x)
    fwrite(data.table(gene = rownames(x), x), file.path(dir, sprintf("tide_in_%s.tsv.gz", k)), sep = "\t") }
```

### `scripts/tm2_tide.py`

*22 lines.*


```python
#!/usr/bin/env python3
"""Aim 1: TIDE (tidepy 1.3.9, cancer type "Other") for the non-major tumours of TCGA, Stockholm, CamCaP and DKFZ.
Input: <scratch>/tide_in_<cohort>.tsv.gz written by tm2_tide_prep.R = log2 expression (log2(TPM + 1) for TCGA / DKFZ, log2 array
values for Stockholm / CamCaP) with each gene centred on its mean within the cohort, which is the TIDE input normalisation; the
built-in normalisation is therefore switched off (ignore_norm=True).
Output: results/tme/tm2_tide.tsv (cohort, sample, TIDE, Dysfunction, Exclusion, MDSC, CAF, TAM M2, CTL, IFNG, MSI Score, CD274, CD8,
Responder, No benefits)."""
import sys
import pandas as pd
from tidepy.pred import TIDE

scratch, out = sys.argv[1], sys.argv[2]
res = []
for k in ["TCGA", "Stockholm", "CamCaP", "DKFZ"]:
    x = pd.read_csv(f"{scratch}/tide_in_{k}.tsv.gz", sep="\t", index_col=0)
    r = TIDE(x, cancer="Other", pretreat=False, vthres=0, ignore_norm=True)
    r.insert(0, "sample", r.index)
    r.insert(0, "cohort", k)
    res.append(r)
    print(k, x.shape, r.shape)
pd.concat(res).to_csv(out, sep="\t", index=False)
```
