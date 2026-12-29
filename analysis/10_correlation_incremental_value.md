# 10. Is the 5-gene signature just GPS or CCP in disguise, and does it add information to them?

Corresponds to v12 **Supplementary S12** ("三個 signature 之間的相關性") and **S13** ("Signature 相對於 GPS／CCP 的額外預後資訊").

- `ml23_signature_correlation.R` (**S12**): per cohort (not pooled), Spearman rho between every pair of the three scores
  (identical input values, no z-scoring, same as the main analysis), rho^2, and the agreement/Cohen's kappa of the median-split
  high/low groups. **Result**: moderate positive correlation everywhere (rho 0.17-0.59) but rho^2 <= 0.35 — i.e. the signature's
  rank ordering is >= 65% independent of GPS/CCP's — and median-split agreement is only 51-74% (kappa 0.03-0.49). Not a
  restatement of GPS or CCP.
- `ml24_build_report_v9.py`: report builder adding S12 to the v8 report (becomes v9).
- `ml25_incremental_value.R` (**S13**): nested Cox models per cohort — base = GPS, or CCP, or GPS+CCP, or clinical+GPS+CCP;
  full = base + the signature's risk group. Reports the signature's adjusted HR, a likelihood-ratio test, and the bootstrap
  Delta-C (1,000 resamples) from adding the signature; also the reverse check (does GPS/CCP add information once the signature
  is already in the model). **Result**: the signature adds information over GPS/CCP in TCGA (training, so inflated) and partly
  in Stockholm (mainly over CCP); not demonstrated in CamCaP or DKFZ (both underpowered, 14 and 18 events).
- `ml26_build_report_v10.py`: report builder adding S13 (becomes v10).


---

## Source code

### `scripts/ml23_signature_correlation.R`

*34 lines.*


```r
#!/usr/bin/env Rscript
# Report v9, supplementary (user request 2026-11-24): how similar is the 5-gene signature to GPS and CCP? If it were nearly the same score,
# novelty would be weak. Each cohort on its own (TCGA training, Stockholm, CamCaP, DKFZ), scores of ml12_scores_all.tsv (same as v3-v8,
# no z-scores). Per pair: Spearman rho (two-sided p, asymptotic), rho^2, and agreement of the median split used in the report (% same group,
# Cohen's kappa).
# Figure: bubble heatmap, pairs x cohorts; circle size = |rho|, colour = -log10 p, rho printed.
# Output: results/ml/ml23_signature_correlation.tsv, figures/ml/v9/corr_bubble.png.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
R <- "/mnt/raid5/martinliu/PRAD"; CO <- c("TCGA", "Stockholm", "CamCaP", "DKFZ")
sc <- fread(file.path(R, "results/ml/ml12_scores_all.tsv"))[cohort %in% CO]
PR <- list(c("Signature", "GPS"), c("Signature", "CCP"), c("GPS", "CCP"))
res <- rbindlist(lapply(CO, function(k) { d <- sc[cohort == k]; rbindlist(lapply(PR, function(p) {
    x <- d[[p[1]]]; y <- d[[p[2]]]; ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
    hx <- x > median(x); hy <- y > median(y); po <- mean(hx == hy); pe <- mean(hx) * mean(hy) + mean(!hx) * mean(!hy)
    data.table(cohort = k, a = p[1], b = p[2], n = nrow(d), rho = unname(ct$estimate), p = ct$p.value, rho2 = unname(ct$estimate)^2,
               agree = po, kappa = (po - pe) / (1 - pe)) })) }))
fwrite(res, file.path(R, "results/ml/ml23_signature_correlation.tsv"), sep = "\t")
print(res, digits = 3)
LB <- c(Signature = "5-gene signature", GPS = "GPS", CCP = "CCP")
res[, pair := factor(paste(LB[a], "vs", LB[b]), levels = rev(sapply(PR, function(p) paste(LB[p[1]], "vs", LB[p[2]]))))]
res[, coh := factor(sprintf("%s\n(n = %d)", cohort, n), levels = unique(sprintf("%s\n(n = %d)", cohort, n)))]
res[, lp := -log10(pmax(p, 1e-300))]
g <- ggplot(res, aes(coh, pair)) + geom_tile(fill = NA, colour = "grey85") +
    geom_point(aes(size = abs(rho), fill = lp), shape = 21, colour = "grey30") +
    geom_text(aes(label = sprintf("%.2f%s", rho, ifelse(p < 0.05, "", " (n.s.)"))), vjust = -3.1, size = 3.4) +
    scale_size_area(limits = c(0, 1), max_size = 22, breaks = c(0.2, 0.4, 0.6, 0.8, 1), name = "|Spearman rho|") +
    scale_fill_gradient(low = "#deebf7", high = "#08306b", limits = c(0, max(res$lp)), name = expression(-log[10]~p)) +
    labs(x = NULL, y = NULL, title = "Correlation between the 5-gene signature, GPS and CCP",
         subtitle = "Spearman correlation within each cohort; number above each circle = rho; n.s. = p >= 0.05",
         caption = "Scores as in the main results (log2 values, no z-scores). Each cohort analysed on its own.") +
    theme_minimal(base_size = 12) + theme(panel.grid = element_blank(), plot.title.position = "plot", plot.caption.position = "plot",
                                           plot.caption = element_text(hjust = 0, colour = "grey40"), plot.margin = margin(14, 10, 8, 8), legend.box.spacing = unit(18, "pt"))
ggsave(file.path(R, "figures/ml/v9/corr_bubble.png"), g, width = 9.5, height = 6.2, dpi = 150, bg = "white")
```

### `scripts/ml24_build_report_v9.py`

*61 lines.*


```python
#!/usr/bin/env python3
"""Report v9 (user request 2026-11-24): v8 + a new supplementary section S12, correlation between the 5-gene signature, GPS and CCP in
each cohort (ml23; bubble heatmap: circle size = |Spearman rho|, colour = -log10 p). Everything else is the saved v8 file (not rebuilt);
the version-history section becomes S13 and gets the v8 change note.
Output: non-major-risk-PRAD/report_signature_training_validation_v9.html."""
import base64, csv

R = "/mnt/raid5/martinliu/PRAD"
V8 = f"{R}/non-major-risk-PRAD/report_signature_training_validation_v8.html"
OUT = f"{R}/non-major-risk-PRAD/report_signature_training_validation_v9.html"
h = open(V8).read()
cr = list(csv.DictReader(open(f"{R}/results/ml/ml23_signature_correlation.tsv"), delimiter="\t"))
LB = {"Signature": "5 基因 signature", "GPS": "GPS", "CCP": "CCP"}


def img(path, alt=""):
    return f'<figure><img src="data:image/png;base64,{base64.b64encode(open(path, "rb").read()).decode()}" alt="{alt}"></figure>'


def pv(x):
    x = float(x)
    return f"{x:.3f}" if x >= 0.001 else f"{x:.1e}"


def sub(old, new):
    global h
    assert h.count(old) == 1, old
    h = h.replace(old, new)


rows = "".join(f'<tr><td>{r["cohort"] if i % 3 == 0 else ""}</td><td>{LB[r["a"]]} vs {LB[r["b"]]}</td><td>{r["n"]}</td><td>{float(r["rho"]):.2f}</td>'
               f'<td>{"<b>" + pv(r["p"]) + "</b>" if float(r["p"]) < 0.05 else pv(r["p"])}</td><td>{float(r["rho2"]):.2f}</td>'
               f'<td>{100 * float(r["agree"]):.0f}%</td><td>{float(r["kappa"]):.2f}</td></tr>' for i, r in enumerate(cr))
sig = [r for r in cr if r["a"] == "Signature"]
rng = lambda b: (min(float(r["rho"]) for r in sig if r["b"] == b), max(float(r["rho"]) for r in sig if r["b"] == b))
gc = [float(r["rho"]) for r in cr if r["a"] == "GPS"]
S12 = f"""<h2 id="s12" class="sec-s">S12. 三個 signature 之間的相關性（第九版新增）</h2>
<p>目的：檢查 5 基因 signature 是否只是 GPS 或 CCP 的翻版；若相關性很高，novelty 就弱。每個 cohort 分開計算（不合併），使用與主要結果相同的分數（log2 值，未做 z-score）。統計量：Spearman rho（雙尾 p）；另列 rho²（排序變異中可共同解釋的比例）與主結果使用的中位數高低分組的一致率及 Cohen's κ。</p>
{img(f"{R}/figures/ml/v9/corr_bubble.png", "Signature correlation bubble heatmap")}
<p class="sub">圓圈大小 = |Spearman rho|，顏色深淺 = −log<sub>10</sub> p（越深越顯著），圓圈上方數字 = rho，n.s. = p ≥ 0.05。</p>
<div class="tw"><table><tr><th>Cohort</th><th>配對</th><th>n</th><th>Spearman rho</th><th>p</th><th>rho²</th><th>高低分組一致率</th><th>Cohen's κ</th></tr>{rows}</table></div>
<ul>
<li><b>5 基因 signature 與 GPS：</b>rho {rng('GPS')[0]:.2f}–{rng('GPS')[1]:.2f}（四個 cohort 皆顯著），rho² 最多 {max(float(r['rho2']) for r in sig if r['b'] == 'GPS'):.2f}。</li>
<li><b>5 基因 signature 與 CCP：</b>rho {rng('CCP')[0]:.2f}–{rng('CCP')[1]:.2f}（Stockholm 不顯著）。</li>
<li><b>參考：GPS 與 CCP 彼此：</b>rho {min(gc):.2f}–{max(gc):.2f}，與 signature 和它們的相關程度相近。</li>
<li><b>解讀：</b>三者都是中度正相關（多數 rho 0.3–0.6），可預期，因為都是預測同一個結果（復發／進展）的分數；但 rho² 都在 0.35 以下，代表 signature 的排序有 65% 以上無法由 GPS 或 CCP 解釋，中位數高低分組約只有 51–74% 一致（κ 0.03–0.49）。因此 signature 不是 GPS 或 CCP 的翻版。需要注意的是，相關性低只說明「不同」，不等於「更好」；預後上是否有額外資訊，要看同時放入 signature 與 GPS／CCP 的模型，這份報告尚未做。</li>
</ul>
"""
sub('<h2 id="s12">S12. 版本變更紀錄（第二版至第七版）</h2>',
    S12 + '<h2 id="s13">S13. 版本變更紀錄（第二版至第八版）</h2>\n<div class="note"><b>第八版的變更：</b>重新編排：主要結果集中在前，細節移到 Supplementary；新增各基因 KM 與統計量、多變項 Cox forest plot、S1（signature 套用到全部 TCGA-PRAD）。第七版全部內容移到 S2–S11。</div>')
sub('<li><a href="#s12">S12. 版本變更紀錄</a></li>', '<li><a href="#s12">S12. 三個 signature 的相關性</a></li><li><a href="#s13">S13. 版本變更紀錄</a></li>')
sub("<title>5-Gene Signature Report v8</title>", "<title>5-Gene Signature Report v9</title>")
sub("training 與 validation 報告（第八版）</h1>", "training 與 validation 報告（第九版）</h1>")
sub("Non-major risk PRAD biomarker exploration · 2026-11-19 ·", "Non-major risk PRAD biomarker exploration · 2026-11-24 ·")
a = h.index('<div class="note"><b>第八版的變更：</b>'); b = h.index("</div>", a) + 6
h = h[:a] + '<div class="note"><b>第九版的變更：</b>新增 Supplementary S12：5 基因 signature、GPS、CCP 三者之間的相關性（每個 cohort 分開，Spearman；圓圈大小為 |rho|、顏色為 p 值的熱圖）。其餘內容與第八版相同（取自已存檔的第八版檔案，未重新產生）；版本變更紀錄改為 S13。S2–S11 內文中的「第 n 節」為第七版編號，即 S(n+2)。</div>' + h[b:]
sub("<code>scripts/ml22_build_report_v8.py</code>（本報告；S2–S11 取自已存檔的第七版）",
    "<code>scripts/ml22_build_report_v8.py</code>（第八版；S2–S11 取自已存檔的第七版）、<code>scripts/ml23_signature_correlation.R</code>（S12）、<code>scripts/ml24_build_report_v9.py</code>（本報告，以已存檔的第八版為底）")
open(OUT, "w").write(h)
print(OUT, len(h))
```

### `scripts/ml25_incremental_value.R`

*59 lines.*


```r
#!/usr/bin/env Rscript
# Report v10, supplementary (user request 2026-11-27): does the 5-gene signature add prognostic information to GPS / CCP?
# Each cohort on its own (TCGA training, Stockholm, CamCaP, DKFZ), 60-month truncation, high vs low = above vs at/below the cohort median,
# scores of ml12_scores_all.tsv (as v3-v9, no z-scores).
# Nested Cox models, base = comparator(s), full = base + signature group:
#   GPS | CCP | GPS + CCP | clinical + GPS + CCP (clinical = Grade Group 1-5 factor + pT3 as ml14 / ml21; CamCaP GG only).
# Per model: signature HR (95% CI, Wald p) adjusted for the base, likelihood-ratio test of adding the signature, Harrell's C-index of base
# and full model and Delta C with a 1000-sample bootstrap 95% CI (percentile, resampling patients, both models refitted).
# Reverse check: LR p of adding GPS / CCP to a signature-only model.
# Output: results/ml/ml25_incremental_value.tsv, figures/ml/v10/incremental_value.png.
suppressPackageStartupMessages({ library(data.table); library(survival); library(ggplot2); library(patchwork) })
R <- "/mnt/raid5/martinliu/PRAD"; CO <- c("TCGA", "Stockholm", "CamCaP", "DKFZ"); TRUNC_M <- 60; NB <- 1000
D <- readRDS(file.path(R, "data/proc/ml/ml0_data.rds"))$D
sc <- fread(file.path(R, "results/ml/ml12_scores_all.tsv"))[cohort %in% CO]
dat <- rbindlist(lapply(CO, function(k) merge(sc[cohort == k], D[[k]]$clin[, .(sample, gg, pT3)], by = "sample", sort = FALSE)))
dat[, `:=`(event = as.integer(event == 1 & time <= TRUNC_M), time = pmin(time, TRUNC_M))]
dat[, gg5 := factor(pmin(gg, 5))]
for (s in c("Signature", "GPS", "CCP")) dat[, paste0(s, "_hi") := as.integer(get(s) > median(get(s))), by = cohort]
fit <- function(d, v) suppressWarnings(coxph(as.formula(paste("Surv(time, event) ~", paste(v, collapse = " + "))), d))
cidx <- function(m) unname(m$concordance["concordance"])
BASES <- list("GPS" = "GPS_hi", "CCP" = "CCP_hi", "GPS + CCP" = c("GPS_hi", "CCP_hi"), "Clinical + GPS + CCP" = c("CLIN", "GPS_hi", "CCP_hi"))
set.seed(20261127)
res <- rbindlist(lapply(CO, function(k) {
    d0 <- dat[cohort == k]; clin <- if (sum(!is.na(d0$pT3)) > 0.8 * nrow(d0)) c("gg5", "pT3") else "gg5"
    rbindlist(lapply(names(BASES), function(bn) {
        b <- unlist(lapply(BASES[[bn]], function(x) if (x == "CLIN") clin else x)); f <- c(b, "Signature_hi")
        d <- d0[complete.cases(d0[, f, with = FALSE])]
        m0 <- fit(d, b); m1 <- fit(d, f); s1 <- summary(m1)
        lr <- 2 * (m1$loglik[2] - m0$loglik[2]); df <- length(coef(m1)) - length(coef(m0))
        rev <- setdiff(b, clin); mr0 <- fit(d, c(intersect(b, clin), "Signature_hi")); mr1 <- m1
        lr_r <- 2 * (mr1$loglik[2] - mr0$loglik[2])
        bt <- replicate(NB, { i <- sample(nrow(d), replace = TRUE); di <- d[i]
            if (sum(di$event) < 2) return(NA_real_)
            tryCatch(cidx(fit(di, f)) - cidx(fit(di, b)), error = function(e) NA_real_) })
        data.table(cohort = k, base = bn, adjusted_for = paste(b, collapse = " + "), n = nrow(d), events = sum(d$event),
                   sig_HR = s1$conf.int["Signature_hi", 1], sig_lo = s1$conf.int["Signature_hi", 3], sig_hi = s1$conf.int["Signature_hi", 4],
                   sig_p = s1$coefficients["Signature_hi", 5], LR_chisq = lr, LR_p = pchisq(lr, df, lower.tail = FALSE),
                   C_base = cidx(m0), C_full = cidx(m1), dC = cidx(m1) - cidx(m0),
                   dC_lo = quantile(bt, 0.025, na.rm = TRUE), dC_hi = quantile(bt, 0.975, na.rm = TRUE), n_boot = sum(!is.na(bt)),
                   reverse_LR_p = pchisq(lr_r, length(rev), lower.tail = FALSE)) })) }))
fwrite(res, file.path(R, "results/ml/ml25_incremental_value.tsv"), sep = "\t")
options(width = 220); print(res[, .(cohort, base, n, events, sig_HR, sig_lo, sig_hi, sig_p, LR_p, C_base, C_full, dC, dC_lo, dC_hi, reverse_LR_p)], digits = 3)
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
    geom_text(aes(label = sprintf("%.3f → %.3f", C_base, C_full)), vjust = -0.9, size = 3) +
    scale_colour_manual(values = c(`TRUE` = "#b2182b", `FALSE` = "grey45"), labels = c(`TRUE` = "95% CI > 0", `FALSE` = "95% CI includes 0"), name = NULL) +
    facet_wrap(~cohort, nrow = 1) + labs(x = "Δ C-index when the signature is added (bootstrap 95% CI); label = C base → C with signature", y = "Base model",
    title = "B. Gain in C-index from adding the signature") + theme_bw(base_size = 11) + theme(legend.position = "top")
ggsave(file.path(R, "figures/ml/v10/incremental_value.png"), pa / pb + plot_annotation(caption = "Each cohort on its own; 60-month follow-up; Cox models; TCGA = training cohort (apparent, optimistic). Clinical = Grade Group (1–5) + pT3; CamCaP: Grade Group only."),
       width = 14, height = 9, dpi = 150, bg = "white")
```

### `scripts/ml26_build_report_v10.py`

*72 lines.*


```python
#!/usr/bin/env python3
"""Report v10 (user request 2026-11-27): v9 + new supplementary section S13, incremental prognostic value of the 5-gene signature over
GPS / CCP (ml25: nested Cox, LR test, Delta C-index with bootstrap CI, each cohort on its own). Everything else is the saved v9 file
(not rebuilt); version history becomes S14 and gets the v9 change note.
Output: non-major-risk-PRAD/report_signature_training_validation_v10.html."""
import base64, csv

R = "/mnt/raid5/martinliu/PRAD"
V9 = f"{R}/non-major-risk-PRAD/report_signature_training_validation_v9.html"
OUT = f"{R}/non-major-risk-PRAD/report_signature_training_validation_v10.html"
h = open(V9).read()
rs = list(csv.DictReader(open(f"{R}/results/ml/ml25_incremental_value.tsv"), delimiter="\t"))
BN = {"GPS": "GPS", "CCP": "CCP", "GPS + CCP": "GPS + CCP", "Clinical + GPS + CCP": "臨床因子 + GPS + CCP"}


def img(path, alt=""):
    return f'<figure><img src="data:image/png;base64,{base64.b64encode(open(path, "rb").read()).decode()}" alt="{alt}"></figure>'


def pv(x):
    x = float(x)
    return f"{x:.3f}" if x >= 0.001 else f"{x:.1e}"


b = lambda s, c: f"<b>{s}</b>" if c else s


def sub(old, new):
    global h
    assert h.count(old) == 1, old
    h = h.replace(old, new)


rows = "".join(
    f'<tr><td>{r["cohort"] if i % 4 == 0 else ""}</td><td>{BN[r["base"]]}</td><td>{r["n"]}／{r["events"]}</td>'
    f'<td>{b(f"{float(r[chr(115)+"ig_HR"]):.2f} ({float(r["sig_lo"]):.2f}–{float(r["sig_hi"]):.2f})", float(r["sig_p"]) < 0.05)}</td>'
    f'<td>{b(pv(r["sig_p"]), float(r["sig_p"]) < 0.05)}</td><td>{b(pv(r["LR_p"]), float(r["LR_p"]) < 0.05)}</td>'
    f'<td>{float(r["C_base"]):.3f} → {float(r["C_full"]):.3f}</td>'
    f'<td>{b(f"{float(r[chr(100)+"C"]):+.3f} ({float(r["dC_lo"]):+.3f} to {float(r["dC_hi"]):+.3f})", float(r["dC_lo"]) > 0)}</td>'
    f'<td>{pv(r["reverse_LR_p"])}</td></tr>' for i, r in enumerate(rs))
S13 = f"""<h2 id="s13" class="sec-s">S13. Signature 相對於 GPS／CCP 的額外預後資訊（第十版新增）</h2>
<p>問題：S12 顯示 signature 與 GPS、CCP 中度相關。這一節檢查在已知 GPS、CCP（以及臨床因子）之後，signature 是否還有額外的預後資訊。每個 cohort 分開分析，60 個月截斷，高低風險以各 cohort 中位數切分（與主要結果相同，未做 z-score）。</p>
<ul>
<li><b>巢狀 Cox 模型：</b>基準模型 = GPS、CCP、GPS + CCP、或臨床因子 + GPS + CCP（臨床因子 = Grade Group 1–5 + pT3，與主要結果的多變項模型相同；CamCaP 只有 GG）；完整模型 = 基準模型 + signature 高低組。</li>
<li><b>統計量：</b>完整模型中 signature 的 HR（95% CI）與 p；加入 signature 的概似比檢定（LR test）p；Harrell's C-index 從基準到完整模型的變化（ΔC），95% CI 由 1000 次 bootstrap（重抽病人、兩個模型都重新擬合）的百分位數取得。</li>
<li><b>反向檢查：</b>在 signature（加臨床因子時含臨床因子）模型中再加入 GPS／CCP 的 LR p，看 GPS／CCP 是否對 signature 有額外資訊。</li>
</ul>
{img(f"{R}/figures/ml/v10/incremental_value.png", "Incremental value")}
<p class="sub">A：校正 GPS／CCP（與臨床因子）後的 signature HR，紅點 p &lt; 0.05。B：加入 signature 後 C-index 的變化與 bootstrap 95% CI，紅點 CI 不含 0；點上標示基準 C → 加入 signature 後的 C。</p>
<div class="tw"><table><tr><th>Cohort</th><th>基準模型（校正）</th><th>n／事件</th><th>Signature HR（95% CI）</th><th>p</th><th>LR test p</th><th>C-index 基準 → 加入 signature</th><th>ΔC（95% CI）</th><th>反向：加入 GPS／CCP 的 LR p</th></tr>{rows}</table></div>
<ul>
<li><b>TCGA（training）：</b>不論校正 GPS、CCP、兩者或再加臨床因子，signature 都顯著（HR 3.39–4.07，p ≤ 3.0e-4），C-index 增加 0.04–0.12，CI 皆不含 0；反向加入 GPS／CCP 都不顯著。但 TCGA 是建立 signature 的資料，這些是表面（apparent）表現，會高估。</li>
<li><b>Stockholm：</b>校正 CCP（HR 2.79，p 0.006）與 GPS + CCP（HR 2.60，p 0.032）後仍顯著；校正 GPS 後 p 0.066，再加臨床因子後 p 0.094。相對 GPS 或 CCP 單獨，ΔC 的 CI 不含 0（+0.048、+0.081）；相對 GPS + CCP 或再加臨床因子則含 0。</li>
<li><b>CamCaP：</b>所有模型都不顯著（HR 1.69–2.32，p 0.14–0.39），ΔC 約 0，CI 含 0。只有 14 個事件，檢定力很低。</li>
<li><b>DKFZ：</b>所有模型都不顯著；校正 GPS 後 HR 降到 1.31（p 0.60）。反向檢查中 GPS 對 signature 有顯著額外資訊（p 0.0016），在這個 cohort 中 GPS 較強（主要結果中 GPS HR 6.54）。</li>
<li><b>整體：</b>signature 相對於 GPS／CCP 的額外資訊在 training 清楚、在 Stockholm 部分成立（主要是相對於 CCP），在 CamCaP 與 DKFZ 未能證實。validation 三個 cohort 事件數少（32、14、18），無法排除檢定力不足，但目前的證據不足以宣稱 signature 在 GPS／CCP 之外普遍有額外預後價值。</li>
<li><b>注意：</b>CamCaP、DKFZ 的 GG1 在 60 個月內無事件，含臨床因子的模型中 GG 係數無法估計（與主要結果相同），C-index 與 signature HR 仍可計算。</li>
</ul>
"""
sub('<h2 id="s13">S13. 版本變更紀錄（第二版至第八版）</h2>',
    S13 + '<h2 id="s14">S14. 版本變更紀錄（第二版至第九版）</h2>\n<div class="note"><b>第九版的變更：</b>新增 Supplementary S12：5 基因 signature、GPS、CCP 三者之間的相關性（每個 cohort 分開，Spearman；圓圈大小為 |rho|、顏色為 p 值的熱圖）。</div>')
sub('<li><a href="#s13">S13. 版本變更紀錄</a></li>', '<li><a href="#s13">S13. 相對 GPS／CCP 的額外預後資訊</a></li><li><a href="#s14">S14. 版本變更紀錄</a></li>')
sub("<title>5-Gene Signature Report v9</title>", "<title>5-Gene Signature Report v10</title>")
sub("training 與 validation 報告（第九版）</h1>", "training 與 validation 報告（第十版）</h1>")
sub("Non-major risk PRAD biomarker exploration · 2026-11-24 ·", "Non-major risk PRAD biomarker exploration · 2026-11-27 ·")
a = h.index('<div class="note"><b>第九版的變更：</b>'); e = h.index("</div>", a) + 6
h = h[:a] + '<div class="note"><b>第十版的變更：</b>新增 Supplementary S13：signature 加入 GPS／CCP（及臨床因子）後的額外預後資訊（每個 cohort 分開；巢狀 Cox、LR test、C-index 變化與 bootstrap CI）。其餘內容與第九版相同（取自已存檔的第九版檔案，未重新產生）；版本變更紀錄改為 S14。S2–S11 內文中的「第 n 節」為第七版編號，即 S(n+2)。</div>' + h[e:]
sub("<code>scripts/ml24_build_report_v9.py</code>（本報告，以已存檔的第八版為底）",
    "<code>scripts/ml24_build_report_v9.py</code>（第九版，以已存檔的第八版為底）、<code>scripts/ml25_incremental_value.R</code>（S13）、<code>scripts/ml26_build_report_v10.py</code>（本報告，以已存檔的第九版為底）")
open(OUT, "w").write(h)
print(OUT, len(h))
```
