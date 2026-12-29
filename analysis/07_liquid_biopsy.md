# 07. Could the signature be measured from a blood draw instead of tissue?

Corresponds to v12 **Supplementary S8** ("臨床落地評估：能否以抽血量測 signature").

- `ld1_gtex_tissue_blood.R`: **GTEx v10**, the 246 donors with both normal-prostate and whole-blood RNA-seq. Per gene (and for
  the signature score computed in each tissue with the locked weights): median TPM in each tissue, % of blood samples with
  TPM >= 1, Spearman rho of log2(TPM+1) between a donor's two tissues, and that rho's percentile against the genome-wide
  reference distribution (genes with median TPM >= 1 in both tissues; positive controls ERAP2, GSTM1 — expression null alleles
  shared across tissues, so correlation is expected to be strong — confirm the design can detect a real tissue-blood link).
  **Result**: signature-score tissue-blood rho = +0.14 (38th percentile); the genes measured in blood are reflecting the blood
  cells themselves, not the prostate.
- `ld2_ctc.R`: three public prostate-cancer **circulating tumour cell (CTC)** transcriptome datasets —
  **GSE67980** (Miyamoto et al., *Science* 2015; 77 lineage-confirmed single CTCs, main), **GSE153514** (León-Mateos et al.,
  *J Clin Med* 2020; EpCAM-enriched blood, 9 mCRPC patients + 6 healthy-donor backgrounds), **GSE115501** (Liu et al., *Cancers*
  2019; 136 cells, fails the epithelial-identity QC here and is excluded from interpretation). Per gene: detection rate, and
  (for GSE67980) detection vs. a gene's TCGA expression level, to calibrate how low-expression genes fare in this assay type.
  **Result**: no patient has all 5 genes detected even after summing all of a patient's CTCs; the EpCAM-enriched samples cannot
  separate two of the five genes (GHDC, RPS6KA4) from the healthy-donor leukocyte background.
- `ml19_liquid_section.py`: the Python section-builder imported by `ml15_build_report_v2.py` (report v6) that turns `ld1`/`ld2`
  output into the S8 HTML section.

**Conclusion (v12 S8.4)**: whole blood is not usable (reflects blood cells, not prostate); CTC-based measurement has low current
feasibility (genes are mid/low expression, below what single-cell/low-input CTC transcriptomics reliably detects).


---

## Source code

### `scripts/ml19_liquid_section.py`

*149 lines.*


```python
"""Report v6 section (imported by ml15_build_report_v2.py when V6=1): clinical translation, can the signature be measured in blood instead
of prostate tissue (user requests 2026-11-13 and 2026-11-16). Reads ld1 (GTEx v10 prostate vs whole blood) and ld2 (public prostate CTC
transcriptomes); returns the HTML of the section. Figures are embedded as base64."""
import base64, csv, gzip, statistics

R = "/mnt/raid5/martinliu/PRAD"
LQ, FG = f"{R}/results/liquid", f"{R}/figures/liquid"
SIG = ["FEN1", "RPS6KA4", "PTER", "GHDC", "SLC16A9"]
W = {"FEN1": "+0.533", "RPS6KA4": "+0.527", "PTER": "−0.400", "GHDC": "−0.377", "SLC16A9": "−0.314"}


def rd(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def b64(path):
    with open(path, "rb") as f:
        return f"data:image/png;base64,{base64.b64encode(f.read()).decode()}"


def table(head, rows, num_from=1):
    h = "".join(f'<th{" class=n" if i >= num_from else ""}>{c}</th>' for i, c in enumerate(head))
    b = "".join("<tr>" + "".join(f'<td{" class=n" if i >= num_from else ""}>{c}</td>' for i, c in enumerate(r)) + "</tr>" for r in rows)
    return f'<div class="tw"><table><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table></div>'


def pv(x):
    x = float(x)
    if x == 0:
        return "&lt; 10<sup>−300</sup>"
    if x < 1e-3:
        m, e = f"{x:.1e}".split("e")
        return f"{m}×10<sup>{int(e)}</sup>"
    return f"{x:.3f}" if x < 0.1 else f"{x:.2f}"


def fig(name, alt):
    return f'<figure><img src="{b64(f"{FG}/{name}")}" alt="{alt}"></figure>'


def gtex_part():
    g = {r["gene"]: r for r in rd(f"{LQ}/ld1_gtex_gene.tsv")}
    with gzip.open(f"{LQ}/ld1_gtex_allgenes_rho.tsv.gz", "rt") as f:
        allr = sorted(float(r["rho"]) for r in csv.DictReader(f, delimiter="\t"))
    q = lambda a: allr[min(len(allr) - 1, int(a * len(allr)))]
    lab = {"KLK3": "KLK3（攝護腺特異）", "ERAP2": "ERAP2（陽性對照）", "GSTM1": "GSTM1（陽性對照）", "Signature score": "<b>Signature 分數</b>"}
    rows = []
    for k in SIG + ["Signature score", "KLK3", "ERAP2", "GSTM1"]:
        r = g[k]
        tpm = lambda x: f"{float(x):.1f}" if x not in ("", "NA") else "—"
        rows.append([lab.get(k, f"<b>{k}</b>"), tpm(r["prostate_median_tpm"]), tpm(r["blood_median_tpm"]),
                     f'{float(r["blood_pct_tpm_ge1"]):.0f}%' if r["blood_pct_tpm_ge1"] not in ("", "NA") else "—",
                     f'{float(r["rho"]):+.2f}', pv(r["p"]), f'{float(r["percentile"]):.0f}' if r["percentile"] not in ("", "NA") else "—"])
    t = table(["基因", "攝護腺中位 TPM", "全血中位 TPM", "全血 TPM ≥ 1 的比例", "組織–血液 ρ", "p", "全基因組百分位"], rows)
    return f"""<h3>6.2 同一人的攝護腺組織與全血（GTEx v10）</h3>
<p>GTEx v10 中同一位捐贈者同時有正常攝護腺與全血 RNA-seq 者 <b>{g["FEN1"]["n"]} 人</b>。每個基因以 log2(TPM + 1) 計算組織與血液的 Spearman ρ；signature 分數以鎖定權重在兩種組織各自計算後再求相關。
參考分布：兩種組織中位 TPM 都 ≥ 1 的 {len(allr):,} 個基因的 ρ（中位 {statistics.median(allr):.2f}、第 95 百分位 {q(0.95):.2f}、第 99 百分位 {q(0.99):.2f}）。
陽性對照 ERAP2、GSTM1 的表現由常見的失去表現型等位基因決定，各組織都一樣，應該有強相關；KLK3 是攝護腺特異基因。</p>
{t}
{fig("ld1_gtex_scatter.png", "GTEx prostate vs whole blood scatter plots")}
<p>陽性對照有強相關（ρ {float(g["ERAP2"]["rho"]):.2f}、{float(g["GSTM1"]["rho"]):.2f}），表示這個設計偵測得到組織與血液的相關。5 個基因與 signature 分數的相關都很弱（ρ ≤ {max(float(g[k]["rho"]) for k in SIG):.2f}，分數 {float(g["Signature score"]["rho"]):.2f}），落在全基因組分布的中段。
FEN1、RPS6KA4、GHDC 在全血有表現，但這是血球本身的表現；SLC16A9 在全血幾乎不表現。結論：<b>全血 mRNA 反映的是血球，不是攝護腺組織</b>。</p>"""


def ctc_part():
    G = {(r["dataset"], r["group"], r["gene"]): r for r in rd(f"{LQ}/ld2_ctc_gene.tsv")}
    qc = {(r["dataset"], r["group"], r["markers"]): float(r["pct_detected"]) for r in rd(f"{LQ}/ld2_ctc_qc.tsv")}
    sc = {(r["dataset"], r["group"]): r for r in rd(f"{LQ}/ld2_ctc_score_summary.tsv")}
    cal = {(r["dataset"], r["group"], r["tcga_tpm_bin"]): float(r["median_pct"]) for r in rd(f"{LQ}/ld2_ctc_calibration.tsv")}
    srows = rd(f"{LQ}/ld2_ctc_score.tsv")
    pooled = [r for r in srows if r["group"] == "CTC pooled per patient"]
    # datasets / QC
    dsr = [
        ["<b>GSE67980</b>（Miyamoto et al., Science 2015）", "攝護腺癌 13 人（其中 2 人為 CSPC，共 4 顆細胞；其餘 CRPC）；CTC-iChip 分離後挑單顆細胞",
         "77 顆確認攝護腺來源 CTC；對照：5 顆病人白血球、12 個原發腫瘤（bulk）、30 顆細胞株", "單細胞 RNA-seq（SOLiD），作者的 read counts → TPM",
         f'上皮 {qc[("GSE67980", "CTC (lineage-confirmed)", "Epithelial")]:.0f}%／白血球 {qc[("GSE67980", "CTC (lineage-confirmed)", "Leukocyte")]:.0f}%', "主要分析"],
        ["<b>GSE153514</b>（León-Mateos et al., J Clin Med 2020）", "mCRPC 9 人（基線與惡化各一次）；健康人 6 人",
         "7.5 mL 血以 EpCAM 磁珠富集；健康人血以同流程處理 = 非特異抓到的血球背景", "Agilent 4x44K，作者發布的 quantile 標準化訊號（濾除的點 = 測不到）",
         f'上皮 {qc[("GSE153514", "CTC enriched (baseline)", "Epithelial")]:.0f}%（健康人 {qc[("GSE153514", "Healthy-donor background", "Epithelial")]:.0f}%）／白血球 100%', "主要分析"],
        ["<b>GSE115501</b>（Liu et al., Cancers 2019）", "攝護腺癌 10 人，136 顆標記為 CTC 的單細胞", "無對照", "單細胞 RNA-seq，RSEM TPM",
         f'上皮 {qc[("GSE115501", "CTC (single)", "Epithelial")]:.1f}%／白血球 {qc[("GSE115501", "CTC (single)", "Leukocyte")]:.0f}%', "<b>QC 不合格</b>，不解讀"],
    ]
    t_ds = table(["資料集", "病人", "樣本", "平台／數值", "細胞身分 QC（偵測率）", "使用"], dsr, num_from=9)
    # per-gene detection
    cols = [("GSE67980", "CTC (lineage-confirmed)", "單顆 CTC"), ("GSE67980", "CTC pooled per patient", "CTC 依病人合併"),
            ("GSE67980", "Leukocyte (single)", "單顆白血球"), ("GSE67980", "Primary tumour (bulk)", "原發腫瘤 bulk"),
            ("GSE153514", "CTC enriched (baseline)", "富集，病人基線"), ("GSE153514", "Healthy-donor background", "富集，健康人背景")]
    head = ["基因（TCGA 中位 TPM）"] + [f"{a}<br>{c}" for a, b, c in cols]
    rows = []
    for gname in SIG + ["KLK3", "AR", "EPCAM", "PTPRC"]:
        r0 = G[("GSE67980", "CTC (lineage-confirmed)", gname)]
        lab = (f"<b>{gname}</b>" if gname in SIG else gname) + f'（{float(r0["tcga_median_tpm"]):.0f}）'
        rows.append([lab] + [f'{float(G[(a, b, gname)]["pct_detected"]):.0f}%' if (a, b, gname) in G else "—" for a, b, c in cols])
    t_det = table(head, rows)
    n_ctc = G[("GSE67980", "CTC (lineage-confirmed)", "FEN1")]["n"]
    # calibration sentence
    c1 = lambda grp, b: cal[("GSE67980", grp, b)]
    # pooled per patient
    prow = sorted(pooled, key=lambda r: -int(r["n_genes_detected"]))
    ncell = {r["donor"]: 0 for r in pooled}
    for r in srows:
        if r["dataset"] == "GSE67980" and r["group"] == "CTC (lineage-confirmed)":
            ncell[r["donor"]] = ncell.get(r["donor"], 0) + 1
    t_pool = table(["病人", "疾病狀態", "CTC 數", "偵測到的 signature 基因數（/5）"],
                   [[r["donor"], r["donor_type"], ncell[r["donor"]], r["n_genes_detected"]] for r in prow])
    max_det = max(int(r["n_genes_detected"]) for r in pooled)
    gb = lambda g, grp: float(G[("GSE153514", grp, g)]["pct_detected"])
    return f"""<h3>6.3 循環腫瘤細胞（CTC）</h3>
<p>全血 RNA 被血球主導，因此改看「從血中抓出的腫瘤細胞」。沒有公開資料同時有同一病人的 CTC 與原發腫瘤，所以無法算組織–CTC 相關；這裡回答的是：<b>這 5 個基因在 CTC 中測不測得到，能否和血球背景區分</b>。三個公開的攝護腺癌 CTC 轉錄體資料集：</p>
{t_ds}
<p class="sub">細胞身分 QC：上皮標記 = KRT8、KRT18、EPCAM、KLK3；白血球標記 = PTPRC、CD74、LYZ（GSE115501 另含 IGKC）。GSE115501 的 136 顆細胞以免疫球蛋白、CD74、LYZ 轉錄本為主，KRT8／KRT18／KLK3 幾乎都測不到，不是攝護腺上皮細胞，因此不納入解讀（圖中仍列出）。</p>
<h4>各基因的偵測率</h4>
{t_det}
<p class="sub">偵測：GSE67980 為 TPM ≥ 1；GSE153514 為作者未濾除（訊號可與背景區分）。括號內為該基因在 TCGA 訓練組腫瘤的中位 TPM。GSE67980 單顆 CTC n = {n_ctc}；白血球 n = 5；原發腫瘤 n = 12。</p>
{fig("ld2_ctc_genes.png", "Signature and reference genes in CTC datasets")}
<h4>偵測率與基因在組織中的表現量（檢測靈敏度）</h4>
<p>把每個基因依其在 TCGA 腫瘤的中位 TPM 分組，計算每組基因在 CTC 中的偵測率，就能看出這種檢測方式需要多高的表現量。5 個 signature 基因在 TCGA 的中位 TPM 只有 11–62，
在 GSE67980 單顆 CTC 中，TPM 10–30 的基因中位偵測率只有 {c1("CTC (lineage-confirmed)", "10-30"):.0f}%、30–100 為 {c1("CTC (lineage-confirmed)", "30-100"):.0f}%；要到 TPM ≥ 1000（例如 KLK3）才有 {c1("CTC (lineage-confirmed)", ">=1000"):.0f}%。
同一套流程連原發腫瘤 bulk 都測不到這 5 個基因（低起始量的擴增流程）。</p>
{fig("ld2_ctc_calibration.png", "Detection rate vs TCGA expression")}
<h4>依病人合併 CTC（模擬臨床檢測把一位病人的 CTC 一起測）</h4>
<p>把同一病人所有確認的 CTC 的 reads 加總後再算 TPM（13 人）：沒有任何一位病人 5 個基因全部測得到，最多 {max_det} 個；無法計算完整的 signature 分數。</p>
{t_pool}
<h4>EpCAM 富集（GSE153514）：能否和血球背景區分</h4>
<p>富集後的樣本仍以白血球為主（PTPRC 訊號 log2 ≈ 16，病人與健康人相同）。KLK3 在病人 {gb("KLK3", "CTC enriched (baseline)"):.0f}% 測得、健康人 {gb("KLK3", "Healthy-donor background"):.0f}%（EPCAM {gb("EPCAM", "CTC enriched (baseline)"):.0f}% vs {gb("EPCAM", "Healthy-donor background"):.0f}%），表示高表現的攝護腺／上皮基因可以從背景中分辨出來；AR 則不行（{gb("AR", "CTC enriched (baseline)"):.0f}% vs {gb("AR", "Healthy-donor background"):.0f}%）。
但 signature 基因不行：GHDC（病人 {gb("GHDC", "CTC enriched (baseline)"):.0f}%、健康人 {gb("GHDC", "Healthy-donor background"):.0f}%）與 RPS6KA4（{gb("RPS6KA4", "CTC enriched (baseline)"):.0f}%、{gb("RPS6KA4", "Healthy-donor background"):.0f}%）在健康人背景中一樣測得到，來源是血球；
FEN1、PTER、SLC16A9 在病人分別只有 {gb("FEN1", "CTC enriched (baseline)"):.0f}%、{gb("PTER", "CTC enriched (baseline)"):.0f}%、{gb("SLC16A9", "CTC enriched (baseline)"):.0f}% 測得（健康人 {gb("FEN1", "Healthy-donor background"):.0f}%、{gb("PTER", "Healthy-donor background"):.0f}%、{gb("SLC16A9", "Healthy-donor background"):.0f}%）。沒有任何樣本 5 個基因都有值，無法計算分數。</p>"""


def build():
    return f"""<h2 id="liquid">6. 臨床落地評估：能否以抽血量測 signature（第六版新增）</h2>
<p>目的：評估未來能否以抽血取代手術或切片取得的組織來量測這個 signature。需要回答兩個問題：(1) 血液中的表現量是否反映組織中的表現量；(2) 若血液本身不行，從血中抓出的腫瘤細胞（CTC）能否量到這 5 個基因。</p>
<h3>6.1 資料集搜尋</h3>
<ul>
<li>GEO 與文獻搜尋沒有找到「同一批攝護腺癌病人同時有腫瘤組織與血液轉錄體」且公開可下載的資料。</li>
<li>最接近者：Casanova-Salas et al., Cancer Cell 2024（<a href="https://doi.org/10.1016/j.ccell.2024.06.003">doi:10.1016/j.ccell.2024.06.003</a>）有血漿 EV-RNA 與同一病人的 mCRPC 切片，但 GEO（GSE221709）只公開細胞株資料；GSE297652 為 5 個轉移病灶與 7 份 PBMC 的單細胞資料（PBMC 不含腫瘤細胞）；GSE37199 只有全血；GSE67980、GSE153514、GSE115501 為 CTC，沒有配對原發腫瘤。</li>
<li>因此以兩種替代設計評估：GTEx 同一人的正常攝護腺與全血（6.2），以及公開 CTC 資料（6.3）。</li>
</ul>
{gtex_part()}
{ctc_part()}
<h3>6.4 結論與限制</h3>
<ul>
<li><b>全血 mRNA：不可行。</b>血中這些基因的表現來自血球，與攝護腺組織的表現量幾乎無關（signature 分數 ρ 0.14）。</li>
<li><b>CTC：以目前的公開資料與技術，可行性低。</b>5 個基因在組織中屬於中低表現量（TPM 11–62），低於單細胞或低起始量 CTC 轉錄體的偵測下限；合併病人的 CTC 後仍沒有人 5 個基因全部測得；EpCAM 富集後的樣本以白血球為主，GHDC、RPS6KA4 的訊號主要來自背景血球。</li>
<li><b>對照：高表現的攝護腺特異基因 KLK3 在 CTC 中可以測到並與背景區分</b>（GSE67980 單顆 CTC 96%；GSE153514 病人 67%、健康人 0%）。這表示 CTC 可以量到高表現、攝護腺特異的基因，但不代表這個 5 基因 signature 可以用 CTC 量測。</li>
<li><b>限制：</b>GTEx 是正常攝護腺；CTC 資料全部來自轉移性疾病（CSPC 只有 4 顆細胞），本研究的對象是局部攝護腺癌，局部疾病血中的 CTC 更少；沒有同一病人 CTC 與原發腫瘤的配對資料；血漿 cfRNA／EV-RNA 沒有可用的公開病人資料，未評估。若要繼續，需要以標靶 RT-qPCR 或 targeted RNA-seq 在 CTC 或 EV-RNA 上做前瞻性的配對研究。</li>
</ul>"""
```

### `scripts/ld1_gtex_tissue_blood.R`

*51 lines.*


```r
#!/usr/bin/env Rscript
# Clinical translation (user request 2026-11-13): could the signature be measured in blood instead of prostate tissue?
# No open-access prostate-cancer dataset with tumour tissue and blood transcriptomes from the same patients was found (searched GEO,
# literature; the closest, plasma EV-RNA with matched biopsies, Casanova-Salas et al. Cancer Cell 2024, is not open). Closest public
# design: GTEx v10 (open access), donors with both normal prostate and whole-blood RNA-seq.
# Per gene (5 signature genes; references below): median TPM in prostate and blood, % donors with blood TPM >= 1, Spearman rho of
# log2(TPM + 1) between a donor's prostate and blood; the signature score (sum of locked weights x log2(TPM + 1)) computed in each tissue
# and correlated the same way. Calibration: rho distribution of all genes with median TPM >= 1 in both tissues (percentile of each gene).
# References: KLK3 (prostate-specific: little in blood); ERAP2 and GSTM1 (common loss-of-expression / deletion alleles: expression set
# by genotype in every tissue, so a strong prostate-blood correlation is expected = positive control for the design).
# Output: results/liquid/ld1_gtex_gene.tsv, ld1_gtex_allgenes_rho.tsv.gz, figures/liquid/ld1_gtex_scatter.png.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
R <- "/mnt/raid5/martinliu/PRAD"; G <- file.path(R, "data/raw/gtex"); OUT <- file.path(R, "results/liquid"); FG <- file.path(R, "figures/liquid")
dir.create(OUT, showWarnings = FALSE); dir.create(FG, showWarnings = FALSE)
lk <- readRDS(file.path(R, "results/ml/ml7_LOCKED_tpm_signature_tpm10.rds"))$genes; W <- setNames(lk$weight, lk$gene)  # locked weights
REF <- c(KLK3 = "Prostate-specific", ERAP2 = "Genotype-driven (positive control)", GSTM1 = "Genotype-driven (positive control)")
rd <- function(t) { x <- fread(file.path(G, sprintf("gene_tpm_v10_%s.gct.gz", t)), skip = 2)
    m <- as.matrix(x[, -(1:2)]); rownames(m) <- x$Description; m <- m[order(-rowMeans(m)), ]; m[!duplicated(rownames(m)), ] }
P <- rd("prostate"); B <- rd("whole_blood")
donor <- function(s) sub("^(GTEX-[^-]+)-.*", "\\1", s)
colnames(P) <- donor(colnames(P)); colnames(B) <- donor(colnames(B))
P <- P[, !duplicated(colnames(P))]; B <- B[, !duplicated(colnames(B))]
d <- intersect(colnames(P), colnames(B)); gs <- intersect(rownames(P), rownames(B))
cat(sprintf("prostate samples %d, whole blood %d, donors with both %d\n", ncol(P), ncol(B), length(d)))
lp <- log2(P[gs, d] + 1); lb <- log2(B[gs, d] + 1)
keep <- gs[apply(P[gs, d], 1, median) >= 1 & apply(B[gs, d], 1, median) >= 1]
rk <- function(m) t(apply(m, 1, rank))
r_all <- rowSums(scale(t(rk(lp[keep, ])), scale = TRUE) |> t() * (scale(t(rk(lb[keep, ]))) |> t())) / (length(d) - 1)
fwrite(data.table(gene = keep, rho = r_all), file.path(OUT, "ld1_gtex_allgenes_rho.tsv.gz"), sep = "\t")
one <- function(g, x, y) { ct <- suppressWarnings(cor.test(x, y, method = "spearman"))
    data.table(gene = g, n = length(d), prostate_median_tpm = median(2^x - 1), blood_median_tpm = median(2^y - 1), blood_pct_tpm_ge1 = 100 * mean(2^y - 1 >= 1),
               rho = unname(ct$estimate), p = ct$p.value, percentile = if (g %in% keep) 100 * mean(r_all <= r_all[g]) else NA_real_) }
res <- rbindlist(lapply(c(names(W), names(REF)), function(g) one(g, lp[g, ], lb[g, ])))
sp <- colSums(W * lp[names(W), ]); sb <- colSums(W * lb[names(W), ])
res <- rbind(res, data.table(gene = "Signature score", n = length(d), prostate_median_tpm = NA, blood_median_tpm = NA, blood_pct_tpm_ge1 = NA,
                             rho = cor(sp, sb, method = "spearman"), p = cor.test(sp, sb, method = "spearman", exact = FALSE)$p.value, percentile = NA))
res[, class := fifelse(gene %in% names(W), "Signature gene", fifelse(gene == "Signature score", "Signature score", REF[gene]))]
fwrite(res, file.path(OUT, "ld1_gtex_gene.tsv"), sep = "\t")
cat(sprintf("genes expressed in both (median TPM >= 1): %d; rho median %.3f, 95th pct %.3f, 99th pct %.3f\n", length(keep), median(r_all),
            quantile(r_all, 0.95), quantile(r_all, 0.99)))
options(width = 200); print(res, digits = 3)
pl <- rbind(rbindlist(lapply(c(names(W), names(REF)), function(g) data.table(panel = g, prostate = lp[g, ], blood = lb[g, ]))),
            data.table(panel = "Signature score", prostate = sp, blood = sb))
pl[, panel := factor(panel, c(names(W), "Signature score", names(REF)))]
lab <- res[, .(panel = factor(gene, levels(pl$panel)), txt = sprintf("rho %.2f\np %s", rho, ifelse(p == 0, "< 1e-300", formatC(p, format = "g", digits = 2))))]
p1 <- ggplot(pl, aes(prostate, blood)) + geom_point(size = 0.9, alpha = 0.6, colour = "#2f6f8f") + geom_smooth(method = "lm", se = FALSE, colour = "#c0392b", linewidth = 0.5) +
    geom_text(data = lab, aes(x = -Inf, y = Inf, label = txt), hjust = -0.1, vjust = 1.2, size = 2.8, inherit.aes = FALSE) +
    facet_wrap(~ panel, scales = "free", nrow = 3) + labs(x = "Normal prostate, log2(TPM + 1) (score: weighted sum)", y = "Whole blood, log2(TPM + 1)") +
    theme_bw(base_size = 9)
ggsave(file.path(FG, "ld1_gtex_scatter.png"), p1, width = 9, height = 7.5, dpi = 150)
```

### `scripts/ld2_ctc.R`

*173 lines.*


```r
#!/usr/bin/env Rscript
# Clinical translation, part 2 (user request 2026-11-16): blood-cell RNA does not carry the signature (ld1, GTEx whole blood), so can the
# 5 genes be measured in tumour cells captured from blood (circulating tumour cells, CTCs)? Public prostate-cancer CTC transcriptomes:
#   (A) GSE67980 (Miyamoto et al. Science 2015, doi 10.1126/science.aab0917; main): single CTCs (microfluidic CTC-iChip, negative depletion), single patient
#       leukocytes (WBC), bulk primary tumours (macrodissected, > 70% tumour) and single cells of 4 cell lines, all on the same
#       SOLiD protocol and the authors' read counts per Entrez gene. Main CTC set = the 77 "lineage-confirmed" CTCs (authors' QC:
#       prostate lineage, no leukocyte contamination); the 45 "candidate" CTCs are shown only as a sensitivity row.
#       TPM = reads / union exon length (UCSC hg19 knownGene current release, transcripts mapped to Entrez by knownToLocusLink; the
#       authors used the 2013 knownGene table, so lengths are close but not identical), rescaled to 1e6 per sample; log2(TPM + 1).
#   (B) GSE115501 (Liu et al. Cancers 2019, doi 10.3390/cancers11121910; 136 single cells labelled CTCs, 10 patients, RSEM): TPM as distributed; log2(TPM + 1). No control cells.
#   (C) GSE153514 (Leon-Mateos et al. J Clin Med 2020, doi 10.3390/jcm9072066; 9 mCRPC; EpCAM immunobeads from 7.5 mL blood, whole-transcriptome
#       amplification, Agilent 4x44K): distributed quantile-normalised processed signal, blank = filtered by the authors (not
#       distinguishable from background); log2 of the distributed values; per gene the probe with the highest mean. Patients' baseline
#       samples (n 9) vs the same procedure on healthy-donor blood (n 6) = background of non-specifically captured blood cells;
#       progression samples (n 9) shown separately.
# No dataset has CTCs and the primary tumour of the same patient, so tissue-CTC correlation cannot be computed; the question answered is
# whether the genes are detectable in CTCs and distinguishable from the leukocyte background.
# Per gene, group: % of samples detected (TPM >= 1; array: not filtered), median log2 value; CTC vs WBC/background Wilcoxon.
# Signature score = sum of locked weights x log2 value, per sample (on TPM; arrays:
# samples with all 5 genes unfiltered).
# Reference genes: KLK3, AR, FOLH1, EPCAM (prostate / epithelial), PTPRC (leukocyte).
# Cell-identity QC per dataset group: % detected of epithelial (KRT8, KRT18, EPCAM, KLK3) and leukocyte (PTPRC, CD74, LYZ, IGKC) genes.
#   Result (2026-11-16): GSE115501 cells are dominated by immunoglobulin, CD74, LYZ transcripts with KRT8/KRT18/KLK3 ~never detected,
#   so they are not prostate epithelial cells (fails QC; shown, not interpreted).
# Detection-limit calibration: every gene's median TPM in the TCGA training tumours (GDC STAR, 385 non-major, as ml7) in bins; per
#   bin, the median detection rate in each dataset group; places the 5 genes (TCGA TPM ~10-60) on the assay's sensitivity curve.
# Output: results/liquid/ld2_ctc_gene.tsv, ld2_ctc_score.tsv, ld2_ctc_score_summary.tsv, ld2_ctc_qc.tsv, ld2_ctc_calibration.tsv,
#   figures/liquid/ld2_ctc_genes.png, ld2_ctc_calibration.png.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(GenomicRanges) })
R <- "/mnt/raid5/martinliu/PRAD"; C <- file.path(R, "data/raw/ctc"); OUT <- file.path(R, "results/liquid"); FG <- file.path(R, "figures/liquid")
lk <- readRDS(file.path(R, "results/ml/ml7_LOCKED_tpm_signature_tpm10.rds"))$genes; W <- setNames(lk$weight, lk$gene)
REF <- c(KLK3 = "Prostate", AR = "Prostate", FOLH1 = "Prostate", EPCAM = "Epithelial", PTPRC = "Leukocyte")
GN <- c(names(W), names(REF))
summ <- function(ds, grp, m, det) rbindlist(lapply(GN, function(g) if (g %in% rownames(m)) data.table(dataset = ds, group = grp, gene = g,
    n = ncol(m), pct_detected = 100 * mean(det[g, ], na.rm = FALSE), median_log2 = median(m[g, ], na.rm = TRUE))))
wx <- function(a, b) if (sum(!is.na(a)) >= 2 && sum(!is.na(b)) >= 2) wilcox.test(a, b, exact = FALSE)$p.value else NA_real_
## (A) GSE67980
kg <- fread(file.path(C, "ucsc_hg19/knownGene.txt.gz"), header = FALSE, select = c(1:2, 9:10), col.names = c("tx", "chr", "s", "e"))
k2 <- fread(file.path(C, "ucsc_hg19/knownToLocusLink.txt.gz"), header = FALSE, col.names = c("tx", "entrez"))
kg <- merge(kg, k2, by = "tx")
ex <- kg[, .(chr, entrez, s = as.integer(unlist(strsplit(s, ","))), e = as.integer(unlist(strsplit(e, ",")))), by = tx]
gr <- reduce(split(GRanges(ex$chr, IRanges(ex$s + 1, ex$e)), ex$entrez))
len <- sum(width(gr))
rc <- fread(file.path(C, "GSE67980/GSE67980_readCounts.txt.gz"))
sp <- fread(file.path(C, "GSE67980/GSE67980_sampleProperties.txt.gz"))[, lapply(.SD, function(x) trimws(gsub("\r", "", x)))]
setnames(sp, c("title", "source", "organism", "donor", "donor_type", "enza", "molecule"))
rc <- rc[as.character(`Entrez GeneID`) %in% names(len)]
cnt <- as.matrix(rc[, sp$title, with = FALSE]); rownames(cnt) <- rc$symbol
cnt <- cnt[order(-rowSums(cnt)), ]; L <- len[as.character(rc$`Entrez GeneID`[order(-rowSums(as.matrix(rc[, sp$title, with = FALSE])))])]
keep <- !duplicated(rownames(cnt)); cnt <- cnt[keep, ]; L <- L[keep]
rpk <- cnt / (L / 1e3); tpm <- t(t(rpk) / colSums(rpk)) * 1e6; lt <- log2(tpm + 1)
cat(sprintf("GSE67980: %d genes with exon length, %d samples\n", nrow(tpm), ncol(tpm)))
GA <- c(`lineage-confirmed PCa CTC` = "CTC (lineage-confirmed)", `candidate PCa CTC` = "CTC (candidate)", `white blood cell` = "Leukocyte (single)",
        `primary PCa tumor` = "Primary tumour (bulk)", `single cell from PCa cell line` = "Cell line (single)")
sp[, group := GA[source]]
A <- rbindlist(lapply(unique(sp$group), function(k) { s <- sp[group == k, title]; summ("GSE67980", k, lt[, s, drop = FALSE], tpm[, s, drop = FALSE] >= 1) }))
ctc <- sp[group == "CTC (lineage-confirmed)", title]; wbc <- sp[group == "Leukocyte (single)", title]; pri <- sp[group == "Primary tumour (bulk)", title]
A[group == "CTC (lineage-confirmed)", p_vs_control := sapply(gene, function(g) wx(lt[g, ctc], lt[g, wbc]))]
scA <- data.table(dataset = "GSE67980", sample = sp$title, group = sp$group, donor = sp$donor, donor_type = sp$donor_type,
                  score = colSums(W * lt[names(W), sp$title]), n_genes_detected = colSums(tpm[names(W), sp$title] >= 1))
# per-patient pseudo-bulk (a clinical assay would pool a patient's CTCs): reads of all lineage-confirmed CTCs of a patient summed, then TPM
pb <- sapply(split(ctc, sp[match(ctc, title), donor]), function(s) rowSums(cnt[, s, drop = FALSE]))
ncell <- table(sp[match(ctc, title), donor]); pbr <- pb / (L / 1e3); pbt <- t(t(pbr) / colSums(pbr)) * 1e6
A <- rbind(A, summ("GSE67980", "CTC pooled per patient", log2(pbt + 1), pbt >= 1), fill = TRUE)
scP <- data.table(dataset = "GSE67980", sample = colnames(pbt), group = "CTC pooled per patient", donor = colnames(pbt),
                  donor_type = sp[match(colnames(pbt), donor), donor_type], score = colSums(W * log2(pbt[names(W), ] + 1)),
                  n_genes_detected = colSums(pbt[names(W), ] >= 1))
cat("pooled patients, cells per patient:\n"); print(ncell)
print(cbind(scP[, .(donor, donor_type, cells = as.integer(ncell[donor]), n_genes_detected)], t(round(pbt[names(W), ], 1))))
## (B) GSE115501
fs <- list.files(file.path(C, "GSE115501/raw"), full.names = TRUE)
tb <- sapply(fs, function(f) { x <- fread(f, select = c("gene_id", "TPM")); setNames(x$TPM, sub("^[^_]+_", "", x$gene_id)) })
tb <- tb[!duplicated(rownames(tb)), ]; colnames(tb) <- sub("_quant.*", "", basename(fs)); lb <- log2(tb + 1)
B <- summ("GSE115501", "CTC (single)", lb, tb >= 1)
scB <- data.table(dataset = "GSE115501", sample = colnames(tb), group = "CTC (single)", donor = sub("^GSM[0-9]+_(VTC[0-9]+)_.*", "\\1", colnames(tb)),
                  donor_type = "", score = colSums(W * lb[names(W), ]), n_genes_detected = colSums(tb[names(W), ] >= 1))
cat(sprintf("GSE115501: %d cells, %d patients\n", ncol(tb), uniqueN(scB$donor)))
## (C) GSE153514
x <- fread(file.path(C, "GSE153514/GSE153514_normalized_by_probe_id.txt.gz"), skip = 2)
ann <- fread(file.path(C, "GSE153514/GPL10332_table.txt"), skip = "ID\tCOL", select = c("NAME", "GENE_SYMBOL"))[GENE_SYMBOL != ""][!duplicated(NAME)]
x <- merge(ann, x, by.x = "NAME", by.y = "ID_REF")
m <- as.matrix(x[, -(1:2)]); m[m <= 0] <- NA; m <- log2(m)
o <- order(-rowMeans(m, na.rm = TRUE)); m <- m[o, ]; sym <- x$GENE_SYMBOL[o]
m <- m[!duplicated(sym), ]; rownames(m) <- sym[!duplicated(sym)]
cs <- data.table(sample = colnames(m))[, group := fifelse(grepl("^C", sample), "Healthy-donor background", fifelse(grepl("d$", sample),
    "CTC enriched (progression)", "CTC enriched (baseline)"))]
cat(sprintf("GSE153514: %d genes; samples by group:\n", nrow(m))); print(cs[, .N, by = group])
Cc <- rbindlist(lapply(unique(cs$group), function(k) { s <- cs[group == k, sample]; summ("GSE153514", k, m[, s, drop = FALSE], !is.na(m[, s, drop = FALSE])) }))
bl <- cs[group == "CTC enriched (baseline)", sample]; bg <- cs[group == "Healthy-donor background", sample]; pr <- cs[group == "CTC enriched (progression)", sample]
Cc[group == "CTC enriched (baseline)", p_vs_control := sapply(gene, function(g) wx(m[g, bl], m[g, bg]))]
Cc[group == "CTC enriched (progression)", p_vs_control := sapply(gene, function(g) wx(m[g, pr], m[g, bg]))]
ok <- colSums(is.na(m[names(W), ])) == 0
scC <- data.table(dataset = "GSE153514", sample = colnames(m), group = cs$group, donor = sub("d$", "", colnames(m)), donor_type = "",
                  score = ifelse(ok, colSums(W * m[names(W), ]), NA_real_), n_genes_detected = colSums(!is.na(m[names(W), ])))
## cell-identity QC
QC <- list(Epithelial = c("KRT8", "KRT18", "EPCAM", "KLK3"), Leukocyte = c("PTPRC", "CD74", "LYZ", "IGKC"))
qcf <- function(ds, grp, det) rbindlist(lapply(names(QC), function(k) data.table(dataset = ds, group = grp, markers = k,
    genes = paste(intersect(QC[[k]], rownames(det)), collapse = ", "), pct_detected = 100 * mean(det[intersect(QC[[k]], rownames(det)), ]))))
qc <- rbind(rbindlist(lapply(setdiff(unique(sp$group), "CTC (candidate)"), function(k) qcf("GSE67980", k, tpm[, sp[group == k, title], drop = FALSE] >= 1))),
            qcf("GSE115501", "CTC (single)", tb >= 1),
            rbindlist(lapply(unique(cs$group), function(k) qcf("GSE153514", k, !is.na(m[, cs[group == k, sample], drop = FALSE])))))
fwrite(qc, file.path(OUT, "ld2_ctc_qc.tsv"), sep = "\t"); print(dcast(qc, dataset + group ~ markers, value.var = "pct_detected"), digits = 3)
## detection-limit calibration against TCGA tissue expression
M0 <- readRDS(file.path(R, "data/proc/ml/ml0_data.rds")); TP <- file.path(R, "data/raw/tcga/xena_tpm")
pm <- fread(file.path(TP, "gencode.v36.annotation.gtf.gene.probemap"))
xt <- fread(file.path(TP, "TCGA-PRAD.star_tpm.tsv.gz")); X <- as.matrix(xt[, -1]); rownames(X) <- pm$gene[match(xt$Ensembl_ID, pm$id)]
X <- X[!is.na(rownames(X)), grepl("-01A$", colnames(X))]; X <- X[order(-rowMeans(X)), ]; X <- X[!duplicated(rownames(X)), ]
colnames(X) <- substr(colnames(X), 1, 12); X <- X[, !duplicated(colnames(X))]
X <- X[, intersect(M0$D$TCGA$clin[nonmajor == TRUE, sample], colnames(X))]; cat(sprintf("TCGA calibration tumours: %d\n", ncol(X)))
tt <- apply(2^X - 1, 1, median)
BR <- c(0, 1, 10, 30, 100, 300, 1000, Inf); BL <- c("<1", "1-10", "10-30", "30-100", "100-300", "300-1000", ">=1000")
cal1 <- function(ds, grp, det) { g <- intersect(names(tt), rownames(det)); r <- rowMeans(det[g, , drop = FALSE])
    data.table(dataset = ds, group = grp, tcga_tpm_bin = cut(tt[g], BR, BL, right = FALSE), rate = r)[, .(genes = .N, median_pct = 100 * median(rate),
        q1 = 100 * quantile(rate, 0.25), q3 = 100 * quantile(rate, 0.75)), by = .(dataset, group, tcga_tpm_bin)] }
cal <- rbind(cal1("GSE67980", "CTC (lineage-confirmed)", tpm[, ctc] >= 1), cal1("GSE67980", "Primary tumour (bulk)", tpm[, pri] >= 1),
             cal1("GSE67980", "Leukocyte (single)", tpm[, wbc] >= 1), cal1("GSE67980", "CTC pooled per patient", pbt >= 1),
             cal1("GSE153514", "CTC enriched (baseline)", !is.na(m[, bl])), cal1("GSE153514", "Healthy-donor background", !is.na(m[, bg])))
cal[, tcga_tpm_bin := factor(tcga_tpm_bin, BL)]; setorder(cal, dataset, group, tcga_tpm_bin)
fwrite(cal, file.path(OUT, "ld2_ctc_calibration.tsv"), sep = "\t")
print(dcast(cal, tcga_tpm_bin ~ dataset + group, value.var = "median_pct"), digits = 3)
tg <- data.table(gene = GN, tcga_median_tpm = tt[GN]); print(tg, digits = 3)
## output
res <- rbind(A, B, Cc, fill = TRUE)
res <- merge(res, tg, by = "gene", all.x = TRUE)
res[, class := fifelse(gene %in% names(W), "Signature gene", REF[gene])]
fwrite(res, file.path(OUT, "ld2_ctc_gene.tsv"), sep = "\t")
sc <- rbind(scA, scP, scB, scC); fwrite(sc, file.path(OUT, "ld2_ctc_score.tsv"), sep = "\t")
options(width = 220)
print(dcast(res, gene ~ dataset + group, value.var = "pct_detected"), digits = 3)
print(dcast(res, gene ~ dataset + group, value.var = "median_log2"), digits = 3)
print(res[!is.na(p_vs_control), .(dataset, group, gene, p_vs_control = signif(p_vs_control, 2))])
ssum <- sc[, .(n = .N, n_scored = sum(!is.na(score)), median_score = median(score, na.rm = TRUE), q1 = quantile(score, 0.25, na.rm = TRUE),
               q3 = quantile(score, 0.75, na.rm = TRUE), all5_detected = sum(n_genes_detected == 5)), by = .(dataset, group)]
print(ssum, digits = 3)
cat(sprintf("score, GSE67980 CTC vs WBC p = %.2g; CTC vs primary p = %.2g; GSE153514 baseline vs background p = %.2g\n",
            wx(scA[group == "CTC (lineage-confirmed)", score], scA[group == "Leukocyte (single)", score]),
            wx(scA[group == "CTC (lineage-confirmed)", score], scA[group == "Primary tumour (bulk)", score]),
            wx(scC[group == "CTC enriched (baseline)", score], scC[group == "Healthy-donor background", score])))
fwrite(ssum, file.path(OUT, "ld2_ctc_score_summary.tsv"), sep = "\t")
## figure: per gene, log2 value by group (rows = dataset)
pl <- rbind(
    rbindlist(lapply(GN, function(g) data.table(dataset = "GSE67980 (single cells / bulk), log2(TPM + 1)", group = sp$group, gene = g, value = lt[g, sp$title]))),
    rbindlist(lapply(GN, function(g) data.table(dataset = "GSE115501 (labelled CTCs; fails epithelial QC: immune transcripts), log2(TPM + 1)", group = "CTC (single)", gene = g, value = lb[g, ]))),
    rbindlist(lapply(GN, function(g) data.table(dataset = "GSE153514 (EpCAM-enriched blood), log2 signal; filtered = not shown", group = cs$group, gene = g, value = m[g, cs$sample]))))
pl <- pl[group != "CTC (candidate)"][, dataset := factor(dataset, unique(dataset))]
pl[, gene := factor(gene, GN)]
pl[, group := factor(group, c("Primary tumour (bulk)", "Cell line (single)", "CTC (lineage-confirmed)", "Leukocyte (single)", "CTC (single)",
                             "CTC enriched (baseline)", "CTC enriched (progression)", "Healthy-donor background"))]
pal <- c("Primary tumour (bulk)" = "#7a5c99", "Cell line (single)" = "#9aa5b1", "CTC (lineage-confirmed)" = "#c0392b", "Leukocyte (single)" = "#2f6f8f",
         "CTC (single)" = "#e07b39", "CTC enriched (baseline)" = "#c0392b", "CTC enriched (progression)" = "#e07b39", "Healthy-donor background" = "#2f6f8f")
p1 <- ggplot(pl[!is.na(value)], aes(gene, value, colour = group)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8), size = 0.7, alpha = 0.55) +
    geom_boxplot(aes(fill = group), position = position_dodge(0.8), width = 0.7, outlier.shape = NA, alpha = 0.15) +
    geom_vline(xintercept = 5.5, linetype = 2, colour = "grey50") +
    scale_colour_manual(values = pal, name = NULL) + scale_fill_manual(values = pal, name = NULL) +
    facet_wrap(~ dataset, ncol = 1, scales = "free_y") + labs(x = "Signature genes  |  reference genes", y = NULL) +
    theme_bw(base_size = 9.5) + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2, override.aes = list(size = 2, alpha = 1)))
ggsave(file.path(FG, "ld2_ctc_genes.png"), p1, width = 10, height = 9, dpi = 150)
## figure: detection rate vs TCGA tissue expression (assay sensitivity), signature genes overlaid
GC <- c("CTC (lineage-confirmed)", "CTC pooled per patient", "CTC enriched (baseline)", "Healthy-donor background")
LAB2 <- c("CTC (lineage-confirmed)" = "GSE67980 single CTCs", "CTC pooled per patient" = "GSE67980 CTCs pooled per patient",
          "CTC enriched (baseline)" = "GSE153514 EpCAM-enriched, patients", "Healthy-donor background" = "GSE153514 EpCAM-enriched, healthy donors")
cl <- cal[group %in% GC][, lab := factor(LAB2[group], LAB2)]
gp <- res[gene %in% names(W) & group %in% GC][, `:=`(lab = factor(LAB2[group], LAB2), tcga_tpm_bin = factor(as.character(cut(tcga_median_tpm, BR, BL, right = FALSE)), BL))]
p2 <- ggplot(cl, aes(tcga_tpm_bin, median_pct, group = lab)) + geom_ribbon(aes(ymin = q1, ymax = q3), fill = "grey85") + geom_line(colour = "grey30") +
    geom_point(colour = "grey30", size = 1.2) +
    geom_point(data = gp, aes(y = pct_detected, colour = gene), size = 2.6, position = position_jitter(width = 0.12, height = 0, seed = 1)) +
    facet_wrap(~ lab, nrow = 1) + scale_colour_brewer(palette = "Dark2", name = "Signature gene") +
    labs(x = "Gene's median TPM in TCGA training tumours", y = "% of samples in which the gene is detected",
         caption = "Grey line / band: median (IQR) detection rate of all genes in the bin. GSE67980: TPM >= 1; GSE153514: not filtered by the authors.") +
    theme_bw(base_size = 9.5) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
ggsave(file.path(FG, "ld2_ctc_calibration.png"), p2, width = 11, height = 4.2, dpi = 150)
```
