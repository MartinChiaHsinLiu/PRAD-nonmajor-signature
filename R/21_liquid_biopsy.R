#!/usr/bin/env Rscript
# Step 21 (Supplementary S8, liquid biopsy feasibility). Two questions about measuring the signature without a tissue biopsy.
#   (A) Blood (GTEx v10, open access; donors with both normal-prostate and whole-blood RNA-seq -- no open prostate-cancer dataset with
#       matched tumour + blood transcriptomes was found). Per signature gene: median TPM in prostate and blood, % donors with blood
#       TPM >= 1, Spearman rho of log2(TPM + 1) between a donor's prostate and blood; the signature score (locked weights) correlated
#       the same way. Calibration: rho distribution of all genes with median TPM >= 1 in both tissues (percentile of each gene).
#       Reference genes: KLK3 (prostate-specific, little in blood); ERAP2, GSTM1 (genotype-driven loss-of-expression alleles: a strong
#       prostate-blood correlation is expected regardless of tissue = positive control for the design).
#   (B) Circulating tumour cells (no dataset has CTCs and the primary tumour of the same patient, so tissue-CTC correlation cannot be
#       computed; the question is whether the genes are detectable in CTCs and distinguishable from the leukocyte background):
#       GSE67980 (Miyamoto et al. Science 2015): single CTCs (77 lineage-confirmed), single leukocytes, bulk primary tumours, single
#         cells of 4 cell lines, read counts per Entrez gene -> TPM via union exon length (UCSC hg19 knownGene).
#       GSE115501 (Liu et al. Cancers 2019): 136 single CTCs, 10 patients, RSEM TPM (no control cells; fails epithelial-cell-identity
#         QC below -- shown, not interpreted as prostate CTCs).
#       GSE153514 (Leon-Mateos et al. J Clin Med 2020): EpCAM-enriched blood, 9 mCRPC baseline + 9 progression vs 6 healthy-donor
#         background (quantile-normalised array signal; blank = filtered by the authors).
#       Per gene/group: % detected (TPM >= 1; array: not filtered), median log2 value, CTC vs background Wilcoxon; signature score per
#       sample; cell-identity QC (epithelial vs leukocyte marker detection); detection-limit calibration against each gene's median
#       TPM in the TCGA training tumours.
# Output: results/tables/liquid_gtex_gene.tsv, liquid_gtex_allgenes_rho.tsv.gz, liquid_ctc_gene.tsv, liquid_ctc_score.tsv,
#   liquid_ctc_score_summary.tsv, liquid_ctc_qc.tsv, liquid_ctc_calibration.tsv; figures/liquid/gtex_scatter.png, ctc_genes.png,
#   ctc_calibration.png.
source("R/00_setup.R")
suppressPackageStartupMessages({ library(ggplot2); library(GenomicRanges) })
FL <- file.path(FIG, "liquid"); dir.create(FL, showWarnings = FALSE, recursive = TRUE)

## ===== (A) GTEx: prostate vs whole blood =====
GX <- file.path(RAW, "gtex")
REF_GTEX <- c(KLK3 = "Prostate-specific", ERAP2 = "Genotype-driven (positive control)", GSTM1 = "Genotype-driven (positive control)")
rd <- function(t) { x <- fread(file.path(GX, sprintf("gene_tpm_v10_%s.gct.gz", t)), skip = 2)
    m <- as.matrix(x[, -(1:2)]); rownames(m) <- x$Description; m <- m[order(-rowMeans(m)), ]; m[!duplicated(rownames(m)), ] }
P <- rd("prostate"); B <- rd("whole_blood")
donor <- function(s) sub("^(GTEX-[^-]+)-.*", "\\1", s)
colnames(P) <- donor(colnames(P)); colnames(B) <- donor(colnames(B))
P <- P[, !duplicated(colnames(P))]; B <- B[, !duplicated(colnames(B))]
d <- intersect(colnames(P), colnames(B)); gs <- intersect(rownames(P), rownames(B))
msg("GTEx: prostate samples %d, whole blood %d, donors with both %d", ncol(P), ncol(B), length(d))
lp <- log2(P[gs, d] + 1); lb <- log2(B[gs, d] + 1)
keepg <- gs[apply(P[gs, d], 1, median) >= 1 & apply(B[gs, d], 1, median) >= 1]
rk <- function(m) t(apply(m, 1, rank))
r_all <- rowSums(scale(t(rk(lp[keepg, ])), scale = TRUE) |> t() * (scale(t(rk(lb[keepg, ]))) |> t())) / (length(d) - 1)
fwrite(data.table(gene = keepg, rho = r_all), file.path(TAB, "liquid_gtex_allgenes_rho.tsv.gz"), sep = "\t")
one_gtex <- function(g, x, y) { ct <- suppressWarnings(cor.test(x, y, method = "spearman"))
    data.table(gene = g, n = length(d), prostate_median_tpm = median(2^x - 1), blood_median_tpm = median(2^y - 1),
               blood_pct_tpm_ge1 = 100 * mean(2^y - 1 >= 1), rho = unname(ct$estimate), p = ct$p.value,
               percentile = if (g %in% keepg) 100 * mean(r_all <= r_all[g]) else NA_real_) }
res_gtex <- rbindlist(lapply(c(G, names(REF_GTEX)), function(g) one_gtex(g, lp[g, ], lb[g, ])))
sp <- colSums(W * lp[G, ]); sb <- colSums(W * lb[G, ])
res_gtex <- rbind(res_gtex, data.table(gene = "Signature score", n = length(d), prostate_median_tpm = NA, blood_median_tpm = NA,
    blood_pct_tpm_ge1 = NA, rho = cor(sp, sb, method = "spearman"), p = cor.test(sp, sb, method = "spearman", exact = FALSE)$p.value, percentile = NA))
res_gtex[, class := fifelse(gene %in% G, "Signature gene", fifelse(gene == "Signature score", "Signature score", REF_GTEX[gene]))]
fwrite(res_gtex, file.path(TAB, "liquid_gtex_gene.tsv"), sep = "\t")
msg("genes expressed in both tissues (median TPM >= 1): %d; rho median %.3f", length(keepg), median(r_all))
options(width = 200); print(res_gtex, digits = 3)
pl <- rbind(rbindlist(lapply(c(G, names(REF_GTEX)), function(g) data.table(panel = g, prostate = lp[g, ], blood = lb[g, ]))),
            data.table(panel = "Signature score", prostate = sp, blood = sb))
pl[, panel := factor(panel, c(G, "Signature score", names(REF_GTEX)))]
lab <- res_gtex[, .(panel = factor(gene, levels(pl$panel)), txt = sprintf("rho %.2f\np %s", rho, ifelse(p == 0, "< 1e-300", formatC(p, format = "g", digits = 2))))]
pG <- ggplot(pl, aes(prostate, blood)) + geom_point(size = 0.9, alpha = 0.6, colour = "#2f6f8f") + geom_smooth(method = "lm", se = FALSE, colour = "#c0392b", linewidth = 0.5) +
    geom_text(data = lab, aes(x = -Inf, y = Inf, label = txt), hjust = -0.1, vjust = 1.2, size = 2.8, inherit.aes = FALSE) +
    facet_wrap(~ panel, scales = "free", nrow = 3) + labs(x = "Normal prostate, log2(TPM + 1) (score: weighted sum)", y = "Whole blood, log2(TPM + 1)") +
    theme_bw(base_size = 9)
ggsave(file.path(FL, "gtex_scatter.png"), pG, width = 9, height = 7.5, dpi = 150)

## ===== (B) Circulating tumour cells =====
CT <- file.path(RAW, "ctc")
REF_CTC <- c(KLK3 = "Prostate", AR = "Prostate", FOLH1 = "Prostate", EPCAM = "Epithelial", PTPRC = "Leukocyte")
GN <- c(G, names(REF_CTC))
summ <- function(ds, grp, m, det) rbindlist(lapply(GN, function(g) if (g %in% rownames(m)) data.table(dataset = ds, group = grp, gene = g,
    n = ncol(m), pct_detected = 100 * mean(det[g, ], na.rm = FALSE), median_log2 = median(m[g, ], na.rm = TRUE))))
wx <- function(a, b) if (sum(!is.na(a)) >= 2 && sum(!is.na(b)) >= 2) wilcox.test(a, b, exact = FALSE)$p.value else NA_real_

## (B.1) GSE67980: single CTCs / leukocytes / primary tumours / cell lines (read counts -> TPM via UCSC hg19 knownGene exon length)
kg <- fread(file.path(CT, "ucsc_hg19/knownGene.txt.gz"), header = FALSE, select = c(1:2, 9:10), col.names = c("tx", "chr", "s", "e"))
k2 <- fread(file.path(CT, "ucsc_hg19/knownToLocusLink.txt.gz"), header = FALSE, col.names = c("tx", "entrez"))
kg <- merge(kg, k2, by = "tx")
ex <- kg[, .(chr, entrez, s = as.integer(unlist(strsplit(s, ","))), e = as.integer(unlist(strsplit(e, ",")))), by = tx]
gr <- reduce(split(GRanges(ex$chr, IRanges(ex$s + 1, ex$e)), ex$entrez))
len <- sum(width(gr))
rc <- fread(file.path(CT, "GSE67980/GSE67980_readCounts.txt.gz"))
spp <- fread(file.path(CT, "GSE67980/GSE67980_sampleProperties.txt.gz"))[, lapply(.SD, function(x) trimws(gsub("\r", "", x)))]
setnames(spp, c("title", "source", "organism", "donor", "donor_type", "enza", "molecule"))
rc <- rc[as.character(`Entrez GeneID`) %in% names(len)]
cnt <- as.matrix(rc[, spp$title, with = FALSE]); rownames(cnt) <- rc$symbol
o <- order(-rowSums(cnt)); cnt <- cnt[o, ]; L <- len[as.character(rc$`Entrez GeneID`[o])]
keep67 <- !duplicated(rownames(cnt)); cnt <- cnt[keep67, ]; L <- L[keep67]
rpk <- cnt / (L / 1e3); tpm <- t(t(rpk) / colSums(rpk)) * 1e6; lt <- log2(tpm + 1)
msg("GSE67980: %d genes with exon length, %d samples", nrow(tpm), ncol(tpm))
GA <- c(`lineage-confirmed PCa CTC` = "CTC (lineage-confirmed)", `candidate PCa CTC` = "CTC (candidate)", `white blood cell` = "Leukocyte (single)",
        `primary PCa tumor` = "Primary tumour (bulk)", `single cell from PCa cell line` = "Cell line (single)")
spp[, group := GA[source]]
A <- rbindlist(lapply(unique(spp$group), function(k) { s <- spp[group == k, title]; summ("GSE67980", k, lt[, s, drop = FALSE], tpm[, s, drop = FALSE] >= 1) }))
ctc <- spp[group == "CTC (lineage-confirmed)", title]; wbc <- spp[group == "Leukocyte (single)", title]; pri <- spp[group == "Primary tumour (bulk)", title]
A[group == "CTC (lineage-confirmed)", p_vs_control := sapply(gene, function(g) wx(lt[g, ctc], lt[g, wbc]))]
scA <- data.table(dataset = "GSE67980", sample = spp$title, group = spp$group, donor = spp$donor, donor_type = spp$donor_type,
                  score = colSums(W * lt[G, spp$title]), n_genes_detected = colSums(tpm[G, spp$title] >= 1))
# per-patient pseudo-bulk (a clinical assay would pool a patient's CTCs): reads of all lineage-confirmed CTCs of a patient summed, then TPM
pb <- sapply(split(ctc, spp[match(ctc, title), donor]), function(s) rowSums(cnt[, s, drop = FALSE]))
ncell <- table(spp[match(ctc, title), donor]); pbr <- pb / (L / 1e3); pbt <- t(t(pbr) / colSums(pbr)) * 1e6
A <- rbind(A, summ("GSE67980", "CTC pooled per patient", log2(pbt + 1), pbt >= 1), fill = TRUE)
scP <- data.table(dataset = "GSE67980", sample = colnames(pbt), group = "CTC pooled per patient", donor = colnames(pbt),
                  donor_type = spp[match(colnames(pbt), donor), donor_type], score = colSums(W * log2(pbt[G, ] + 1)),
                  n_genes_detected = colSums(pbt[G, ] >= 1))

## (B.2) GSE115501: single CTCs, RSEM TPM, no control cells
fs115 <- list.files(file.path(CT, "GSE115501/raw"), full.names = TRUE)
tb <- sapply(fs115, function(f) { x <- fread(f, select = c("gene_id", "TPM")); setNames(x$TPM, sub("^[^_]+_", "", x$gene_id)) })
tb <- tb[!duplicated(rownames(tb)), ]; colnames(tb) <- sub("_quant.*", "", basename(fs115)); lb115 <- log2(tb + 1)
Bres <- summ("GSE115501", "CTC (single)", lb115, tb >= 1)
scB <- data.table(dataset = "GSE115501", sample = colnames(tb), group = "CTC (single)", donor = sub("^GSM[0-9]+_(VTC[0-9]+)_.*", "\\1", colnames(tb)),
                  donor_type = "", score = colSums(W * lb115[G, ]), n_genes_detected = colSums(tb[G, ] >= 1))
msg("GSE115501: %d cells, %d patients", ncol(tb), uniqueN(scB$donor))

## (B.3) GSE153514: EpCAM-enriched blood array, baseline/progression vs healthy-donor background
x153 <- fread(file.path(CT, "GSE153514/GSE153514_normalized_by_probe_id.txt.gz"), skip = 2)
ann <- fread(file.path(CT, "GSE153514/GPL10332_table.txt"), skip = "ID\tCOL", select = c("NAME", "GENE_SYMBOL"))[GENE_SYMBOL != ""][!duplicated(NAME)]
x153 <- merge(ann, x153, by.x = "NAME", by.y = "ID_REF")
m153 <- as.matrix(x153[, -(1:2)]); m153[m153 <= 0] <- NA; m153 <- log2(m153)
o153 <- order(-rowMeans(m153, na.rm = TRUE)); m153 <- m153[o153, ]; sym153 <- x153$GENE_SYMBOL[o153]
m153 <- m153[!duplicated(sym153), ]; rownames(m153) <- sym153[!duplicated(sym153)]
cs <- data.table(sample = colnames(m153))[, group := fifelse(grepl("^C", sample), "Healthy-donor background", fifelse(grepl("d$", sample),
    "CTC enriched (progression)", "CTC enriched (baseline)"))]
msg("GSE153514: %d genes", nrow(m153))
Cc <- rbindlist(lapply(unique(cs$group), function(k) { s <- cs[group == k, sample]; summ("GSE153514", k, m153[, s, drop = FALSE], !is.na(m153[, s, drop = FALSE])) }))
bl <- cs[group == "CTC enriched (baseline)", sample]; bg <- cs[group == "Healthy-donor background", sample]; pr <- cs[group == "CTC enriched (progression)", sample]
Cc[group == "CTC enriched (baseline)", p_vs_control := sapply(gene, function(g) wx(m153[g, bl], m153[g, bg]))]
Cc[group == "CTC enriched (progression)", p_vs_control := sapply(gene, function(g) wx(m153[g, pr], m153[g, bg]))]
ok153 <- colSums(is.na(m153[G, ])) == 0
scC <- data.table(dataset = "GSE153514", sample = colnames(m153), group = cs$group, donor = sub("d$", "", colnames(m153)), donor_type = "",
                  score = ifelse(ok153, colSums(W * m153[G, ]), NA_real_), n_genes_detected = colSums(!is.na(m153[G, ])))

## cell-identity QC (epithelial vs leukocyte marker detection, per dataset/group)
QC <- list(Epithelial = c("KRT8", "KRT18", "EPCAM", "KLK3"), Leukocyte = c("PTPRC", "CD74", "LYZ", "IGKC"))
qcf <- function(ds, grp, det) rbindlist(lapply(names(QC), function(k) data.table(dataset = ds, group = grp, markers = k,
    genes = paste(intersect(QC[[k]], rownames(det)), collapse = ", "), pct_detected = 100 * mean(det[intersect(QC[[k]], rownames(det)), ]))))
qc <- rbind(rbindlist(lapply(setdiff(unique(spp$group), "CTC (candidate)"), function(k) qcf("GSE67980", k, tpm[, spp[group == k, title], drop = FALSE] >= 1))),
            qcf("GSE115501", "CTC (single)", tb >= 1),
            rbindlist(lapply(unique(cs$group), function(k) qcf("GSE153514", k, !is.na(m153[, cs[group == k, sample], drop = FALSE])))))
fwrite(qc, file.path(TAB, "liquid_ctc_qc.tsv"), sep = "\t")

## detection-limit calibration against TCGA tissue expression (non-major training tumours)
A0 <- readRDS(file.path(PROC, "analysis_data.rds"))$D; XT <- read_tcga_tpm()
XT <- XT[, intersect(A0$TCGA$clin[nonmajor == TRUE, sample], colnames(XT))]; msg("TCGA calibration tumours: %d", ncol(XT))
tt <- apply(2^XT - 1, 1, median)
BR <- c(0, 1, 10, 30, 100, 300, 1000, Inf); BL <- c("<1", "1-10", "10-30", "30-100", "100-300", "300-1000", ">=1000")
cal1 <- function(ds, grp, det) { g <- intersect(names(tt), rownames(det)); r <- rowMeans(det[g, , drop = FALSE])
    data.table(dataset = ds, group = grp, tcga_tpm_bin = cut(tt[g], BR, BL, right = FALSE), rate = r)[, .(genes = .N, median_pct = 100 * median(rate),
        q1 = 100 * quantile(rate, 0.25), q3 = 100 * quantile(rate, 0.75)), by = .(dataset, group, tcga_tpm_bin)] }
cal <- rbind(cal1("GSE67980", "CTC (lineage-confirmed)", tpm[, ctc] >= 1), cal1("GSE67980", "Primary tumour (bulk)", tpm[, pri] >= 1),
             cal1("GSE67980", "Leukocyte (single)", tpm[, wbc] >= 1), cal1("GSE67980", "CTC pooled per patient", pbt >= 1),
             cal1("GSE153514", "CTC enriched (baseline)", !is.na(m153[, bl])), cal1("GSE153514", "Healthy-donor background", !is.na(m153[, bg])))
cal[, tcga_tpm_bin := factor(tcga_tpm_bin, BL)]; setorder(cal, dataset, group, tcga_tpm_bin)
fwrite(cal, file.path(TAB, "liquid_ctc_calibration.tsv"), sep = "\t")
tg <- data.table(gene = GN, tcga_median_tpm = tt[GN])

## output
res_ctc <- rbind(A, Bres, Cc, fill = TRUE); res_ctc <- merge(res_ctc, tg, by = "gene", all.x = TRUE)
res_ctc[, class := fifelse(gene %in% G, "Signature gene", REF_CTC[gene])]
fwrite(res_ctc, file.path(TAB, "liquid_ctc_gene.tsv"), sep = "\t")
sc <- rbind(scA, scP, scB, scC); fwrite(sc, file.path(TAB, "liquid_ctc_score.tsv"), sep = "\t")
options(width = 220); print(res_ctc[!is.na(p_vs_control), .(dataset, group, gene, p_vs_control = signif(p_vs_control, 2))])
ssum <- sc[, .(n = .N, n_scored = sum(!is.na(score)), median_score = median(score, na.rm = TRUE), q1 = quantile(score, 0.25, na.rm = TRUE),
               q3 = quantile(score, 0.75, na.rm = TRUE), all5_detected = sum(n_genes_detected == 5)), by = .(dataset, group)]
print(ssum, digits = 3)
msg("score, GSE67980 CTC vs WBC p = %.2g; CTC vs primary p = %.2g; GSE153514 baseline vs background p = %.2g",
    wx(scA[group == "CTC (lineage-confirmed)", score], scA[group == "Leukocyte (single)", score]),
    wx(scA[group == "CTC (lineage-confirmed)", score], scA[group == "Primary tumour (bulk)", score]),
    wx(scC[group == "CTC enriched (baseline)", score], scC[group == "Healthy-donor background", score]))
fwrite(ssum, file.path(TAB, "liquid_ctc_score_summary.tsv"), sep = "\t")

## figure: per gene, log2 value by group (rows = dataset)
pl2 <- rbind(
    rbindlist(lapply(GN, function(g) data.table(dataset = "GSE67980 (single cells / bulk), log2(TPM + 1)", group = spp$group, gene = g, value = lt[g, spp$title]))),
    rbindlist(lapply(GN, function(g) data.table(dataset = "GSE115501 (labelled CTCs; fails epithelial QC: immune transcripts), log2(TPM + 1)", group = "CTC (single)", gene = g, value = lb115[g, ]))),
    rbindlist(lapply(GN, function(g) data.table(dataset = "GSE153514 (EpCAM-enriched blood), log2 signal; filtered = not shown", group = cs$group, gene = g, value = m153[g, cs$sample]))))
pl2 <- pl2[group != "CTC (candidate)"][, dataset := factor(dataset, unique(dataset))]
pl2[, gene := factor(gene, GN)]
pl2[, group := factor(group, c("Primary tumour (bulk)", "Cell line (single)", "CTC (lineage-confirmed)", "Leukocyte (single)", "CTC (single)",
                             "CTC enriched (baseline)", "CTC enriched (progression)", "Healthy-donor background"))]
pal <- c("Primary tumour (bulk)" = "#7a5c99", "Cell line (single)" = "#9aa5b1", "CTC (lineage-confirmed)" = "#c0392b", "Leukocyte (single)" = "#2f6f8f",
         "CTC (single)" = "#e07b39", "CTC enriched (baseline)" = "#c0392b", "CTC enriched (progression)" = "#e07b39", "Healthy-donor background" = "#2f6f8f")
pC <- ggplot(pl2[!is.na(value)], aes(gene, value, colour = group)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8), size = 0.7, alpha = 0.55) +
    geom_boxplot(aes(fill = group), position = position_dodge(0.8), width = 0.7, outlier.shape = NA, alpha = 0.15) +
    geom_vline(xintercept = 5.5, linetype = 2, colour = "grey50") +
    scale_colour_manual(values = pal, name = NULL) + scale_fill_manual(values = pal, name = NULL) +
    facet_wrap(~ dataset, ncol = 1, scales = "free_y") + labs(x = "Signature genes  |  reference genes", y = NULL) +
    theme_bw(base_size = 9.5) + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2, override.aes = list(size = 2, alpha = 1)))
ggsave(file.path(FL, "ctc_genes.png"), pC, width = 10, height = 9, dpi = 150)

## figure: detection rate vs TCGA tissue expression (assay sensitivity), signature genes overlaid
GC <- c("CTC (lineage-confirmed)", "CTC pooled per patient", "CTC enriched (baseline)", "Healthy-donor background")
LAB2 <- c("CTC (lineage-confirmed)" = "GSE67980 single CTCs", "CTC pooled per patient" = "GSE67980 CTCs pooled per patient",
          "CTC enriched (baseline)" = "GSE153514 EpCAM-enriched, patients", "Healthy-donor background" = "GSE153514 EpCAM-enriched, healthy donors")
cl <- cal[group %in% GC][, lab := factor(LAB2[group], LAB2)]
gp <- res_ctc[gene %in% G & group %in% GC][, `:=`(lab = factor(LAB2[group], LAB2), tcga_tpm_bin = factor(as.character(cut(tcga_median_tpm, BR, BL, right = FALSE)), BL))]
pD <- ggplot(cl, aes(tcga_tpm_bin, median_pct, group = lab)) + geom_ribbon(aes(ymin = q1, ymax = q3), fill = "grey85") + geom_line(colour = "grey30") +
    geom_point(colour = "grey30", size = 1.2) +
    geom_point(data = gp, aes(y = pct_detected, colour = gene), size = 2.6, position = position_jitter(width = 0.12, height = 0, seed = 1)) +
    facet_wrap(~ lab, nrow = 1) + scale_colour_brewer(palette = "Dark2", name = "Signature gene") +
    labs(x = "Gene's median TPM in TCGA training tumours", y = "% of samples in which the gene is detected",
         caption = "Grey line / band: median (IQR) detection rate of all genes in the bin. GSE67980: TPM >= 1; GSE153514: not filtered by the authors.") +
    theme_bw(base_size = 9.5) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
ggsave(file.path(FL, "ctc_calibration.png"), pD, width = 11, height = 4.2, dpi = 150)
