#!/usr/bin/env Rscript
# Main result 6 (report v12, added 2026-11-28): the 5-gene signature in malignant vs benign luminal epithelial cells of primary
# prostate-cancer scRNA (GSE181294, GSE193337, GSE157703; 177,039 cells, 47 samples), plus its Supplementary S14.6 companion
# (per-cell-type expression; Visium spatial transcriptomics, GSE278936).
#
# The scRNA QC, Harmony integration, infercnv-based malignant-cell calling and manual cluster annotation that produced the
# annotated object (and the Visium NNLS deconvolution) are not re-run here: those steps involve manual QC thresholds and
# annotation judgment calls and are not exactly re-seedable (same spirit as the signature-training caveat of
# R/07_train_signature.R and the copy-number caveat of R/05_nonmajor_validation.R). Instead, as with the copy-number
# segments of copy_number/*_segments_paper.tsv, this step reads the small, already-computed per-sample x cell-type
# pseudobulk table used in the paper (shipped in scrna/, derived from the annotated object; see the scrna/ header note
# below) and re-derives every statistic reported in the paper from it. A from-scratch, from-raw-data recompute path is
# not provided in this package (it would need the raw GEO scRNA and Visium data plus Seurat/Harmony/infercnv processing);
# this is a documented, intentional gap, not a silent one.
#
# Inputs (shipped in scrna/, one row per sample x cell type unless noted):
#   scrna/sc_pseudobulk_paper.tsv   = original ex6_sc_pseudobulk.tsv: pseudobulk log2(CPM + 1) of the 5-gene signature and each
#                                      gene, per sample x cell type (>= 20 cells), with sample condition/dataset.
#   scrna/sc_celltype_paper.tsv     = original ex6_sc_celltype.tsv: per cell type x gene, % cells with detected counts, mean
#                                      log-normalised expression, median pseudobulk log2(CPM+1) (S14.6 dot plot).
#   scrna/sc_malignant_paper.tsv    = original ex6_sc_malignant.tsv: same-tumour-sample malignant vs benign luminal (paired)
#                                      and malignant vs healthy-donor luminal (unpaired), S14.6 companion to main result 6.
#   scrna/visium_rho_paper.tsv      = original ex6_visium_rho.tsv: per Visium section, Spearman rho of the signature / genes
#                                      with spot composition fractions (epithelial, malignant luminal, fibroblast, smooth
#                                      muscle, immune), S14.6.
#   scrna/visium_sections_paper.tsv = original ex6_visium_sections.tsv: per section, pseudobulk of epithelium-rich spots
#                                      (epithelial fraction >= 0.5), S14.6.
#
# Output: results/tables/scrna_malignant_main.tsv (main result 6: comparisons A/B/C x signature + 5 genes, Wilcoxon p),
#   scrna_celltype.tsv, scrna_malignant_supp.tsv, scrna_visium_rho_summary.tsv, scrna_visium_sections.tsv (S14.6);
#   results/figures/scrna/malignant_main.png, celltype_dotplot.png, malignant_paired.png, visium_rho.png.
source("R/00_setup.R")
suppressPackageStartupMessages({ library(ggplot2) })
SC <- file.path(ROOT, "scrna"); FS <- file.path(FIG, "scrna"); dir.create(FS, showWarnings = FALSE, recursive = TRUE)
FE <- c("Signature", G_ORDER)

## ---- main result 6: malignant vs benign luminal (ex9_sc_malignant_main.R) --------------------------------------------
x <- fread(file.path(SC, "sc_pseudobulk_paper.tsv"))
x[, patient := sub("^SCG-(PCA[0-9]+)-.*", "\\1", sub("^(GSE193337_P[0-9])[nt]$", "\\1", sample))]
m <- x[celltype_major == "Malignant_luminal" & condition == "tumor"]
A <- merge(m, x[celltype_major == "Luminal" & condition == "adjacent_normal"], by = "patient", suffixes = c(".m", ".b"))
B <- merge(m, x[celltype_major == "Luminal" & condition == "tumor"], by = "sample", suffixes = c(".m", ".b"))
C <- x[celltype_major == "Luminal" & condition == "healthy"]
main6 <- rbindlist(lapply(FE, function(f) rbind(
    data.table(comparison = "A same patient, adjacent normal", feature = f, n_malignant = nrow(A), n_benign = nrow(A),
               med_malignant = median(A[[paste0(f, ".m")]]), med_benign = median(A[[paste0(f, ".b")]]),
               higher = sum(A[[paste0(f, ".m")]] > A[[paste0(f, ".b")]]),
               p = wilcox.test(A[[paste0(f, ".m")]], A[[paste0(f, ".b")]], paired = TRUE)$p.value),
    data.table(comparison = "B same tumour sample", feature = f, n_malignant = nrow(B), n_benign = nrow(B),
               med_malignant = median(B[[paste0(f, ".m")]]), med_benign = median(B[[paste0(f, ".b")]]),
               higher = sum(B[[paste0(f, ".m")]] > B[[paste0(f, ".b")]]),
               p = wilcox.test(B[[paste0(f, ".m")]], B[[paste0(f, ".b")]], paired = TRUE)$p.value),
    data.table(comparison = "C healthy donors", feature = f, n_malignant = nrow(m), n_benign = nrow(C),
               med_malignant = median(m[[f]]), med_benign = median(C[[f]]), higher = NA_integer_,
               p = wilcox.test(m[[f]], C[[f]])$p.value))))
fwrite(main6, file.path(TAB, "scrna_malignant_main.tsv"), sep = "\t")

pl <- rbind(A[, .(panel = sprintf("A. Same patient: adjacent-normal luminal\n(%d patients, paired p = %s)", nrow(A),
                                  formatC(main6[comparison %like% "^A" & feature == "Signature", p], format = "g", digits = 2)),
                  id = patient, benign = Signature.b, malignant = Signature.m, dataset = dataset.m)],
            B[, .(panel = sprintf("B. Same tumour sample: benign luminal\n(%d samples, paired p = %s)", nrow(B),
                                  formatC(main6[comparison %like% "^B" & feature == "Signature", p], format = "g", digits = 2)),
                  id = sample, benign = Signature.b, malignant = Signature.m, dataset = dataset.m)])
pl <- melt(pl, id.vars = c("panel", "id", "dataset"), variable.name = "cells", value.name = "Signature")
pl[, cells := factor(fifelse(cells == "malignant", "Malignant\nluminal", "Benign\nluminal"), c("Benign\nluminal", "Malignant\nluminal"))]
pc <- rbind(m[, .(cells = "Malignant\nluminal", Signature, dataset, id = sample)], C[, .(cells = "Healthy donor\nluminal", Signature, dataset, id = sample)])
pc[, cells := factor(cells, c("Healthy donor\nluminal", "Malignant\nluminal"))]
pc[, panel := sprintf("C. Healthy donors' luminal\n(%d vs %d samples, p = %s)", nrow(C), nrow(m),
                       formatC(main6[comparison %like% "^C" & feature == "Signature", p], format = "g", digits = 2))]
g <- ggplot(pl, aes(cells, Signature)) + geom_line(aes(group = id), colour = "grey60") + geom_point(aes(shape = dataset), size = 2.4, colour = "#c0392b") +
    geom_boxplot(data = pc, outlier.shape = NA, fill = "grey93", width = 0.5) + geom_jitter(data = pc, aes(shape = dataset), width = 0.1, size = 2.2, colour = "#c0392b") +
    facet_wrap(~panel, nrow = 1, scales = "free_x") + labs(x = NULL, y = "5-gene signature (pseudobulk log2 CPM)", shape = "Dataset",
    title = "5-gene signature in malignant vs benign luminal cells (primary PCa scRNA)", subtitle = "One point = one sample's pseudobulk (>= 20 cells); Wilcoxon tests") +
    theme_bw(10.5) + theme(legend.position = "bottom")
ggsave(file.path(FS, "malignant_main.png"), g, width = 11, height = 4.9, dpi = 180)

## ---- S14.6: per-cell-type dot plot (ex6_sc_spatial.R, scRNA part) -----------------------------------------------------
sct <- fread(file.path(SC, "sc_celltype_paper.tsv"))
fwrite(sct, file.path(TAB, "scrna_celltype.tsv"), sep = "\t")
OD <- c("Malignant_luminal", "Luminal", "Basal", "Club", "Fibroblast", "SMC_Pericyte", "Endothelial", "T", "NK", "B", "Plasma", "Myeloid", "Mast", "pDC")
g <- ggplot(sct[, `:=`(celltype_major = factor(celltype_major, rev(intersect(OD, celltype_major))), gene = factor(gene, G_ORDER))], aes(gene, celltype_major)) +
    geom_point(aes(size = pct, colour = pb_median_log2cpm)) + scale_colour_viridis_c(name = "Pseudobulk\nlog2(CPM+1)\nmedian") + scale_size_area(max_size = 9, name = "% cells > 0") +
    labs(x = NULL, y = NULL, title = "Signature genes by cell type", subtitle = "Primary PCa scRNA (GSE181294, GSE193337, GSE157703): 177,039 cells, 47 samples") + theme_bw(10)
ggsave(file.path(FS, "celltype_dotplot.png"), g, width = 7.8, height = 5.6, dpi = 180)

## ---- S14.6: malignant vs benign luminal, same-tumour paired + vs healthy donors (ex6_sc_spatial.R `mal` table) -------
mal <- fread(file.path(SC, "sc_malignant_paper.tsv"))
fwrite(mal, file.path(TAB, "scrna_malignant_supp.tsv"), sep = "\t")
pm <- dcast(x[celltype_major %in% c("Malignant_luminal", "Luminal") & condition == "tumor"], sample ~ celltype_major, value.var = c("Signature", G_ORDER))
pm <- pm[complete.cases(pm)]
pl2 <- melt(pm, id.vars = "sample", measure.vars = c("Signature_Luminal", "Signature_Malignant_luminal"))
pl2[, variable := factor(fifelse(grepl("Malignant", variable), "Malignant luminal", "Benign luminal"), c("Benign luminal", "Malignant luminal"))]
g <- ggplot(pl2, aes(variable, value, group = sample)) + geom_line(colour = "grey60") + geom_point(size = 2, colour = "#c0392b") +
    labs(x = NULL, y = "Signature (pseudobulk log2 CPM)", title = "Malignant vs benign luminal cells of the same tumour sample",
         subtitle = sprintf("%d samples, paired Wilcoxon p = %s", nrow(pm), formatC(mal[feature == "Signature", paired_wilcox_p], format = "g", digits = 2))) + theme_bw(10)
ggsave(file.path(FS, "malignant_paired.png"), g, width = 4.6, height = 4.6, dpi = 180)

## ---- S14.6: Visium (ex6_sc_spatial.R, spatial part) -------------------------------------------------------------------
vr <- fread(file.path(SC, "visium_rho_paper.tsv"))
vr_sum <- vr[, .(sections = .N, median_rho = median(rho, na.rm = TRUE), min = min(rho, na.rm = TRUE), max = max(rho, na.rm = TRUE)), by = .(group, feature, fraction)][order(feature, fraction, group)]
fwrite(vr_sum, file.path(TAB, "scrna_visium_rho_summary.tsv"), sep = "\t")
g <- ggplot(vr[, `:=`(feature = factor(fifelse(feature == "Signature", "5-gene signature", feature), c("5-gene signature", G_ORDER)), group = fifelse(group == "BPH", "BPH", "PCa"))],
            aes(fraction, rho, colour = group)) + geom_hline(yintercept = 0, colour = "grey60") + geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.6), size = 1.3) +
    facet_wrap(~feature, nrow = 1) + scale_colour_manual(values = c(BPH = "#7f8c8d", PCa = "#c0392b"), name = NULL) +
    labs(x = NULL, y = "Spearman rho within section (spots)", title = "Visium (GSE278936): signature / genes vs spot composition, each section separately") +
    theme_bw(9.5) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(FS, "visium_rho.png"), g, width = 14, height = 4.4, dpi = 170)

vs <- fread(file.path(SC, "visium_sections_paper.tsv"))
fwrite(vs, file.path(TAB, "scrna_visium_sections.tsv"), sep = "\t")
pca_vs_bph_p <- sapply(FE, function(f) signif(wilcox.test(vs[group != "BPH", get(f)], vs[group == "BPH", get(f)])$p.value, 2))

options(width = 200)
print(main6, digits = 3)
print(vr_sum, digits = 2)
cat("Wilcoxon PCa vs BPH (epithelium-rich pseudobulk):", paste(names(pca_vs_bph_p), pca_vs_bph_p, collapse = "; "), "\n")
