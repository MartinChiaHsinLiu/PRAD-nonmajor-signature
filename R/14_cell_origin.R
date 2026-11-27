#!/usr/bin/env Rscript
# Step 14. Which cells express the 5 signature genes?
#   (a) Bulk: Spearman rho of each gene with ESTIMATE purity / immune / stromal score (step 11) and ABSOLUTE purity (TCGA), non-major tumours,
#       analysis scale (log2); percentile of the gene's rho among all expressed genes (RNA-seq: mean log2 > 1). Reference genes: epithelial
#       KLK3, EPCAM, AR; immune PTPRC, CD3E, CD68; fibroblast COL1A1.
#   (b) Public prostate-cancer scRNA-seq curated by TISCH2 (uniform processing and cell-type annotation): GSE141445 and GSE176031 (primary)
#       and GSE137829 (CRPC). TISCH2 distributes the mean normalised expression per major-lineage cell type; share of a gene's transcripts per
#       cell type = mean x cell number / sum over cell types. The GSE176031 archive is named PAAD_ by TISCH2; its content is prostate
#       (KLK3, MSMB high; PRSS1, CPA1 ~ 0).
# Output: results/tables/cell_origin_bulk_rho.tsv, cell_origin_tisch2.tsv; results/figures/cell_origin_bulk.png, cell_origin_tisch2.png.
source("R/00_setup.R")
suppressPackageStartupMessages({ library(ggplot2) })
REF <- c(KLK3 = "Epithelial", EPCAM = "Epithelial", AR = "Epithelial", PTPRC = "Immune", CD3E = "Immune", CD68 = "Immune", COL1A1 = "Fibroblast")
## (a) bulk
E <- readRDS(file.path(PROC, "tme_expr_log2.rds")); g <- fread(file.path(PROC, "scores.tsv"))
dc <- fread(file.path(TAB, "tme_deconvolution_long.tsv"))[method == "estimate" & cell_type %in% c("tumor purity", "immune score", "stroma score")]
dc[, measure := c(`tumor purity` = "ESTIMATE purity", `immune score` = "ESTIMATE immune", `stroma score` = "ESTIMATE stromal")[cell_type]]
ab <- fread(file.path(RAW, "tcga", "pancanatlas", "TCGA_mastercalls.abs_tables_JSedit.fixed.txt"))[`call status` == "called" & grepl("-01$", array)]
ab <- ab[, .(cohort = "TCGA", sample = substr(array, 1, 12), measure = "ABSOLUTE purity", value = purity)][!duplicated(sample)]
M <- rbind(dc[, .(cohort, sample, measure, value)], ab)
res <- rbindlist(lapply(CO, function(k) { x <- E[[k]][, g[cohort == k, sample]]
    if (k %in% c("TCGA", "DKFZ")) x <- x[rowMeans(x) > 1, ]
    rbindlist(lapply(unique(M[cohort == k, measure]), function(m) { mm <- M[cohort == k & measure == m]; s <- intersect(colnames(x), mm$sample)
        v <- mm$value[match(s, mm$sample)]; rk <- apply(x[, s], 1, rank); r_all <- cor(rk, rank(v))[, 1]
        gs <- intersect(c(G_ORDER, names(REF)), rownames(x))
        data.table(cohort = k, measure = m, n = length(s), gene = gs, rho = r_all[gs],
                   p = sapply(gs, function(z) suppressWarnings(cor.test(x[z, s], v, method = "spearman")$p.value)),
                   percentile = 100 * ecdf(r_all)(r_all[gs]), n_genes = length(r_all)) })) }))
res[, class := fifelse(gene %in% G_ORDER, "Signature", REF[gene])]
fwrite(res, file.path(TAB, "cell_origin_bulk_rho.tsv"), sep = "\t")
h <- copy(res); h[, col := factor(paste(measure, cohort, sep = "\n"), unique(paste(measure, cohort, sep = "\n")[order(factor(measure, c("ABSOLUTE purity", "ESTIMATE purity", "ESTIMATE immune", "ESTIMATE stromal")), factor(cohort, CO))]))]
h[, gene := factor(gene, rev(c(G_ORDER, names(REF))))]
p1 <- ggplot(h, aes(col, gene, fill = rho)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", rho)), size = 2.6) +
    scale_fill_gradient2(low = "#2b6cb0", mid = "white", high = "#c0392b", limits = c(-1, 1), name = "Spearman rho") +
    facet_grid(factor(class, c("Signature", "Epithelial", "Immune", "Fibroblast")) ~ ., scales = "free_y", space = "free_y") +
    labs(x = NULL, y = NULL) + theme_minimal(base_size = 9) + theme(panel.grid = element_blank(), strip.text.y = element_text(angle = 0, face = "bold"))
ggsave(file.path(FIG, "cell_origin_bulk.png"), p1, width = 11, height = 4.8, dpi = 150, bg = "white")
## (b) TISCH2
T2 <- file.path(RAW, "tisch2")
DS <- c(GSE141445 = "Primary PCa (GSE141445)", GSE176031 = "Primary PCa (GSE176031)", GSE137829 = "CRPC (GSE137829)")
CLS <- c(Malignant = "Tumour / epithelial", Epithelial = "Tumour / epithelial", Fibroblasts = "Stromal", Myofibroblasts = "Stromal",
         Endothelial = "Stromal", SMC = "Stromal", Progenitor = "Other")
tr <- rbindlist(lapply(names(DS), function(id) {
    f <- Sys.glob(file.path(T2, sprintf("*_%s_Expression/*_%s_expression_Celltype_majorlineage.txt", id, id)))
    hd <- strsplit(readLines(f, n = 1), "\t")[[1]]
    x <- fread(f, skip = 1, header = FALSE)  # the header lacks the gene-column name
    stopifnot(ncol(x) == length(hd) + 1); setnames(x, c("gene", hd)); x <- x[gene %in% c(G_ORDER, names(REF))]
    stopifnot(!anyDuplicated(x$gene))
    mt <- fread(file.path(T2, sprintf("PRAD_%s_CellMetainfo_table.tsv", id)))[, .N, by = .(cell_type = `Celltype (major-lineage)`)]
    l <- melt(x, id.vars = "gene", variable.name = "cell_type", value.name = "mean_expr")[, cell_type := as.character(cell_type)]
    l <- merge(l, mt, by = "cell_type", all.x = TRUE)[, `:=`(dataset = id, label = DS[[id]])]
    l[, scaled := if (max(mean_expr) > 0) mean_expr / max(mean_expr) else 0, by = gene]
    l[, top := cell_type[which.max(mean_expr)], by = gene]
    l[, share := mean_expr * N / sum(mean_expr * N), by = gene] }))
tr[, compartment := fifelse(cell_type %in% names(CLS), CLS[cell_type], "Immune")]
tr[, class := fifelse(gene %in% G_ORDER, "Signature", REF[gene])]
fwrite(tr, file.path(TAB, "cell_origin_tisch2.tsv"), sep = "\t")
print(dcast(tr, dataset + gene ~ compartment, value.var = "share", fun.aggregate = sum), digits = 2)
ord <- c("Malignant", "Epithelial", "Fibroblasts", "Myofibroblasts", "SMC", "Endothelial", "Progenitor", "CD8T", "CD8Tex", "Treg", "B", "Plasma", "Mono/Macro", "Mast")
tr[, cell_type := factor(cell_type, intersect(ord, unique(cell_type)))]; tr[, gene := factor(gene, rev(c(G_ORDER, names(REF))))]
p <- ggplot(tr, aes(cell_type, gene, fill = scaled)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", mean_expr)), size = 2.2) +
    scale_fill_gradient(low = "white", high = "#c0392b", limits = c(0, 1), name = "Scaled to the\nhighest cell type") +
    facet_grid(factor(class, c("Signature", "Epithelial", "Immune", "Fibroblast")) ~ factor(label, DS), scales = "free", space = "free") +
    labs(x = NULL, y = NULL, caption = "Numbers = mean normalised expression (TISCH2); colour = mean scaled to the gene's highest cell type in that dataset") +
    theme_minimal(base_size = 9) + theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1), strip.text.y = element_text(angle = 0, face = "bold"))
ggsave(file.path(FIG, "cell_origin_tisch2.png"), p, width = 12, height = 5.2, dpi = 150, bg = "white")
