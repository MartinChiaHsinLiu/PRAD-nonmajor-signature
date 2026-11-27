#!/usr/bin/env Rscript
# Step 5. Non-major classification of the validation cohorts with the DNA data each cohort has (same NCCN rule as step 4; because one
# alteration class is missing in each cohort, the non-major group is an upper bound).
#   DKFZ (cBioPortal prostate_dkfz_2018, WGS mutations): truncating or hotspot mutation in the 22 NCCN HRR / MMR genes, or TMB >= 10.
#   Stockholm (SNP6, step 2) and CamCaP (Omni2.5, step 3): deep deletion of the 22 genes, no mutation / MSI / TMB data.
#     Calibration of the array log2 ratios on TCGA (SNP6 segments + GISTIC calls of the same genes and PTEN, NKX3-1, CHD1, RB1, TP53, CDKN1B,
#     MAP3K7): gene value = length-weighted mean of the overlapping segments; TCGA threshold = value that best separates GISTIC -2 from -1
#     (Youden). Platform factor = median over PTEN, NKX3-1, CHD1 and the 5% / 10% quantiles of (cohort quantile / TCGA quantile), quantiles
#     < -0.2 in TCGA only. Cohort threshold = TCGA threshold x factor. A call counts only if the gene's own mRNA (z within the cohort,
#     HT-12) is <= -1 (biallelic loss should silence the gene; array CN calls alone over-call). act_conc = called.
# Segments: by default the segment files of the paper, copy_number/{stockholm,camcap}_segments_paper.tsv (the original CBS run used random
#   permutations without a seed; re-segmenting with steps 2-3, now seeded, changes one borderline Stockholm call, STKHLM6929 FANCA -0.143 ->
#   -0.213 vs threshold -0.167, so the Stockholm non-major group would be 79 instead of 80 tumours). PRAD_SEGMENTS=recomputed uses the
#   output of steps 2-3 (data/proc/cn/) instead.
# Output: data/proc/nonmajor_validation_calls.tsv (cohort, sample, act / act_conc), results/tables/nonmajor_validation_deepdel.tsv.
source("R/00_setup.R")
suppressPackageStartupMessages({ library(GenomicRanges); library(TxDb.Hsapiens.UCSC.hg19.knownGene); library(org.Hs.eg.db) })
PB <- file.path(PROC, "cohorts")
## DKFZ: mutations
st <- "prostate_dkfz_2018"
m <- fread(file.path(CB, st, "data_mutations.txt"), skip = "Hugo_Symbol"); cs <- fread(file.path(CB, st, "data_clinical_sample.txt"), skip = 4)
tr <- c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Nonstop_Mutation", "Translation_Start_Site")
a <- m[Hugo_Symbol %in% NCCN22 & (Variant_Classification %in% tr | (!is.na(Hotspot) & Hotspot == 1)), unique(Tumor_Sample_Barcode)]
dk <- cs[, .(cohort = "DKFZ", sample = SAMPLE_ID, patient = PATIENT_ID, act = SAMPLE_ID %in% a | (!is.na(TMB_NONSYNONYMOUS) & TMB_NONSYNONYMOUS >= 10))]
## Stockholm, CamCaP: deep deletions
calg <- c("PTEN", "NKX3-1", "CHD1", "RB1", "TP53", "CDKN1B", "MAP3K7")
txg <- suppressMessages(genes(TxDb.Hsapiens.UCSC.hg19.knownGene)); txg$symbol <- suppressMessages(mapIds(org.Hs.eg.db, txg$gene_id, "SYMBOL", "ENTREZID"))
gr <- txg[txg$symbol %in% c(NCCN22, calg) & seqnames(txg) %in% paste0("chr", 1:22)]; seqlevels(gr) <- sub("chr", "", seqlevels(gr))
genecn <- function(seg) { s <- GRanges(as.character(seg$chrom), IRanges(seg$loc.start, seg$loc.end), id = seg$ID, v = seg$seg.mean)
    ov <- findOverlaps(gr, s); w <- width(pintersect(gr[queryHits(ov)], s[subjectHits(ov)]))
    data.table(gene = gr$symbol[queryHits(ov)], ID = s$id[subjectHits(ov)], v = s$v[subjectHits(ov)], w = w)[, .(cn = sum(v * w) / sum(w)), by = .(gene, ID)] }
TD <- file.path(CB, "prad_tcga_pan_can_atlas_2018")
tc <- genecn(fread(file.path(TD, "data_cna_hg19.seg")))
gi <- melt(fread(file.path(TD, "data_cna.txt"))[Hugo_Symbol %in% c(NCCN22, calg), -2], id.vars = "Hugo_Symbol", variable.name = "ID", value.name = "gistic")
tc <- merge(tc, gi[, .(gene = Hugo_Symbol, ID = as.character(ID), gistic)], by = c("gene", "ID"))
ts <- seq(-1.5, -0.1, by = 0.01)
t0 <- ts[which.max(sapply(ts, function(t) mean(tc[gistic == -2, cn] <= t) + mean(tc[gistic == -1, cn] > t) - 1))]
msg("TCGA calibration: %d gene-tumour pairs, threshold %.2f", nrow(tc), t0)
SEGS <- Sys.getenv("PRAD_SEGMENTS", "paper"); stopifnot(SEGS %in% c("paper", "recomputed"))
segf <- function(k) if (SEGS == "paper") file.path(ROOT, "copy_number", sprintf("%s_segments_paper.tsv", k)) else file.path(PROC, "cn", sprintf("%s_segments.tsv", k))
msg("segments: %s (%s, %s)", SEGS, segf("stockholm"), segf("camcap"))
sk <- readRDS(file.path(PB, "Stockholm.rds")); seg_s <- fread(segf("stockholm"))
cc <- readRDS(file.path(PB, "CamCaP.rds")); seg_c <- fread(segf("camcap"))
ph <- fread(file.path(PB, "GSE70770_GPL10558_pheno.tsv"))[, .(sample = gsm, pid = sub(".*_", "", title))]
map_c <- merge(cc$clin[, .(sample)], ph, by = "sample")[pid %in% seg_c$ID & !grepl("^(ALCaP|ARM|NS)", pid), .(ID = pid, sample)]
co <- list(Stockholm = list(seg = seg_s, map = sk$clin[patient %in% seg_s$ID, .(ID = patient, sample)]), CamCaP = list(seg = seg_c, map = map_c))
qs <- c(0.05, 0.10); out <- list(); calls <- list()
for (k in names(co)) {
    x <- genecn(co[[k]]$seg[ID %in% co[[k]]$map$ID])
    fr <- unlist(lapply(c("PTEN", "NKX3-1", "CHD1"), function(g) { a <- quantile(tc[gene == g, cn], qs); b <- quantile(x[gene == g, cn], qs); (b / a)[a < -0.2] }))
    f <- median(fr); th <- t0 * f
    o <- readRDS(file.path(PB, paste0(k, ".rds"))); cl <- as.data.table(o$clin)
    ez <- t(scale(t(o$expr[intersect(NCCN22, rownames(o$expr)), , drop = FALSE])))
    d <- x[gene %in% NCCN22 & cn <= th]
    tum <- merge(co[[k]]$map, cl[, .(sample, bcr_event, bcr_time_m)], by = "sample"); tum[, act := ID %in% d$ID]
    mr <- merge(d, co[[k]]$map, by = "ID")[gene %in% rownames(ez) & sample %in% colnames(ez)]
    mr[, z := ez[cbind(gene, sample)]]; tum[, act_conc := ID %in% mr[z <= -1, ID]]
    out[[k]] <- data.table(cohort = k, scale_factor = round(f, 2), threshold = round(th, 3), tumours = nrow(tum), cn_call_only = sum(tum$act),
                           cn_call_and_mRNA = sum(tum$act_conc), genes_called = paste(names(sort(table(mr[z <= -1, gene]), decreasing = TRUE)), collapse = ","),
                           non_major = sum(!tum$act_conc), nm_BCR_events = sum(tum[act_conc == FALSE, bcr_event] == 1, na.rm = TRUE))
    calls[[k]] <- tum[, .(cohort = k, sample, ID, act, act_conc)] }
fwrite(rbindlist(out), file.path(TAB, "nonmajor_validation_deepdel.tsv"), sep = "\t"); print(rbindlist(out))
fwrite(rbind(rbindlist(calls), dk[, .(cohort, sample, ID = patient, act, act_conc = act)]), file.path(PROC, "nonmajor_validation_calls.tsv"), sep = "\t")
msg("DKFZ: %d samples, %d with an NCCN alteration", nrow(dk), sum(dk$act))
