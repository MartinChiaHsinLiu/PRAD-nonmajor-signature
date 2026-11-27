#!/usr/bin/env Rscript
# Step 2. Stockholm copy number from the raw Affymetrix SNP6 arrays (GSE70770, GPL6801; 89 tumours + 91 matched blood / benign samples).
# crlmm genotyping + crlmmCopynumber on all 180 arrays in one batch -> log R ratio (calculateRBaf); tumour LRR minus matched-normal LRR
# (blood > benign prostate > adjacent normal; removes germline CNV and probe effects), median-centred -> CBS segmentation (DNAcopy,
# autosomes, alpha 0.01, sdundo 2). Used in step 5 for deep-deletion calls of the NCCN HRR / MMR genes.
# Output: data/proc/cn/stockholm_segments.tsv (the LRR matrix is cached in data/proc/cn/stockholm_lrr.rds; crlmm takes several hours).
source("R/00_setup.R")
suppressPackageStartupMessages({ library(crlmm); library(ff); library(DNAcopy) })
D <- file.path(RAW, "geo", "GSE70770_snp6"); OUT <- file.path(PROC, "cn"); dir.create(OUT, showWarnings = FALSE)
ldPath(file.path(OUT, "stockholm_ff")); dir.create(ldPath(), showWarnings = FALSE); ocProbesets(100000); ocSamples(200)
man <- fread(file.path(ROOT, "download", "manifests", "GSE70770_snp6_manifest.tsv"), header = FALSE, col.names = c("gsm", "title", "url"))
man[, `:=`(file = file.path(D, basename(url)), patient = sub("_.*", "", title), type = sub("^[^_]+_", "", title))]
man <- man[file.exists(file)]; stopifnot(nrow(man) == 180)
cels <- sub("\\.gz$", "", man$file)
for (i in which(!file.exists(cels))) system(sprintf("gunzip -k %s", shQuote(man$file[i])))
man[, cel := cels]
if (!file.exists(file.path(OUT, "stockholm_lrr.rds"))) {
    cnSet <- genotype(man$cel, cdfName = "genomewidesnp6", batch = rep("1", nrow(man)), SNRMin = 3)
    crlmmCopynumber(cnSet)
    rb <- calculateRBaf(cnSet)
    lrr <- do.call(rbind, lapply(rb$lrr, function(x) as.matrix(x[, ]))) / 100
    pos <- data.table(id = featureNames(cnSet), chr = chromosome(cnSet), pos = position(cnSet))
    pos <- pos[match(rownames(lrr), id)]
    saveRDS(list(lrr = lrr, pos = pos, man = man), file.path(OUT, "stockholm_lrr.rds"))
}
x <- readRDS(file.path(OUT, "stockholm_lrr.rds")); lrr <- x$lrr; pos <- x$pos
colnames(lrr) <- man$gsm[match(basename(colnames(lrr)), basename(man$cel))]
keep <- !is.na(pos$chr) & pos$chr %in% 1:22 & rowSums(is.na(lrr)) == 0
lrr <- lrr[keep, ]; pos <- pos[keep]; o <- order(pos$chr, pos$pos); lrr <- lrr[o, ]; pos <- pos[o]
tum <- man[type == "tumor"]; nrm <- man[type != "tumor"]
nrm[, rank := match(type, c("blood", "normal", "adjacent_normal"))]; setorder(nrm, rank)
set.seed(20261111)  # DNAcopy uses permutations; seed added for the public code (the original run had none)
segs <- list()
for (i in seq_len(nrow(tum))) {
    nm <- nrm[patient == tum$patient[i], gsm][1]
    v <- lrr[, tum$gsm[i]] - if (!is.na(nm)) lrr[, nm] else apply(lrr[, nrm$gsm], 1, median)
    v <- v - median(v)
    cna <- smooth.CNA(CNA(v, pos$chr, pos$pos, data.type = "logratio", sampleid = tum$patient[i]))
    s <- segment(cna, alpha = 0.01, min.width = 5, undo.splits = "sdundo", undo.SD = 2, verbose = 0)$output
    segs[[i]] <- as.data.table(s)[, matched_normal := !is.na(nm)]
}
seg <- rbindlist(segs); fwrite(seg, file.path(OUT, "stockholm_segments.tsv"), sep = "\t")
msg("Stockholm: %d tumours segmented (%d with a matched normal)", uniqueN(seg$ID), sum(seg[, any(matched_normal), by = ID]$V1))
