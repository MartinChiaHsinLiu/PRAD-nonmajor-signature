#!/usr/bin/env Rscript
# Step 3. CamCaP copy number from the raw Illumina HumanOmni2.5-8 IDATs (GSE70770; GPL16104 + GPL20641). No cluster (egt) file is public,
# so total intensity is used: Infinium II autosomal probes of the GPL20641 manifest whose address is on every array; per array Red and Grn
# scaled to their probe medians, R = Red + Grn; tumour log2 R minus matched-normal log2 R (germline preferred over benign tissue);
# median-centred; 10-probe bins (median) -> CBS segmentation (DNAcopy, alpha 0.01, sdundo 2), as for Stockholm.
# Arrays: CamCaP tumours with HT-12 expression and one matched normal per patient (download/manifests/GSE70770_omni_idat_manifest.tsv).
# Output: data/proc/cn/camcap_segments.tsv (binned log ratios cached in data/proc/cn/camcap_omni_bins.rds).
source("R/00_setup.R")
suppressPackageStartupMessages({ library(illuminaio); library(DNAcopy) })
D <- file.path(RAW, "geo", "GSE70770_omni"); OUT <- file.path(PROC, "cn"); dir.create(OUT, showWarnings = FALSE)
man <- fread(file.path(ROOT, "download", "manifests", "GSE70770_omni_idat_manifest.tsv"))[, file := file.path(D, Name)][file.exists(file)]
arr <- unique(man[, .(gsm, pid, type2, platform, base = sub("_(Grn|Red)\\.idat\\.gz$", "", file))])
arr <- arr[file.exists(paste0(base, "_Grn.idat.gz")) & file.exists(paste0(base, "_Red.idat.gz"))]
pairs <- merge(arr[type2 == "tumour", .(pid, t = base, tplat = platform)], arr[type2 != "tumour", .(pid, n = base, ntype = type2, nplat = platform)], by = "pid")
msg("tumour-normal pairs: %d (germline %d, benign %d)", nrow(pairs), sum(pairs$ntype == "germline"), sum(pairs$ntype == "benign"))
if (!file.exists(file.path(OUT, "camcap_omni_bins.rds"))) {
    mf <- file.path(D, "GPL20641_HumanOmni25M-8v1-1_B.csv.gz")
    sec <- as.integer(sub(":.*", "", system(sprintf("zcat %s | grep -n '^\\[' ", shQuote(mf)), intern = TRUE)))  # [Heading] [Assay] [Controls]
    pm <- fread(cmd = sprintf("zcat %s | sed -n '%d,%dp'", shQuote(mf), sec[2] + 1, sec[3] - 1), select = c("Name", "AddressA_ID", "AddressB_ID", "Chr", "MapInfo"),
                colClasses = list(character = c("AddressA_ID", "AddressB_ID")))
    pm <- pm[, .(Name, a = as.numeric(AddressA_ID), b = as.numeric(AddressB_ID), Chr, MapInfo)][is.na(b) & Chr %in% as.character(1:22) & MapInfo > 0]
    pm[, chr := as.integer(Chr)]
    rd <- function(base) { g <- readIDAT(paste0(base, "_Grn.idat.gz"))$Quants; r <- readIDAT(paste0(base, "_Red.idat.gz"))$Quants
        a <- as.numeric(rownames(g)); list(a = a, g = g[, "Mean"], r = r[match(a, as.numeric(rownames(r))), "Mean"]) }
    common <- pm$a
    for (b in unique(c(pairs$t, pairs$n))) { x <- readIDAT(paste0(b, "_Grn.idat.gz"))$Quants; common <- intersect(common, as.numeric(rownames(x))) }
    pm <- pm[a %in% common]; setorder(pm, chr, MapInfo); pm[, bin := (seq_len(.N) - 1) %/% 10, by = chr]
    bins <- pm[, .(pos = as.integer(median(MapInfo))), by = .(chr, bin)]
    msg("probes used: %d -> %d bins", nrow(pm), nrow(bins))
    lr <- function(base) { x <- rd(base); i <- match(pm$a, x$a); g <- x$g[i] / median(x$g[i], na.rm = TRUE); r <- x$r[i] / median(x$r[i], na.rm = TRUE)
        log2(pmax(g + r, 0.01)) }
    V <- sapply(seq_len(nrow(pairs)), function(k) { v <- lr(pairs$t[k]) - lr(pairs$n[k]); v <- v - median(v, na.rm = TRUE)
        pm[, .(m = median(v[.I], na.rm = TRUE)), by = .(chr, bin)]$m })
    colnames(V) <- pairs$pid
    saveRDS(list(V = V, bins = bins, pairs = pairs), file.path(OUT, "camcap_omni_bins.rds"))
}
x <- readRDS(file.path(OUT, "camcap_omni_bins.rds")); V <- x$V; bins <- x$bins
set.seed(20261111)  # DNAcopy uses permutations; seed added for the public code (the original run had none)
segs <- rbindlist(lapply(colnames(V), function(s) { ok <- is.finite(V[, s])
    cna <- smooth.CNA(CNA(V[ok, s], bins$chr[ok], bins$pos[ok], data.type = "logratio", sampleid = s))
    as.data.table(segment(cna, alpha = 0.01, min.width = 5, undo.splits = "sdundo", undo.SD = 2, verbose = 0)$output) }))
fwrite(segs, file.path(OUT, "camcap_segments.tsv"), sep = "\t"); msg("CamCaP: %d tumours segmented", uniqueN(segs$ID))
