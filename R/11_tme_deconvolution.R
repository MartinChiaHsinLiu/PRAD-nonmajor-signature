#!/usr/bin/env Rscript
# Step 11. Tumour-microenvironment estimates of the non-major tumours (immunedeconv): TIMER (indication prad), CIBERSORT relative (LM22,
# user-supplied CIBERSORT.R v1.02, no permutations), quanTIseq, MCP-counter, EPIC, xCell, ESTIMATE; plus TIDE (python/tide.py).
# Input = linear scale of the analysis values: TCGA TPM (GDC STAR), DKFZ TPM (from RPKM), Stockholm / CamCaP 2^(HT-12 log2 value), all genes;
# arrays = TRUE for the two Illumina cohorts. quanTIseq and EPIC are designed for TPM; their array results are flagged and not used.
# Each cohort x method runs in its own R process (quanTIseq crashed in the same session after CIBERSORT's forked workers):
#   Rscript R/11_tme_deconvolution.R            prepares the input, runs every cohort x method and combines the results
#   Rscript R/11_tme_deconvolution.R <cohort> <method>   one run
# CIBERSORT is not redistributed: put CIBERSORT.R and LM22.txt (https://cibersortx.stanford.edu, free registration) in data/raw/cibersort/.
# Output: results/tables/tme_deconvolution_long.tsv; data/proc/tme_expr_log2.rds (log2 values reused by TIDE, step 13 and step 14);
#   data/proc/tide_input/tide_in_<cohort>.tsv.gz (genes centred within cohort, the TIDE input normalisation).
source("R/00_setup.R")
suppressPackageStartupMessages({ library(immunedeconv) })
set_cibersort_binary(file.path(RAW, "cibersort", "CIBERSORT.R")); set_cibersort_mat(file.path(RAW, "cibersort", "LM22.txt"))
a <- commandArgs(TRUE); EX <- file.path(PROC, "tme_expr_lin.rds"); DD <- file.path(PROC, "deconv"); dir.create(DD, showWarnings = FALSE)
meth <- c("timer", "cibersort", "quantiseq", "mcp_counter", "epic", "xcell", "estimate")
if (length(a) == 0) {
    grp <- fread(file.path(PROC, "scores.tsv"))
    E <- list(TCGA = list(x = 2^read_tcga_tpm() - 1, arrays = FALSE), DKFZ = list(x = read_dkfz_tpm(log = FALSE), arrays = FALSE),
              Stockholm = list(x = 2^readRDS(file.path(PROC, "cohorts", "Stockholm.rds"))$expr, arrays = TRUE),
              CamCaP = list(x = 2^readRDS(file.path(PROC, "cohorts", "CamCaP.rds"))$expr, arrays = TRUE))
    for (k in names(E)) { x <- E[[k]]$x[, grp[cohort == k, sample]]; E[[k]]$x <- x[rowSums(is.na(x)) == 0, ] }  # 3 array genes carry NAs
    L <- lapply(E, function(e) log2(e$x + !e$arrays)); saveRDS(L, file.path(PROC, "tme_expr_log2.rds")); saveRDS(E, EX)
    TI <- file.path(PROC, "tide_input"); dir.create(TI, showWarnings = FALSE)
    for (k in names(L)) { x <- L[[k]]; x <- x[rowSums(is.na(x)) == 0 & apply(x, 1, sd) > 0, ]; x <- x - rowMeans(x)
        fwrite(data.table(gene = rownames(x), x), file.path(TI, sprintf("tide_in_%s.tsv.gz", k)), sep = "\t") }
    me_path <- normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
    for (k in names(E)) for (me in meth) {
        st <- system2(file.path(R.home("bin"), "Rscript"), c(me_path, k, me), stdout = file.path(DD, sprintf("%s_%s.log", k, me)), stderr = file.path(DD, sprintf("%s_%s.err", k, me)))
        msg("%-9s %-12s exit %d", k, me, st) }
    res <- rbindlist(lapply(list.files(DD, "\\.tsv$", full.names = TRUE), fread))
    res[, tpm_method_on_array := method %in% c("quantiseq", "epic") & cohort %in% c("Stockholm", "CamCaP")]
    fwrite(res[, .(cohort, sample, method, cell_type, value, tpm_method_on_array)], file.path(TAB, "tme_deconvolution_long.tsv"), sep = "\t")
    print(res[, .(n_cell_types = uniqueN(cell_type), n_samples = uniqueN(sample)), by = .(cohort, method)])
} else {
    k <- a[1]; me <- a[2]; E <- readRDS(EX); x <- E[[k]]$x
    wd <- tempfile("cbs"); dir.create(wd); setwd(wd)  # CIBERSORT.R writes CIBERSORT-Results.txt to the working directory
    o <- deconvolute(x, me, tumor = TRUE, arrays = E[[k]]$arrays, indications = rep("prad", ncol(x)))
    fwrite(melt(as.data.table(o), id.vars = "cell_type", variable.name = "sample", value.name = "value")[, `:=`(cohort = k, method = me)],
           file.path(DD, sprintf("%s_%s.tsv", k, me)), sep = "\t")
}
