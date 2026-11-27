#!/usr/bin/env Rscript
# Step 15. Predicted drug response of the non-major tumours (oncoPredict calcPhenotype, ridge regression), trained on the oncoPredict training
# sets (OSF c6tfx, DataFiles.zip): GDSC2 = RMA log2 expression of 805 cell lines, phenotype IC50 (exp of the distributed ln IC50); CTRP2 =
# log2(TPM + 1) of 829 cell lines, phenotype AUC. Test input = analysis scale (data/proc/tme_expr_log2.rds). Settings of the oncoPredict
# vignette: batchCorrect = "eb" (ComBat), powerTransformPhenotype = TRUE, removeLowVaryingGenes = 0.2 (from the homogenised data),
# minNumSamples = 10, selection = 1. Higher prediction = more resistant.
# Each cohort x training set x drug chunk runs in its own single-threaded R process (ComBat and the gene filter are deterministic, so each
# chunk sees the same homogenised data as a single run): Rscript R/15_drug_oncopredict.R runs all 24 jobs (PRAD_CORES at a time) and
# combines them; Rscript R/15_drug_oncopredict.R <cohort> <GDSC2|CTRP2> <chunk> <n_chunks> runs one job.
# Output: data/proc/oncopredict/<cohort>_<set>.tsv (sample x drug).
source("R/00_setup.R")
TR <- file.path(RAW, "oncopredict", "DataFiles", "DataFiles", "Training Data")
OD <- file.path(PROC, "oncopredict"); CD <- file.path(OD, "chunks"); dir.create(CD, recursive = TRUE, showWarnings = FALSE); NCH <- 3
a <- commandArgs(TRUE)
if (length(a) == 0) {
    me <- normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
    jobs <- CJ(k = CO, s = c("GDSC2", "CTRP2"), i = seq_len(NCH), sorted = FALSE)
    invisible(parallel::mclapply(seq_len(nrow(jobs)), function(j) { lg <- file.path(CD, sprintf("%s_%s_%d.log", jobs$k[j], jobs$s[j], jobs$i[j]))
        system2(file.path(R.home("bin"), "Rscript"), c("--max-ppsize=500000", me, jobs$k[j], jobs$s[j], jobs$i[j], NCH), stdout = lg, stderr = lg,
                env = c("OPENBLAS_NUM_THREADS=1", "OMP_NUM_THREADS=1", "MKL_NUM_THREADS=1", "FLEXIBLAS_NUM_THREADS=1")) }, mc.cores = min(NCORES, nrow(jobs))))
    for (k in CO) for (s in c("GDSC2", "CTRP2")) {
        f <- file.path(CD, sprintf("%s_%s_%d.tsv", k, s, seq_len(NCH))); if (!all(file.exists(f))) stop(k, " ", s, ": missing chunks, see the logs in ", CD)
        o <- Reduce(function(x, y) merge(x, y, by = "sample", sort = FALSE), lapply(f, fread))
        fwrite(o, file.path(OD, sprintf("%s_%s.tsv", k, s)), sep = "\t"); msg("%s %s: %d samples x %d drugs", k, s, nrow(o), ncol(o) - 1) }
    quit("no")
}
suppressPackageStartupMessages(library(oncoPredict))
k <- a[1]; s <- a[2]; ch <- as.integer(a[3]); nch <- as.integer(a[4]); x <- readRDS(file.path(PROC, "tme_expr_log2.rds"))[[k]]
if (s == "GDSC2") { te <- readRDS(file.path(TR, "GDSC2_Expr (RMA Normalized and Log Transformed).rds")); tp <- exp(readRDS(file.path(TR, "GDSC2_Res.rds")))
} else { te <- log2(readRDS(file.path(TR, "CTRP2_Expr (TPM, not log transformed).rds")) + 1); tp <- readRDS(file.path(TR, "CTRP2_Res.rds")) }
tp <- as.matrix(tp)[, sort(rep_len(seq_len(nch), ncol(tp))) == ch, drop = FALSE]
wd <- tempfile("op"); dir.create(wd); setwd(wd)
o <- calcPhenotype(trainingExprData = te, trainingPtype = tp, testExprData = x, batchCorrect = "eb", powerTransformPhenotype = TRUE,
              removeLowVaryingGenes = 0.2, minNumSamples = 10, printOutput = FALSE, removeLowVaringGenesFrom = "homogenizeData", selection = 1)
if (is.list(o) && !is.matrix(o)) o <- o$DrugPredictions
fwrite(data.table(sample = rownames(o), o), file.path(CD, sprintf("%s_%s_%d.tsv", k, s, ch)), sep = "\t")
