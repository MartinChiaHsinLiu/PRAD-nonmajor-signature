# 14. A separate research line sharing this `scripts/` directory: PTEN loss -> CAF-high stroma

**This entire file documents a different study and a different biomarker from `report_signature_training_validation_v12.html`.**
It is included — at the user's instruction to catalogue everything under `scripts/` — purely so that nothing in the directory is
undocumented, and so a reader of this `analysis/` folder does not mistake these scripts' numbers for v12's. If you are writing
the Methods section of the **5-gene non-major-risk signature** paper, you should **not** cite anything in this file; it belongs
to the separate CAF/PTEN-loss project (see the lab's own memory note: *"PRAD lead finding: CAF score — luminal lead failed
validation; locked 12-gene CAF score validated; PTEN loss <-> CAF-high"*).

## What this line of work is

A 12-gene cancer-associated-fibroblast (CAF) stromal signature (`st4_caf_score.R`, pre-specified literature genes: POSTN
COL11A1 CTHRC1 MMP11 FAP COMP SULF1 INHBA THBS2 COL10A1 ASPN COL1A1) is built from the project's own scRNA atlas, locked, and
validated as a prognostic score in its own right (`st6`-`st8`). Separately, PTEN loss is shown to associate with a CAF-high
stroma across multiple cohorts and data modalities (bulk DNA+RNA, single-cell, spatial), with a formal mediation analysis and a
mechanistic ligand/Notch follow-up (`gs1`-`gs12`), replicated spatially in Visium (`sp2`-`sp5c`) and with an independent IHC
cohort (`gs12`, Basurto/GSE288484). An earlier, abandoned "luminal lead" (a different candidate signature built from luminal
secretory/metabolic Hallmark gene sets, per lab memory *"luminal lead failed validation"*) is in `gn1`-`gn3` and the cohort/
composition-adjustment infrastructure in `bk2`-`bk4`/`bk6`.

## Scripts, grouped

**Cohort infrastructure specific to this line**: `bk2_ssgsea_cox.R`, `bk3_composition_cox.R` (ssGSEA/BayesPrism-adjusted Cox for
Hallmark pathways), `bk4_build_yuhs.R` (GSE297742/Yonsei cohort), `bk6_build_eururol.R` (EurUrol 2017/SMMU cohort).

**Abandoned luminal-secretory signature**: `gn1_scrna_gene_specificity.R`, `gn2_gene_cox_select.R`, `gn3_validate_yuhs.R`.

**BayesPrism tumour-composition deconvolution**: `dc1_bayesprism_validate.R`, `dc2_bayesprism_bulk.R`, `dc3_bayesprism_yuhs.R`.

**Stromal subtyping and the CAF score**: `st1_stroma_subcluster.R`, `st2_stroma_abundance.R`, `st3_stroma_signature_bulk.R`,
`st4_caf_score.R`, `st5_gse244267_caf.py`, `st6_caf_validation.R`, `st7_incremental_value.R`, `st8_stockholm_validation.R`.

**PTEN loss -> CAF genomics and mediation**: `gs1_build_genomic.R`, `gs2_genomic_caf.R`, `gs3_pten_caf_specificity.R`,
`gs4_pten_proxy_replication.R`, `gs5_pten_caf_interaction.R`, `gs6_pten_ligands.R`, `gs7_jag1_notch.R`, `gs8_stockholm_snp6.R`,
`gs9_stockholm_pten_caf.R`, `gs10_camcap_omni.R`, `gs11_pten_caf_mediation.R`, `gs11b_relaxin_ar_sensitivity.R`,
`gs12_basurto_pten_ihc.R`.

**Spatial (Visium) replication**: `sp2_pten_section_calls.R`, `sp3_rctd.R`, `sp4_pten_stroma_spatial.R`,
`sp5_pten_stroma_composition.R`, `sp5b_sensitivity.R`, `sp5c_ar_purity.R`. (`sp1`, the shared Visium preprocessing step, is
documented in file 11 because `ex6` — a v12 script — also depends on it.)

**Single-cell pathway attribution**: `sc6_pathway_attribution.R` (which Hallmark pathways in bulk BCR associations are carried
by which scRNA cell type; `sc1`-`sc5`, the shared processing pipeline, are documented in file 11).


---

## Source code

### `scripts/gs1_build_genomic.R`

*108 lines.*


```r
#!/usr/bin/env Rscript
# Per-sample tumour-intrinsic genomic features for cohorts with expression + DNA data: TCGA, MSKCC, CPCGENE.
# FGA: fraction of profiled genome in segments with |log2 ratio| > 0.2 (TCGA, MSKCC seg files) or in HMMcopy gain/loss calls (CPCGENE WGS).
# Gene CN: GISTIC thresholded calls (TCGA, MSKCC; deletion = <= -1, gain = >= 1); CPCGENE: HMMcopy segment overlapping the gene.
# Mutations: non-silent coding SNV/indel per driver gene; TCGA PanCanAtlas MAF, MSKCC MAF (sequenced subset), CPCGENE ICGC ssm (WGS).
# Purity: TCGA ABSOLUTE (PanCanAtlas mastercalls), CPCGENE WGS purity (cBioPortal via submitted donor ID); MSKCC none.
# DNA ERG: TCGA Subtype (1-ERG), MSKCC ERG fusion aCGH/GEX, CPCGENE ERG FISH / ETS; used only to check the expression call.
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(TxDb.Hsapiens.UCSC.hg19.knownGene); library(org.Hs.eg.db) })
R <- "/mnt/raid5/martinliu/PRAD/data/raw"; P <- "/mnt/raid5/martinliu/PRAD/data/proc"; dir.create(file.path(P, "genomic"), showWarnings = FALSE)
del_genes <- c("PTEN", "NKX3-1", "CHD1", "RB1", "TP53", "BRCA2", "CDKN1B", "MAP3K7")
gain_genes <- c("MYC")
mut_genes <- c("SPOP", "FOXA1", "TP53", "ATM", "KMT2C", "KMT2D", "CDK12", "PTEN", "BRCA2", "MED12")
nonsilent <- c("Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins",
               "Splice_Site", "Nonstop_Mutation", "Translation_Start_Site")
cbio <- function(f) fread(f, skip = "#", header = TRUE)[!grepl("^#", get(names(.SD)[1]))]
read_cbio <- function(f) { l <- readLines(f); fread(text = l[!grepl("^#", l)]) }
fga_seg <- function(seg) {
    setnames(seg, c("ID", "chrom", "start", "end", "nmark", "mean")); seg[, len := as.numeric(end - start)]
    seg[!chrom %in% c("X", "Y", "23", "24"), .(FGA = sum(len[abs(mean) > 0.2]) / sum(len)), by = ID]
}
gistic_calls <- function(f) {
    g <- fread(f); g <- g[Hugo_Symbol %in% c(del_genes, gain_genes)]; m <- as.matrix(g[, -(1:2)]); rownames(m) <- g$Hugo_Symbol
    d <- data.table(sample = colnames(m))
    for (x in del_genes) d[[paste0("del_", x)]] <- as.integer(m[x, ] <= -1)
    for (x in gain_genes) d[[paste0("gain_", x)]] <- as.integer(m[x, ] >= 1)
    d
}
maf_calls <- function(maf, samples) {
    maf <- maf[Variant_Classification %in% nonsilent]
    d <- data.table(sample = samples)
    for (x in mut_genes) d[[paste0("mut_", x)]] <- as.integer(samples %in% maf[Hugo_Symbol == x, Tumor_Sample_Barcode])
    d[, TMB_nonsilent := as.numeric(table(factor(maf$Tumor_Sample_Barcode, levels = samples)))]
    d
}

## ---- TCGA ----
tc <- file.path(R, "cbioportal/prad_tcga_pan_can_atlas_2018")
cn <- gistic_calls(file.path(tc, "data_cna.txt"))
fg <- fga_seg(fread(file.path(tc, "data_cna_hg19.seg")))
maf <- fread(file.path(tc, "data_mutations.txt"), select = c("Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode"))
seq_s <- readLines(file.path(tc, "case_lists/cases_sequenced.txt")); seq_s <- strsplit(sub("^case_list_ids: *", "", grep("^case_list_ids", seq_s, value = TRUE)), "\t")[[1]]
mu <- maf_calls(maf, seq_s)
abs <- fread(file.path(R, "tcga/pancanatlas/TCGA_mastercalls.abs_tables_JSedit.fixed.txt"))
abs <- abs[grepl("-01$", sample) | grepl("-01[A-Z]$", array), .(sample = substr(array, 1, 15), purity)]
sub_p <- read_cbio(file.path(R, "cbioportal/prad_tcga_pub/data_clinical_patient.txt"))
tcga <- Reduce(function(a, b) merge(a, b, by = "sample", all = TRUE), list(cn, fg[, .(sample = ID, FGA)], mu, abs[!duplicated(sample)]))
tcga <- tcga[grepl("-01$", sample)][, patient := substr(sample, 1, 12)]
tcga[sub_p, ERG_dna := as.integer(i.SUBTYPE == "1-ERG"), on = .(patient = PATIENT_ID)]
tcga[, `:=`(cohort = "TCGA", sample = patient, patient = NULL)]

## ---- MSKCC ----
mk <- file.path(R, "cbioportal/prad_mskcc")
cn <- gistic_calls(file.path(mk, "data_cna.txt"))
cn <- cn[, c(list(sample = sample), lapply(.SD, function(v) v)), .SDcols = -"sample"]
cn_ok <- fread(file.path(mk, "data_cna.txt"))[Hugo_Symbol == "PTEN"]; cn_ok <- names(cn_ok)[-(1:2)][!is.na(unlist(cn_ok[, -(1:2)]))]
cn <- cn[sample %in% cn_ok]
fg <- fga_seg(fread(file.path(mk, "data_cna_hg19.seg")))
maf <- fread(file.path(mk, "data_mutations.txt"), select = c("Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode"))
mu <- maf_calls(maf, unique(maf$Tumor_Sample_Barcode))
ms <- read_cbio(file.path(mk, "data_clinical_sample.txt"))
ms[, ERG_dna := fifelse(ERG_FUSION_ACGH %in% c("Positive", "Flat") | ERG_FUSION_GEX == "Positive", 1L,
                 fifelse(ERG_FUSION_ACGH == "Negative" | ERG_FUSION_GEX == "Negative", 0L, NA_integer_))]
mskcc <- Reduce(function(a, b) merge(a, b, by = "sample", all = TRUE), list(cn, fg[, .(sample = ID, FGA)], mu, ms[, .(sample = SAMPLE_ID, ERG_dna)]))
mskcc[, `:=`(cohort = "MSKCC", purity = NA_real_)]

## ---- CPCGENE (ICGC PRAD-CA) ----
ic <- file.path(R, "icgc/merged")
seg <- fread(cmd = paste("zcat", file.path(ic, "cnsm.PRAD-CA.tsv.gz")), select = c("icgc_donor_id", "mutation_type", "chromosome", "chromosome_start", "chromosome_end", "variation_calling_algorithm"))
seg <- seg[grepl("^HMMcopy", variation_calling_algorithm) & !chromosome %in% c("X", "Y")]
seg[, len := as.numeric(chromosome_end - chromosome_start + 1)]
fg <- seg[, .(FGA = sum(len[mutation_type %in% c("gain", "loss")]) / sum(len)), by = .(sample = icgc_donor_id)]
txg <- suppressMessages(genes(TxDb.Hsapiens.UCSC.hg19.knownGene))
txg$symbol <- mapIds(org.Hs.eg.db, txg$gene_id, "SYMBOL", "ENTREZID")
gq <- txg[txg$symbol %in% c(del_genes, gain_genes)]
gq <- GRanges(sub("^chr", "", as.character(seqnames(gq))), ranges(gq), symbol = gq$symbol)
sg <- GRanges(seg$chromosome, IRanges(seg$chromosome_start, seg$chromosome_end), type = seg$mutation_type, donor = seg$icgc_donor_id)
ov <- findOverlaps(gq, sg); ovd <- data.table(gene = gq$symbol[queryHits(ov)], donor = sg$donor[subjectHits(ov)], type = sg$type[subjectHits(ov)])
cn <- data.table(sample = unique(seg$icgc_donor_id))
for (x in del_genes) cn[[paste0("del_", x)]] <- as.integer(cn$sample %in% ovd[gene == x & type == "loss", donor])
for (x in gain_genes) cn[[paste0("gain_", x)]] <- as.integer(cn$sample %in% ovd[gene == x & type == "gain", donor])
ssm <- fread(cmd = paste("zcat", file.path(ic, "ssm_open.PRAD-CA.tsv.gz")), select = c("icgc_mutation_id", "icgc_donor_id", "consequence_type", "gene_affected"))
cds <- c("missense_variant", "frameshift_variant", "stop_gained", "splice_acceptor_variant", "splice_donor_variant", "inframe_deletion",
         "inframe_insertion", "disruptive_inframe_deletion", "disruptive_inframe_insertion", "start_lost", "stop_lost")
ssm <- unique(ssm[consequence_type %in% cds, .(icgc_mutation_id, icgc_donor_id, gene_affected)])
ens <- suppressMessages(mapIds(org.Hs.eg.db, unique(ssm$gene_affected), "SYMBOL", "ENSEMBL")); ssm[, Hugo_Symbol := ens[gene_affected]]
ssm_d <- unique(fread(cmd = paste("zcat", file.path(ic, "ssm_open.PRAD-CA.tsv.gz")), select = "icgc_donor_id")$icgc_donor_id)
mu <- data.table(sample = ssm_d)
for (x in mut_genes) mu[[paste0("mut_", x)]] <- as.integer(ssm_d %in% ssm[Hugo_Symbol == x, icgc_donor_id])
mu[, TMB_nonsilent := as.numeric(table(factor(unique(ssm[, .(icgc_mutation_id, icgc_donor_id)])$icgc_donor_id, levels = ssm_d)))]
don <- fread(cmd = paste("zcat", file.path(ic, "donor.PRAD-CA.tsv.gz")), select = c("icgc_donor_id", "submitted_donor_id"))
cs <- read_cbio(file.path(R, "cbioportal/prad_cpcg_2017/data_clinical_sample.txt"))[grepl("^CPCG", SAMPLE_ID)]
cs[, donor := sub("-.*", "", SAMPLE_ID)]
cs[, ERG_dna := fifelse(ETS == "Positive" | grepl("ERG", ETS), 1L, fifelse(ETS == "Negative", 0L, NA_integer_))]
cs <- merge(cs[, .(donor, purity = suppressWarnings(as.numeric(CELLULARITY)) / 100, ERG_dna)], don, by.x = "donor", by.y = "submitted_donor_id")
cpc <- Reduce(function(a, b) merge(a, b, by = "sample", all = TRUE), list(cn, fg, mu, cs[!duplicated(icgc_donor_id), .(sample = icgc_donor_id, purity, ERG_dna)]))
cpc[, cohort := "CPCGENE"]

out <- rbindlist(list(tcga, mskcc, cpc), fill = TRUE)
fwrite(out, file.path(P, "genomic/gs1_genomic_features.tsv"), sep = "\t")
for (co in unique(out$cohort)) {
    d <- out[cohort == co]; e <- readRDS(file.path(P, "bulk", paste0(co, ".rds")))
    d <- d[sample %in% colnames(e$expr)]
    message(sprintf("%s: with expression n=%d | FGA %d | CN %d | mut %d | purity %d | ERG_dna %d", co, nrow(d), sum(!is.na(d$FGA)),
        sum(!is.na(d$del_PTEN)), sum(!is.na(d$mut_SPOP)), sum(!is.na(d$purity)), sum(!is.na(d$ERG_dna))))
    fr <- d[, lapply(.SD, function(v) round(mean(v, na.rm = TRUE), 3)), .SDcols = patterns("^(del|gain|mut)_")]
    print(fr)
}
```

### `scripts/gs2_genomic_caf.R`

*97 lines.*


```r
#!/usr/bin/env Rscript
# Which tumour-intrinsic genomic features go with a CAF-high stroma? (locked 12-gene CAF score, st4/st6 definition)
# A. ERG status from expression (2-means on log ERG within cohort; checked against DNA ERG) in all 8 expression cohorts.
# B. Genomic features (gs1) vs CAF in TCGA, MSKCC, CPCGENE: lm(CAF ~ feature + grade-group category), beta in CAF SD units;
#    random-effects meta across cohorts; BH across features. Sensitivity in TCGA: + ABSOLUTE purity.
# C. Does CAF stay prognostic for BCR after adding FGA (genomic instability) and PTEN deletion to GG + pT?
suppressPackageStartupMessages({ library(data.table); library(survival); library(metafor) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc"; RES <- "/mnt/raid5/martinliu/PRAD/results"
caf <- c("POSTN", "COL11A1", "CTHRC1", "MMP11", "FAP", "COMP", "SULF1", "INHBA", "THBS2", "COL10A1", "ASPN", "COL1A1")
st4 <- fread(file.path(RES, "bulk/st4_caf_scores.tsv"))
gf <- fread(file.path(P, "genomic/gs1_genomic_features.tsv"))
gg_cat <- function(g) factor(fifelse(g >= 4, "GG4-5", fifelse(g == 3, "GG3", "GG1-2")))

## per-cohort CAF score and expression ERG
dat <- list()
for (co in c("TCGA", "MSKCC", "CPCGENE", "CamCaP", "PRADFR", "YUHS", "Belfast", "Moffitt")) {
    o <- readRDS(file.path(P, "bulk", paste0(co, ".rds"))); cl <- as.data.table(o$clin); ex <- o$expr[rowSums(is.na(o$expr)) == 0, ]
    if (co %in% st4$cohort) {
        s <- st4[cohort == co][match(cl$sample, sample), CAF]
    } else {
        if (co == "Moffitt") ex <- ex[rowMeans(ex > 1) >= 0.2, ]
        gz <- t(scale(t(ex))); gz <- gz[is.finite(rowSums(gz)), ]
        s <- as.vector(scale(colMeans(gz[intersect(caf, rownames(gz)), ])))
    }
    erg <- o$expr["ERG", cl$sample]
    km <- kmeans(erg, centers = quantile(erg, c(0.2, 0.9)))
    hi <- which.max(km$centers)
    d <- data.table(cohort = co, sample = cl$sample, CAF = s, ERG_log = erg, ERG_expr = as.integer(km$cluster == hi),
                    gg = if ("grade_group" %in% names(cl)) cl$grade_group else NA_real_)
    if ("bcr_time_m" %in% names(cl)) d[, `:=`(time = cl$bcr_time_m, event = cl$bcr_event, pT = if ("pT" %in% names(cl)) cl$pT else NA)]
    dat[[co]] <- d
}
dat <- rbindlist(dat, fill = TRUE)
dat <- merge(dat, gf[, -"cohort"], by = "sample", all.x = TRUE)
fwrite(dat, file.path(RES, "bulk/gs2_caf_genomic_merged.tsv"), sep = "\t")

cat("== expression ERG call vs DNA ERG ==\n")
print(dat[!is.na(ERG_dna), .(n = .N, agree = round(mean(ERG_expr == ERG_dna), 3), kappa_like_pos = round(mean(ERG_expr[ERG_dna == 1]), 3),
                             spec = round(1 - mean(ERG_expr[ERG_dna == 0]), 3)), by = cohort])
cat("ERG+ fraction by expression:\n"); print(dat[, .(n = .N, ERG_pos = round(mean(ERG_expr), 3)), by = cohort])

## association models
assoc <- function(d, x, extra = NULL) {
    d <- copy(d); d[, xx := get(x)]; d[, ggc := gg_cat(gg)]
    covs <- c(if (sum(!is.na(d$gg)) > 0.8 * nrow(d)) "ggc", extra)
    d <- d[complete.cases(d[, c("CAF", "xx", covs), with = FALSE])]
    if (nrow(d) < 30) return(NULL)
    if (all(d$xx %in% 0:1)) { if (sum(d$xx) < 5 || sum(1 - d$xx) < 5) return(NULL); n1 <- sum(d$xx) } else { d[, xx := as.vector(scale(xx))]; n1 <- NA }
    f <- as.formula(paste("CAF ~ xx", if (length(covs)) paste("+", paste(covs, collapse = " + "))))
    s <- summary(lm(f, data = d))$coefficients["xx", ]
    data.table(n = nrow(d), n_pos = n1, beta = s[1], se = s[2], p = s[4])
}
feats <- c("ERG_expr", "FGA", "TMB_nonsilent", grep("^(del|gain|mut)_", names(gf), value = TRUE))
dat[, TMB_nonsilent := log1p(TMB_nonsilent)]
res <- list()
for (co in unique(dat$cohort)) for (x in feats) for (m in c("adj_GG", "adj_GG_purity")) {
    if (m == "adj_GG_purity" && co != "TCGA") next
    if (co == "MSKCC" && grepl("^mut_|TMB", x)) next   # MSKCC: only 31 sequenced samples with expression
    r <- assoc(dat[cohort == co], x, if (m == "adj_GG_purity") "purity")
    if (!is.null(r)) res[[length(res) + 1]] <- cbind(data.table(cohort = co, feature = x, model = m), r)
}
res <- rbindlist(res)
fwrite(res, file.path(RES, "bulk/gs2_caf_genomic_assoc.tsv"), sep = "\t")
meta <- rbindlist(lapply(split(res[model == "adj_GG"], by = "feature"), function(d) {
    if (nrow(d) < 2) return(data.table(feature = d$feature, k = 1, cohorts = d$cohort, beta = d$beta, lo = d$beta - 1.96 * d$se, hi = d$beta + 1.96 * d$se, p = d$p, I2 = NA))
    m <- rma(yi = d$beta, sei = d$se, method = "REML")
    data.table(feature = d$feature[1], k = nrow(d), cohorts = paste(d$cohort, collapse = ","), beta = m$b[1], lo = m$ci.lb, hi = m$ci.ub, p = m$pval, I2 = m$I2)
}))
meta[, fdr := p.adjust(p, "BH")]
fwrite(meta, file.path(RES, "bulk/gs2_caf_genomic_meta.tsv"), sep = "\t")
options(width = 200)
cat("\n== CAF ~ feature + GG: meta across cohorts (beta = CAF SD difference; per SD for FGA/TMB) ==\n")
print(meta[order(p), .(feature, k, cohorts, beta = round(beta, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 2), fdr = signif(fdr, 2), I2 = round(I2))])
cat("\n== per cohort ==\n")
print(dcast(res[, .(cohort, feature, model, est = sprintf("%.2f (p=%.1e)", beta, p))], feature ~ cohort + model, value.var = "est"))

## C. prognostic independence from genomic instability
fit <- function(d, covs) {
    d <- d[complete.cases(d[, c("time", "event", "CAF", covs), with = FALSE]) & time > 0]
    f <- as.formula(paste("Surv(time, event) ~ CAF +", paste(covs, collapse = " + ")))
    s <- summary(coxph(f, data = d))$coefficients
    data.table(n = nrow(d), events = sum(d$event), term = rownames(s), HR = s[, 2], se = s[, 3], p = s[, 5])
}
cx <- list()
for (co in c("TCGA", "MSKCC", "CPCGENE")) {
    d <- dat[cohort == co & !is.na(FGA)]; d[, `:=`(ggc = gg_cat(gg), FGAz = as.vector(scale(FGA)), pTc = factor(pT))]
    base <- c("ggc", if (mean(!is.na(d$pT)) > 0.8) "pTc")
    for (m in list(list("clin", base), list("clin_FGA", c(base, "FGAz")), list("clin_FGA_PTEN", c(base, "FGAz", "del_PTEN"))))
        cx[[length(cx) + 1]] <- cbind(data.table(cohort = co, model = m[[1]]), fit(d, m[[2]]))
}
cx <- rbindlist(cx); fwrite(cx, file.path(RES, "bulk/gs2_caf_cox_genomic_adj.tsv"), sep = "\t")
cat("\n== BCR Cox: CAF / FGA / PTEN terms ==\n")
print(cx[term %in% c("CAF", "FGAz", "del_PTEN"), .(cohort, model, n, events, term, HR = round(HR, 2), p = signif(p, 2))])
cm <- rbindlist(lapply(split(cx[term == "CAF"], by = "model"), function(d) { m <- rma(yi = log(d$HR), sei = d$se, method = "REML")
    data.table(model = d$model[1], k = nrow(d), HR = exp(m$b[1]), lo = exp(m$ci.lb), hi = exp(m$ci.ub), p = m$pval) }))
cat("\n== CAF HR meta (TCGA, MSKCC, CPCGENE; samples with CNA) ==\n"); print(cm, digits = 3)
```

### `scripts/gs3_pten_caf_specificity.R`

*83 lines.*


```r
#!/usr/bin/env Rscript
# Follow-up of gs2 (PTEN loss ~ CAF-high): (1) independence from genomic instability and co-occurring deletions;
# (2) PTEN dose (GISTIC -2 vs -1; TCGA, MSKCC); (3) specificity: same PTEN model for other stromal / immune readouts
# (st3 scRNA stroma subtype signatures, Hallmark EMT, BayesPrism fractions where available).
# PTEN_loss = deletion or non-silent mutation. All models adjust for grade-group category; TCGA sensitivity + ABSOLUTE purity.
suppressPackageStartupMessages({ library(data.table); library(metafor); library(GSVA); library(msigdbr) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc"; RES <- "/mnt/raid5/martinliu/PRAD/results"; R <- "/mnt/raid5/martinliu/PRAD/data/raw"
dat <- fread(file.path(RES, "bulk/gs2_caf_genomic_merged.tsv"))[cohort %in% c("TCGA", "MSKCC", "CPCGENE") & !is.na(del_PTEN)]
dat[, `:=`(ggc = factor(fifelse(gg >= 4, "GG4-5", fifelse(gg == 3, "GG3", "GG1-2"))), FGAz = as.vector(scale(FGA))), by = cohort]
dat[, PTEN_loss := as.integer(del_PTEN == 1 | (!is.na(mut_PTEN) & mut_PTEN == 1))]
sig <- fread(file.path(RES, "sc/stroma/st3_signatures.tsv"))
emt <- msigdbr(species = "Homo sapiens", collection = "H"); emt <- emt$gene_symbol[emt$gs_name == "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]
fr <- rbind(fread(file.path(RES, "deconv/dc2_fractions_TCGA.tsv")), fread(file.path(RES, "deconv/dc2_fractions_CPCGENE.tsv")))

## other readouts per cohort (same z-mean scoring as CAF)
ro <- list()
for (co in c("TCGA", "MSKCC", "CPCGENE")) {
    o <- readRDS(file.path(P, "bulk", paste0(co, ".rds"))); s <- intersect(dat[cohort == co, sample], colnames(o$expr))
    ex <- o$expr[rowSums(is.na(o$expr)) == 0, s]; gz <- t(scale(t(ex))); gz <- gz[is.finite(rowSums(gz)), ]
    d <- data.table(sample = s)
    for (i in seq_len(nrow(sig))) d[[paste0("sig_", sig$subtype[i])]] <- as.vector(scale(colMeans(gz[intersect(strsplit(sig$genes[i], ",")[[1]], rownames(gz)), , drop = FALSE])))
    d[, sig_EMT := as.vector(scale(gsva(ssgseaParam(ex, list(EMT = intersect(emt, rownames(ex))), normalize = TRUE), verbose = FALSE)[1, ]))]
    if (co != "MSKCC") {
        f <- fr[match(s, sample)]
        for (ct in c("Fibroblast", "SMC_Pericyte", "Endothelial", "T", "Myeloid", "B", "Plasma", "Mast"))
            d[[paste0("frac_", ct)]] <- as.vector(scale(qnorm((rank(f[[ct]]) - 0.5) / length(s))))
    }
    ro[[co]] <- d
}
dat <- merge(dat, rbindlist(ro, fill = TRUE), by = "sample")

lmx <- function(d, y, x, covs) {
    d <- d[complete.cases(d[, c(y, x, covs), with = FALSE])]
    s <- summary(lm(as.formula(paste(y, "~", paste(c(x, covs), collapse = " + "))), data = d))$coefficients
    data.table(n = nrow(d), term = rownames(s)[-1], beta = s[-1, 1], se = s[-1, 2], p = s[-1, 4])
}
pool <- function(d) rbindlist(lapply(split(d, by = c("model", "term")), function(z) {
    if (nrow(z) < 2) return(z[, .(model, term, k = 1L, beta, lo = beta - 1.96 * se, hi = beta + 1.96 * se, p, I2 = NA_real_)])
    m <- rma(yi = z$beta, sei = z$se, method = "REML")
    data.table(model = z$model[1], term = z$term[1], k = nrow(z), beta = m$b[1], lo = m$ci.lb, hi = m$ci.ub, p = m$pval, I2 = m$I2) }))
options(width = 200)

## (1) independence
mods <- list(PTEN_only = c("PTEN_loss", "ggc"), PTEN_FGA = c("PTEN_loss", "FGAz", "ggc"),
             PTEN_FGA_dels = c("PTEN_loss", "FGAz", "del_RB1", "del_TP53", "del_BRCA2", "del_CDKN1B", "ggc"))
r1 <- rbindlist(lapply(c("TCGA", "MSKCC", "CPCGENE"), function(co) rbindlist(lapply(names(mods), function(m)
    cbind(data.table(cohort = co, model = m), lmx(dat[cohort == co], "CAF", mods[[m]][1], mods[[m]][-1]))))))
r1t <- lmx(dat[cohort == "TCGA"], "CAF", "PTEN_loss", c("FGAz", "ggc", "purity"))
cat("== (1) CAF ~ PTEN_loss (+ FGA, + other deletions), GG adjusted ==\n")
print(r1[!grepl("^ggc", term), .(cohort, model, n, term, beta = round(beta, 2), p = signif(p, 2))])
print(pool(r1[!grepl("^ggc", term)])[order(model, p)], digits = 3)
cat("TCGA + purity:\n"); print(r1t[!grepl("^ggc", term)], digits = 3)

## (2) dose: GISTIC level (TCGA, MSKCC)
gl <- rbind(
    { g <- fread(file.path(R, "cbioportal/prad_tcga_pan_can_atlas_2018/data_cna.txt"))[Hugo_Symbol == "PTEN"]
      data.table(sample = substr(names(g)[-(1:2)], 1, 12), lvl = unlist(g[, -(1:2)])) },
    { g <- fread(file.path(R, "cbioportal/prad_mskcc/data_cna.txt"))[Hugo_Symbol == "PTEN"]
      data.table(sample = names(g)[-(1:2)], lvl = unlist(g[, -(1:2)])) })
dat[gl, PTEN_lvl := i.lvl, on = "sample"]
dat[, PTEN_dose := factor(fifelse(PTEN_lvl <= -2, "homdel", fifelse(PTEN_lvl == -1, "hemdel", "intact")), levels = c("intact", "hemdel", "homdel"))]
cat("\n== (2) PTEN dose (GISTIC), CAF mean by level, and lm vs intact ==\n")
print(dat[!is.na(PTEN_dose), .(n = .N, CAF_mean = round(mean(CAF), 2)), by = .(cohort, PTEN_dose)][order(cohort, PTEN_dose)])
r2 <- rbindlist(lapply(c("TCGA", "MSKCC"), function(co) cbind(data.table(cohort = co, model = "dose"), lmx(dat[cohort == co], "CAF", "PTEN_dose", "ggc"))))
print(r2[grepl("PTEN", term), .(cohort, term, n, beta = round(beta, 2), p = signif(p, 2))])

## (3) specificity across readouts
ys <- c("CAF", grep("^(sig|frac)_", names(dat), value = TRUE))
r3 <- rbindlist(lapply(c("TCGA", "MSKCC", "CPCGENE"), function(co) rbindlist(lapply(ys, function(y) {
    if (all(is.na(dat[cohort == co][[y]]))) return(NULL)
    cbind(data.table(cohort = co, model = y), lmx(dat[cohort == co], y, "PTEN_loss", c("FGAz", "ggc"))[term == "PTEN_loss"]) }))))
sp <- pool(r3)[, .(readout = model, k, beta = round(beta, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2), I2 = round(I2))]
cat("\n== (3) PTEN_loss effect (adj FGA + GG) on each stromal / immune readout, meta ==\n"); print(sp[order(-beta)])
r3c <- rbindlist(lapply(c("TCGA", "MSKCC", "CPCGENE"), function(co) rbindlist(lapply(setdiff(ys, "CAF"), function(y) {
    if (all(is.na(dat[cohort == co][[y]]))) return(NULL)
    cbind(data.table(cohort = co, model = y), lmx(dat[cohort == co], "CAF", "PTEN_loss", c(y, "FGAz", "ggc"))[term == "PTEN_loss"]) }))))
sc <- pool(r3c)[, .(adjusted_for = model, k, beta = round(beta, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2))]
cat("\n== CAF ~ PTEN_loss additionally adjusted for each other readout (is the CAF link explained by bulk stroma amount?) ==\n"); print(sc[order(beta)])

fwrite(rbindlist(list(r1, r2, r3, r3c), fill = TRUE), file.path(RES, "bulk/gs3_pten_caf_models.tsv"), sep = "\t")
fwrite(sp, file.path(RES, "bulk/gs3_pten_readout_meta.tsv"), sep = "\t")
fwrite(dat, file.path(RES, "bulk/gs3_pten_caf_merged.tsv"), sep = "\t")
```

### `scripts/gs4_pten_proxy_replication.R`

*76 lines.*


```r
#!/usr/bin/env Rscript
# Replicate PTEN loss ~ CAF-high outside TCGA/CPCGENE using an expression proxy of 10q23 copy loss.
# Proxy genes: within 3 Mb of PTEN (hg19), expression Spearman rho with PTEN GISTIC level >= 0.3 in TCGA (selection in TCGA only).
# PTEN_proxy = -(mean within-cohort z of proxy genes), scaled; higher = more loss-like.
# Accuracy (AUC for DNA PTEN loss) in CPCGENE, MSKCC, EurUrol 2017 (SMMU, 65 RP; built here from cBioPortal).
# Stromal PTEN dilutes the proxy in CAF-rich samples, so association estimates are biased toward 0.
# Tests: lm(CAF ~ PTEN_proxy + GG category) per cohort; random-effects meta over cohorts not used for discovery.
suppressPackageStartupMessages({ library(data.table); library(metafor); library(GenomicRanges); library(TxDb.Hsapiens.UCSC.hg19.knownGene); library(org.Hs.eg.db) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc"; RES <- "/mnt/raid5/martinliu/PRAD/results"; R <- "/mnt/raid5/martinliu/PRAD/data/raw"
caf <- c("POSTN", "COL11A1", "CTHRC1", "MMP11", "FAP", "COMP", "SULF1", "INHBA", "THBS2", "COL10A1", "ASPN", "COL1A1")
m <- fread(file.path(RES, "bulk/gs3_pten_caf_merged.tsv"))
all <- fread(file.path(RES, "bulk/gs2_caf_genomic_merged.tsv"))
gg_cat <- function(g) factor(fifelse(g >= 4, "GG4-5", fifelse(g == 3, "GG3", "GG1-2")))

## EurUrol 2017 cohort
eu <- file.path(R, "cbioportal/prad_eururol_2017")
fp <- fread(file.path(eu, "data_mrna_seq_fpkm.txt")); fp <- fp[!duplicated(Hugo_Symbol) & Hugo_Symbol != ""]
eex <- log2(as.matrix(fp[, -(1:2)]) + 1); rownames(eex) <- fp$Hugo_Symbol; eex <- eex[rowMeans(eex > 1) >= 0.2, ]
l <- readLines(file.path(eu, "data_clinical_patient.txt")); ecl <- fread(text = l[!grepl("^#", l)])
ecl[, gs := sapply(strsplit(GLEASON_SCORE, "\\+"), function(z) sum(as.numeric(z)))]
ecl[, pp := as.numeric(sub("\\+.*", "", GLEASON_SCORE))]
ecl[, gg := fifelse(gs <= 6, 1, fifelse(gs == 7 & pp == 3, 2, fifelse(gs == 7, 3, fifelse(gs == 8, 4, 5))))]
ecn <- fread(file.path(eu, "data_cna.txt"))[Hugo_Symbol == "PTEN"]; ecn <- data.table(sample = names(ecn)[-(1:2)], lvl = unlist(ecn[, -(1:2)]))
emu <- fread(file.path(eu, "data_mutations.txt"), select = c("Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode"))
emu <- emu[Hugo_Symbol == "PTEN" & !Variant_Classification %in% c("Silent", "Intron", "3'UTR", "5'UTR", "3'Flank", "5'Flank", "RNA")]
eu_d <- data.table(sample = colnames(eex), cohort = "EurUrol", gg = ecl[match(sub("T$", "", colnames(eex)), PATIENT_ID), gg])
eu_d[ecn, PTEN_lvl := i.lvl, on = "sample"]
eu_d[, PTEN_loss := as.integer(PTEN_lvl <= -1 | sample %in% emu$Tumor_Sample_Barcode)]
gz <- t(scale(t(eex))); eu_d[, CAF := as.vector(scale(colMeans(gz[intersect(caf, rownames(gz)), ])))]
message("EurUrol: n=", nrow(eu_d), ", CAF genes ", sum(caf %in% rownames(gz)), ", PTEN loss ", sum(eu_d$PTEN_loss, na.rm = TRUE))

## proxy gene selection in TCGA
txg <- suppressMessages(genes(TxDb.Hsapiens.UCSC.hg19.knownGene)); txg$symbol <- suppressMessages(mapIds(org.Hs.eg.db, txg$gene_id, "SYMBOL", "ENTREZID"))
pt <- txg[which(txg$symbol == "PTEN")]
near <- unique(txg$symbol[overlapsAny(txg, resize(pt, width(pt) + 6e6, fix = "center"))]); near <- near[!is.na(near)]
tc <- readRDS(file.path(P, "bulk/TCGA.rds"))$expr; tm <- m[cohort == "TCGA" & !is.na(PTEN_lvl)]
cand <- intersect(near, rownames(tc)); cand <- cand[which(apply(tc[cand, tm$sample], 1, sd) > 0)]
rho <- sapply(cand, function(g) cor(tc[g, tm$sample], tm$PTEN_lvl, method = "spearman"))
proxy <- names(rho)[rho >= 0.3]
cat("proxy genes (rho with PTEN CN in TCGA):\n"); print(round(sort(rho[proxy], decreasing = TRUE), 2))

## score every cohort
score <- function(ex, s) { g <- intersect(proxy, rownames(ex)); z <- t(scale(t(ex[g, s, drop = FALSE]))); list(v = -as.vector(scale(colMeans(z, na.rm = TRUE))), n = length(g)) }
out <- list()
for (co in c("TCGA", "CPCGENE", "MSKCC", "CamCaP", "PRADFR", "YUHS", "Belfast", "Moffitt")) {
    o <- readRDS(file.path(P, "bulk", paste0(co, ".rds"))); d <- all[cohort == co, .(cohort, sample, CAF, gg)]
    sc <- score(o$expr, d$sample); d[, PTEN_proxy := sc$v]; message(co, ": proxy genes ", sc$n)
    d[m, PTEN_loss := i.PTEN_loss, on = "sample"]; out[[co]] <- d
}
sc <- score(eex, eu_d$sample); eu_d[, PTEN_proxy := sc$v]; message("EurUrol: proxy genes ", sc$n)
out <- rbindlist(c(out, list(eu_d[, .(cohort, sample, CAF, gg, PTEN_proxy, PTEN_loss)])))
fwrite(out, file.path(RES, "bulk/gs4_pten_proxy_scores.tsv"), sep = "\t")

auc <- function(x, y) { ok <- !is.na(x) & !is.na(y); x <- x[ok]; y <- y[ok]; r <- rank(x); (sum(r[y == 1]) - sum(y == 1) * (sum(y == 1) + 1) / 2) / (sum(y == 1) * sum(y == 0)) }
cat("\n== proxy AUC for DNA PTEN loss ==\n"); print(out[!is.na(PTEN_loss), .(n = .N, loss = sum(PTEN_loss), AUC = round(auc(PTEN_proxy, PTEN_loss), 3)), by = cohort])

## association with CAF
lmx <- function(d, xs) {
    d <- copy(d)[, ggc := gg_cat(gg)]; covs <- c(xs, if (mean(!is.na(d$gg)) > 0.8) "ggc")
    d <- d[complete.cases(d[, c("CAF", covs), with = FALSE])]
    s <- summary(lm(as.formula(paste("CAF ~", paste(covs, collapse = " + "))), data = d))$coefficients
    data.table(n = nrow(d), term = xs, beta = s[xs, 1], se = s[xs, 2], p = s[xs, 4])
}
r <- rbindlist(lapply(split(out, by = "cohort"), function(d) cbind(data.table(cohort = d$cohort[1], model = "proxy"), lmx(d, "PTEN_proxy"))))
r2 <- rbindlist(lapply(c("TCGA", "CPCGENE", "MSKCC", "EurUrol"), function(co) cbind(data.table(cohort = co, model = "proxy+DNA"), lmx(out[cohort == co & !is.na(PTEN_loss)], c("PTEN_proxy", "PTEN_loss")))))
r3 <- rbindlist(lapply(c("TCGA", "CPCGENE"), function(co) cbind(data.table(cohort = co, model = "proxy_in_PTEN_intact"), lmx(out[cohort == co & PTEN_loss == 0], "PTEN_proxy"))))
r4 <- rbindlist(lapply(c("EurUrol"), function(co) cbind(data.table(cohort = co, model = "DNA"), lmx(out[cohort == co & !is.na(PTEN_loss)], "PTEN_loss"))))
res <- rbind(r, r2, r3, r4); fwrite(res, file.path(RES, "bulk/gs4_pten_proxy_caf.tsv"), sep = "\t")
options(width = 200)
cat("\n== CAF ~ PTEN proxy (per SD) + GG ==\n"); print(res[, .(cohort, model, n, term, beta = round(beta, 3), se = round(se, 3), p = signif(p, 2))])
val <- r[!cohort %in% c("TCGA", "CPCGENE")]
mm <- rma(yi = val$beta, sei = val$se, method = "REML")
cat(sprintf("\nmeta, independent cohorts (%s): beta %.3f (%.3f to %.3f), p %.2g, I2 %.0f%%\n", paste(val$cohort, collapse = ","), mm$b[1], mm$ci.lb, mm$ci.ub, mm$pval, mm$I2))
md <- rma(yi = r[cohort %in% c("TCGA", "CPCGENE"), beta], sei = r[cohort %in% c("TCGA", "CPCGENE"), se], method = "REML")
cat(sprintf("meta, discovery cohorts (TCGA, CPCGENE): beta %.3f, p %.2g\n", md$b[1], md$pval))
```

### `scripts/gs5_pten_caf_interaction.R`

*40 lines.*


```r
#!/usr/bin/env Rscript
# Clinical interplay of PTEN loss and CAF for BCR (cohorts with DNA PTEN status and BCR: TCGA, MSKCC, CPCGENE).
# (a) CAF HR within PTEN-intact and PTEN-loss strata, and CAF x PTEN_loss interaction; adjusted for GG category (+ pT where >80% known).
# (b) Mediation: how much of the PTEN_loss logHR is removed by adding CAF (difference method), 1000 bootstrap CI per cohort;
#     pooled by random-effects meta of the per-cohort change in logHR.
suppressPackageStartupMessages({ library(data.table); library(survival); library(metafor) })
RES <- "/mnt/raid5/martinliu/PRAD/results"; set.seed(1)
m <- fread(file.path(RES, "bulk/gs3_pten_caf_merged.tsv"))
g2 <- fread(file.path(RES, "bulk/gs2_caf_genomic_merged.tsv"))[, .(sample, time, event, pT)]
d0 <- merge(m[, .(cohort, sample, CAF, ggc, PTEN_loss, FGAz)], g2, by = "sample")
cx <- function(d, f, term) { s <- tryCatch(summary(coxph(f, data = d))$coefficients, error = function(e) NULL); if (is.null(s) || !term %in% rownames(s)) return(c(NA, NA, NA)); s[term, c(1, 3, 5)] }
res <- list(); med <- list()
for (co in c("TCGA", "MSKCC", "CPCGENE")) {
    d <- d0[cohort == co & !is.na(time) & time > 0 & !is.na(event) & !is.na(PTEN_loss) & !is.na(ggc)]
    cv <- c("ggc", if (mean(!is.na(d$pT)) > 0.8) "factor(pT)"); d <- d[complete.cases(d[, c("CAF", if ("factor(pT)" %in% cv) "pT"), with = FALSE])]
    fm <- function(...) as.formula(paste("Surv(time, event) ~", paste(c(...), collapse = " + ")))
    for (st in 0:1) { z <- d[PTEN_loss == st]; r <- cx(z, fm("CAF", cv), "CAF")
        res[[length(res) + 1]] <- data.table(cohort = co, model = paste0("CAF_in_PTEN", c("intact", "loss")[st + 1]), n = nrow(z), events = sum(z$event), logHR = r[1], se = r[2], p = r[3]) }
    r <- cx(d, fm("CAF * PTEN_loss", cv), "CAF:PTEN_loss")
    res[[length(res) + 1]] <- data.table(cohort = co, model = "interaction", n = nrow(d), events = sum(d$event), logHR = r[1], se = r[2], p = r[3])
    for (mm in list(c("PTEN_only", "PTEN_loss"), c("PTEN_plus_CAF", "PTEN_loss + CAF"))) { r <- cx(d, fm(mm[2], cv), "PTEN_loss")
        res[[length(res) + 1]] <- data.table(cohort = co, model = mm[1], n = nrow(d), events = sum(d$event), logHR = r[1], se = r[2], p = r[3]) }
    dif <- function(z) cx(z, fm("PTEN_loss", cv), "PTEN_loss")[1] - cx(z, fm("PTEN_loss + CAF", cv), "PTEN_loss")[1]
    b <- replicate(1000, dif(d[sample(.N, replace = TRUE)]))
    a <- cx(d, fm("PTEN_loss", cv), "PTEN_loss")[1]
    med[[co]] <- data.table(cohort = co, n = nrow(d), events = sum(d$event), logHR_PTEN = a, delta = dif(d), delta_se = sd(b, na.rm = TRUE),
        delta_lo = quantile(b, 0.025, na.rm = TRUE), delta_hi = quantile(b, 0.975, na.rm = TRUE), prop_mediated = dif(d) / a)
}
res <- rbindlist(res)[, HR := exp(logHR)]; med <- rbindlist(med)
fwrite(res, file.path(RES, "bulk/gs5_pten_caf_interaction.tsv"), sep = "\t"); fwrite(med, file.path(RES, "bulk/gs5_pten_caf_mediation.tsv"), sep = "\t")
options(width = 200)
print(res[, .(cohort, model, n, events, HR = round(HR, 2), lo = round(exp(logHR - 1.96 * se), 2), hi = round(exp(logHR + 1.96 * se), 2), p = signif(p, 2))])
pm <- rbindlist(lapply(split(res[is.finite(se)], by = "model"), function(z) { k <- rma(yi = z$logHR, sei = z$se, method = "REML")
    data.table(model = z$model[1], k = nrow(z), HR = exp(k$b[1]), lo = exp(k$ci.lb), hi = exp(k$ci.ub), p = k$pval, I2 = k$I2) }))
cat("\n== pooled ==\n"); print(pm, digits = 3)
cat("\n== mediation (difference in PTEN logHR after adding CAF) ==\n"); print(med, digits = 3)
k <- rma(yi = med$delta, sei = med$delta_se, method = "REML")
pp <- res[model == "PTEN_only"]; kp <- rma(yi = pp$logHR, sei = pp$se, method = "REML")
cat(sprintf("pooled delta logHR %.3f (%.3f to %.3f), p %.2g; pooled PTEN logHR %.3f -> proportion %.0f%%\n", k$b[1], k$ci.lb, k$ci.ub, k$pval, kp$b[1], 100 * k$b[1] / kp$b[1]))
```

### `scripts/gs6_pten_ligands.R`

*83 lines.*


```r
#!/usr/bin/env Rscript
# Mechanism screen: which tumour-epithelium ligands rise with PTEN loss and track the CAF program, and where are their receptors?
# Candidate ligands: OmniPath transmitter ligands (consensus_score >= 3) with a curated ligand-receptor edge, expressed in
#   scRNA epithelium (max of Malignant_luminal / Luminal pseudo-bulk CPM >= 10) and epithelium-dominant (log2 ratio >= 1 vs every non-epithelial type).
# Bulk (TCGA, CPCGENE, MSKCC, EurUrol; DNA PTEN status): lm(ligand z ~ PTEN_loss + GG category + EPI), EPI = epithelial-content score
#   (EPCAM, KRT8, KRT18, CDH1, CLDN4, KRT19) to absorb tumour-content differences; random-effects meta, BH over candidates.
# Hits (FDR < 0.1): CAF ~ ligand + PTEN_loss + GG + EPI, and attenuation of the PTEN_loss coefficient when the ligand is added.
# Receptors of hit ligands: pseudo-bulk CPM in scRNA cell types (gn1) and in mesenchymal subtypes (st1_mes).
suppressPackageStartupMessages({ library(data.table); library(metafor); library(Seurat); library(Matrix) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc"; RES <- "/mnt/raid5/martinliu/PRAD/results"; L <- "/mnt/raid5/martinliu/PRAD/data/raw/lr_db"
epi <- c("EPCAM", "KRT8", "KRT18", "CDH1", "CLDN4", "KRT19")
gg_cat <- function(g) factor(fifelse(g >= 4, "GG4-5", fifelse(g == 3, "GG3", "GG1-2")))

## ligand-receptor resource
lig <- fread(file.path(L, "intercell_lig.tsv"))[consensus_score >= 3, unique(genesymbol)]
rec <- fread(file.path(L, "intercell_rec.tsv"))[consensus_score >= 3, unique(genesymbol)]
int <- fread(file.path(L, "omnipath_ligrec.tsv"))
int <- int[, .(src = unlist(strsplit(sub("^COMPLEX:", "", source_genesymbol), "_"))), by = .(target_genesymbol, sources)][
    , .(tgt = unlist(strsplit(sub("^COMPLEX:", "", target_genesymbol), "_"))), by = .(src, sources)]
lr <- unique(int[src %in% lig & tgt %in% rec, .(ligand = src, receptor = tgt)])
cat(sprintf("LR pairs: %d (%d ligands, %d receptors)\n", nrow(lr), uniqueN(lr$ligand), uniqueN(lr$receptor)))

## scRNA epithelium-dominant ligands
cpm <- fread(file.path(RES, "sc/gn1_mean_cpm_by_celltype.tsv.gz"))
nonepi <- setdiff(names(cpm), c("gene", "Basal", "Club", "Luminal", "Malignant_luminal"))
cpm[, epi_max := pmax(Malignant_luminal, Luminal)][, nonepi_max := do.call(pmax, .SD), .SDcols = nonepi]
cand <- cpm[gene %in% lr$ligand & epi_max >= 10 & log2((epi_max + 1) / (nonepi_max + 1)) >= 1, gene]
cat(sprintf("epithelium-dominant candidate ligands: %d\n", length(cand)))

## bulk data
pt <- fread(file.path(RES, "bulk/gs3_pten_caf_merged.tsv"))[, .(sample, cohort, PTEN_loss, CAF, gg)]
eu <- readRDS(file.path(P, "bulk/EurUrol.rds"))
caf <- c("POSTN", "COL11A1", "CTHRC1", "MMP11", "FAP", "COMP", "SULF1", "INHBA", "THBS2", "COL10A1", "ASPN", "COL1A1")
ezz <- t(scale(t(eu$expr))); pt <- rbind(pt, eu$clin[, .(sample, cohort, PTEN_loss, CAF = as.vector(scale(colMeans(ezz[intersect(caf, rownames(ezz)), ]))), gg = grade_group)])
Z <- list()
for (co in c("TCGA", "CPCGENE", "MSKCC", "EurUrol")) {
    ex <- readRDS(file.path(P, "bulk", paste0(co, ".rds")))$expr; d <- pt[cohort == co & !is.na(PTEN_loss) & sample %in% colnames(ex)]
    z <- t(scale(t(ex[, d$sample]))); z <- z[is.finite(rowSums(z)), ]
    d[, EPI := as.vector(scale(colMeans(z[intersect(epi, rownames(z)), ])))][, ggc := gg_cat(gg)]
    Z[[co]] <- list(d = d, z = z)
}
fitg <- function(co, g) { d <- Z[[co]]$d; if (!g %in% rownames(Z[[co]]$z)) return(NULL); d[, y := Z[[co]]$z[g, ]]
    s <- summary(lm(y ~ PTEN_loss + ggc + EPI, data = d))$coefficients["PTEN_loss", ]; data.table(cohort = co, gene = g, beta = s[1], se = s[2], p = s[4]) }
pool <- function(r) rbindlist(lapply(split(r, by = "gene"), function(x) { if (nrow(x) < 2) return(x[, .(gene, k = 1L, beta, se, p, I2 = NA_real_)])
    m <- rma(yi = x$beta, sei = x$se, method = "REML"); data.table(gene = x$gene[1], k = nrow(x), beta = m$b[1], se = m$se, p = m$pval, I2 = m$I2) }))
r <- rbindlist(lapply(names(Z), function(co) rbindlist(lapply(cand, function(g) fitg(co, g)))))
mt <- pool(r)[k >= 3][, fdr := p.adjust(p, "BH")]
mt <- merge(mt, cpm[, .(gene, cpm_mal = round(Malignant_luminal), cpm_lum = round(Luminal), nonepi_max = round(nonepi_max))], by = "gene")
fwrite(r, file.path(RES, "bulk/gs6_ligand_pten_per_cohort.tsv"), sep = "\t"); fwrite(mt, file.path(RES, "bulk/gs6_ligand_pten_meta.tsv"), sep = "\t")
options(width = 220)
cat("\n== epithelial ligands vs PTEN_loss (adj GG + EPI), meta over 4 cohorts; top 30 ==\n")
print(mt[order(p)][1:30, .(gene, k, beta = round(beta, 2), p = signif(p, 2), fdr = signif(fdr, 2), I2 = round(I2), cpm_mal, cpm_lum, nonepi_max)])

## benchmark: well-known stroma-activating ligands regardless of epithelial specificity
known <- c("TGFB1", "TGFB2", "TGFB3", "PDGFA", "PDGFB", "PDGFC", "PDGFD", "JAG1", "SPP1", "CXCL8", "IL6", "FGF2", "SHH", "IHH", "WNT5A", "GDF15", "CCN2", "LIF", "IL1A", "IL1B", "TNF", "VEGFA", "THBS1", "LGALS1", "MIF", "AREG", "NRG1", "HBEGF", "BMP2", "INHBA")
rk <- pool(rbindlist(lapply(names(Z), function(co) rbindlist(lapply(known, function(g) fitg(co, g))))))
rk <- merge(rk, cpm[, .(gene, cpm_mal = round(Malignant_luminal), cpm_lum = round(Luminal), top_non = nonepi[apply(.SD, 1, which.max)], nonepi_max = round(nonepi_max)), .SDcols = nonepi], by = "gene", all.x = TRUE)
cat("\n== known stroma-activating ligands vs PTEN_loss ==\n"); print(rk[order(p), .(gene, k, beta = round(beta, 2), p = signif(p, 2), cpm_mal, cpm_lum, top_non, nonepi_max)])
fwrite(rk, file.path(RES, "bulk/gs6_known_ligand_pten_meta.tsv"), sep = "\t")

## hits: link to CAF, attenuation of PTEN effect
hits <- mt[fdr < 0.1 & beta > 0, gene]
cat(sprintf("\nhits (FDR < 0.1, up with PTEN loss): %s\n", paste(hits, collapse = ", ")))
lk <- rbindlist(lapply(hits, function(g) rbindlist(lapply(names(Z), function(co) { d <- copy(Z[[co]]$d); if (!g %in% rownames(Z[[co]]$z)) return(NULL); d[, y := Z[[co]]$z[g, ]]
    a <- summary(lm(CAF ~ PTEN_loss + ggc + EPI, d))$coefficients; b <- summary(lm(CAF ~ y + PTEN_loss + ggc + EPI, d))$coefficients
    data.table(gene = g, cohort = co, lig_beta = b["y", 1], lig_se = b["y", 2], pten0 = a["PTEN_loss", 1], pten1 = b["PTEN_loss", 1]) }))))
if (nrow(lk)) {
    ls <- rbindlist(lapply(split(lk, by = "gene"), function(x) { m <- rma(yi = x$lig_beta, sei = x$lig_se, method = "REML")
        data.table(gene = x$gene[1], k = nrow(x), lig_to_CAF = m$b[1], p = m$pval, pten_beta_before = mean(x$pten0), pten_beta_after = mean(x$pten1)) }))
    ls[, attenuation := 1 - pten_beta_after / pten_beta_before]
    cat("\n== hit ligand -> CAF (adj PTEN_loss + GG + EPI), and PTEN_loss coefficient before/after adding the ligand ==\n"); print(ls[order(p)], digits = 3)
    fwrite(ls, file.path(RES, "bulk/gs6_ligand_caf_link.tsv"), sep = "\t")
    ## receptors in scRNA
    mes <- readRDS(file.path(P, "sc/st1_mes.rds")); mes <- subset(mes, subset = subtype %in% setdiff(unique(mes$subtype), c("lowQ", "doublet_T", "Schwann")))
    rr <- unique(lr[ligand %in% c(hits, known) , receptor]); rr <- intersect(rr, rownames(mes))
    cnt <- GetAssayData(mes, assay = "RNA", layer = "counts"); grp <- mes$subtype
    pb <- sapply(split(seq_along(grp), grp), function(i) { s <- rowSums(cnt[, i, drop = FALSE]); s[rr] / sum(s) * 1e6 })
    rx <- lr[ligand %in% hits & receptor %in% rr]
    out <- cbind(rx, round(pb[rx$receptor, , drop = FALSE]), round(as.matrix(cpm[match(rx$receptor, gene), .(Fibroblast, SMC_Pericyte, Endothelial, Myeloid, T, Malignant_luminal)])))
    cat("\n== receptors of hit ligands: CPM in mesenchymal subtypes and major cell types ==\n"); print(out)
    fwrite(out, file.path(RES, "bulk/gs6_hit_receptors_sc.tsv"), sep = "\t")
}
```

### `scripts/gs7_jag1_notch.R`

*66 lines.*


```r
#!/usr/bin/env Rscript
# Focused follow-up of gs6: PTEN loss -> JAG1 (Notch ligand) -> CAF? (prior: Jagged1 drives reactive stroma in Pten-null mice, doi:10.1038/onc.2016.232)
# Bulk (TCGA, CPCGENE, MSKCC, EurUrol):
#   1. JAG1 ~ PTEN_loss + GG + EPI, then also + CAF and + vSMC/Fib signatures (stromal JAG1 sources), so the PTEN-JAG1 link is not stroma content.
#   2. CAF ~ JAG1 + PTEN_loss + GG + EPI; attenuation of PTEN coefficient.
#   3. Stromal Notch response: mean z of canonical Notch targets in fibroblasts/SMC (HEY1, HEY2, HEYL, HES1, NOTCH3, NRARP) ~ PTEN_loss / JAG1.
# scRNA (tumour samples): JAG1 and Notch receptor/target CPM by cell type and mesenchymal subtype; per-sample correlation between
#   malignant-cell JAG1 and malignant-cell PTEN (pseudo-bulk CPM), and malignant JAG1 vs mesenchymal Notch-target score.
suppressPackageStartupMessages({ library(data.table); library(metafor); library(Seurat); library(Matrix) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc"; RES <- "/mnt/raid5/martinliu/PRAD/results"
epi <- c("EPCAM", "KRT8", "KRT18", "CDH1", "CLDN4", "KRT19"); notch_t <- c("HEY1", "HEY2", "HEYL", "HES1", "NOTCH3", "NRARP")
gg_cat <- function(g) factor(fifelse(g >= 4, "GG4-5", fifelse(g == 3, "GG3", "GG1-2")))
sig <- fread(file.path(RES, "sc/stroma/st3_signatures.tsv"))
caf <- c("POSTN", "COL11A1", "CTHRC1", "MMP11", "FAP", "COMP", "SULF1", "INHBA", "THBS2", "COL10A1", "ASPN", "COL1A1")
pt <- fread(file.path(RES, "bulk/gs3_pten_caf_merged.tsv"))[, .(sample, cohort, PTEN_loss, gg)]
eu <- readRDS(file.path(P, "bulk/EurUrol.rds")); pt <- rbind(pt, eu$clin[, .(sample, cohort, PTEN_loss, gg = grade_group)])
sm <- function(z, g) as.vector(scale(colMeans(z[intersect(g, rownames(z)), , drop = FALSE])))
res <- list()
for (co in c("TCGA", "CPCGENE", "MSKCC", "EurUrol")) {
    ex <- readRDS(file.path(P, "bulk", paste0(co, ".rds")))$expr; d <- pt[cohort == co & !is.na(PTEN_loss) & sample %in% colnames(ex)]
    z <- t(scale(t(ex[, d$sample]))); z <- z[is.finite(rowSums(z)), ]
    d[, `:=`(ggc = gg_cat(gg), EPI = sm(z, epi), CAF = sm(z, caf), JAG1 = z["JAG1", ], NOTCHT = sm(z, notch_t),
             vSMC = sm(z, strsplit(sig[subtype == "vSMC", genes], ",")[[1]]), FIB = sm(z, strsplit(sig[subtype == "Fib_APOD", genes], ",")[[1]]))]
    f <- list(JAG1_pten = JAG1 ~ PTEN_loss + ggc + EPI, JAG1_pten_adjStroma = JAG1 ~ PTEN_loss + ggc + EPI + CAF + vSMC + FIB,
              CAF_jag1 = CAF ~ JAG1 + PTEN_loss + ggc + EPI, CAF_pten = CAF ~ PTEN_loss + ggc + EPI,
              NOTCHT_pten = NOTCHT ~ PTEN_loss + ggc + EPI, NOTCHT_jag1 = NOTCHT ~ JAG1 + ggc + EPI + vSMC,
              CAF_notcht = CAF ~ NOTCHT + PTEN_loss + ggc + EPI)
    for (nm in names(f)) { s <- summary(lm(f[[nm]], d))$coefficients; tm <- all.vars(f[[nm]])[2]
        res[[length(res) + 1]] <- data.table(cohort = co, model = nm, term = tm, n = nrow(d), beta = s[tm, 1], se = s[tm, 2], p = s[tm, 4]) }
}
res <- rbindlist(res); fwrite(res, file.path(RES, "bulk/gs7_jag1_bulk.tsv"), sep = "\t")
pm <- rbindlist(lapply(split(res, by = "model"), function(x) { m <- rma(yi = x$beta, sei = x$se, method = "REML")
    data.table(model = x$model[1], term = x$term[1], k = nrow(x), beta = m$b[1], lo = m$ci.lb, hi = m$ci.ub, p = m$pval, I2 = m$I2,
               per_cohort = paste(sprintf("%s %.2f", x$cohort, x$beta), collapse = "; ")) }))
options(width = 220); cat("== bulk models (meta over TCGA, CPCGENE, MSKCC, EurUrol) ==\n"); print(pm, digits = 3)
cb <- res[model %in% c("CAF_pten", "CAF_jag1"), .(cohort, model, beta)]; cb <- dcast(cb, cohort ~ model, value.var = "beta")
cb[, attenuation := 1 - CAF_jag1 / CAF_pten]; cat("\n(CAF_jag1 row above is the JAG1 term; PTEN coefficient attenuation below)\n")

## scRNA
obj <- readRDS(file.path(P, "sc/sc5_primary_annotated.rds"))
ct <- "celltype_major"
obj <- subset(obj, cells = colnames(obj)[obj$condition == "tumor"])
cnt <- GetAssayData(obj, assay = "RNA", layer = "counts"); md <- as.data.table(obj@meta.data, keep.rownames = "cell")
genes <- c("JAG1", "JAG2", "DLL1", "DLL4", "NOTCH1", "NOTCH2", "NOTCH3", "NOTCH4", notch_t, "PTEN")
pb <- md[, .(cell, sample, ct = get(ct))]
agg <- function(cells) { s <- rowSums(cnt[, cells, drop = FALSE]); s[genes] / sum(s) * 1e6 }
byct <- sapply(split(pb$cell, pb$ct), agg)
cat("\n== tumour scRNA: CPM by major cell type ==\n"); print(round(t(byct), 1))
mes <- readRDS(file.path(P, "sc/st1_mes.rds")); mes <- subset(mes, cells = colnames(mes)[mes$condition == "tumor" & !mes$subtype %in% c("lowQ", "doublet_T", "Schwann")])
mc <- GetAssayData(mes, assay = "RNA", layer = "counts")
bym <- sapply(split(colnames(mes), mes$subtype), function(cells) { s <- rowSums(mc[, cells, drop = FALSE]); s[genes] / sum(s) * 1e6 })
cat("\n== tumour scRNA: CPM by mesenchymal subtype ==\n"); print(round(t(bym), 1))
mal <- pb[ct == "Malignant_luminal"]; ns <- mal[, .N, by = sample][N >= 30, sample]
ps <- rbindlist(lapply(ns, function(s) { v <- agg(mal[sample == s, cell]); mm <- colnames(mes)[mes$sample == s]
    nt <- if (length(mm) >= 20) { w <- rowSums(mc[, mm, drop = FALSE]); mean(log1p(w[intersect(notch_t, names(w))] / sum(w) * 1e6)) } else NA
    data.table(sample = s, n_mal = sum(mal$sample == s), n_mes = length(mm), JAG1 = v[["JAG1"]], PTEN = v[["PTEN"]], mes_notch_targets = nt) }))
cat("\n== per tumour sample (malignant >= 30 cells) ==\n"); print(ps, digits = 3)
cat(sprintf("Spearman malignant JAG1 vs malignant PTEN: rho %.2f p %.2g (n %d)\n", cor(ps$JAG1, ps$PTEN, method = "spearman"),
    cor.test(ps$JAG1, ps$PTEN, method = "spearman", exact = FALSE)$p.value, nrow(ps)))
q <- ps[!is.na(mes_notch_targets)]
cat(sprintf("Spearman malignant JAG1 vs mesenchymal Notch targets: rho %.2f p %.2g (n %d)\n", cor(q$JAG1, q$mes_notch_targets, method = "spearman"),
    cor.test(q$JAG1, q$mes_notch_targets, method = "spearman", exact = FALSE)$p.value, nrow(q)))
fwrite(ps, file.path(RES, "sc/gs7_jag1_per_sample.tsv"), sep = "\t")
fwrite(as.data.table(t(byct), keep.rownames = "celltype"), file.path(RES, "sc/gs7_notch_cpm_celltype.tsv"), sep = "\t")
fwrite(as.data.table(t(bym), keep.rownames = "subtype"), file.path(RES, "sc/gs7_notch_cpm_mes_subtype.tsv"), sep = "\t")
```

### `scripts/gs8_stockholm_snp6.R`

*56 lines.*


```r
#!/usr/bin/env Rscript
# Stockholm SNP6 (GSE70770 GPL6801; 89 tumours + 91 matched blood / benign): copy number -> PTEN status, FGA.
# crlmm genotype + crlmmCopynumber on all 180 arrays in one batch -> log R ratio (calculateRBaf); tumour LRR minus matched-normal LRR
# (removes germline CNV and probe effects) -> CBS segmentation (DNAcopy, autosomes) -> per-gene segment mean.
# Calls: deletion = segment mean <= -0.15 (SNP6 LRR is compressed and RRP tumours are impure; threshold checked against PTEN mRNA and
# against the expected PTEN-loss frequency), FGA = fraction of autosomal genome with |segment mean| > 0.15.
suppressPackageStartupMessages({ library(crlmm); library(ff); library(DNAcopy); library(data.table); library(GenomicRanges)
    library(TxDb.Hsapiens.UCSC.hg19.knownGene); library(org.Hs.eg.db) })
D <- "/mnt/raid5/martinliu/PRAD/data/raw/geo/GSE70770_cnv/snp6"; OUT <- "/mnt/raid5/martinliu/PRAD/data/proc/genomic"
ldPath(file.path(OUT, "stockholm_ff")); dir.create(ldPath(), showWarnings = FALSE); ocProbesets(100000); ocSamples(200)
man <- fread(file.path(D, "manifest.tsv"), header = FALSE, col.names = c("gsm", "title", "url"))
man[, `:=`(file = file.path(D, basename(url)), patient = sub("_.*", "", title), type = sub("^[^_]+_", "", title))]
man <- man[file.exists(file)]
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
# matched normal preference: blood > benign prostate ("normal") > adjacent normal (field effect / tumour contamination risk)
nrm[, rank := match(type, c("blood", "normal", "adjacent_normal"))]; setorder(nrm, rank)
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
seg[, len := as.numeric(loc.end - loc.start)]
fga <- seg[, .(FGA = sum(len[abs(seg.mean) > 0.15]) / sum(len)), by = .(patient = ID)]
txg <- suppressMessages(genes(TxDb.Hsapiens.UCSC.hg19.knownGene)); txg$symbol <- suppressMessages(mapIds(org.Hs.eg.db, txg$gene_id, "SYMBOL", "ENTREZID"))
gq <- txg[which(txg$symbol %in% c("PTEN", "NKX3-1", "CHD1", "RB1", "TP53", "BRCA2", "CDKN1B", "MAP3K7", "MYC"))]
gq <- GRanges(sub("^chr", "", as.character(seqnames(gq))), ranges(gq), symbol = gq$symbol)
sg <- GRanges(as.character(seg$chrom), IRanges(seg$loc.start, seg$loc.end), m = seg$seg.mean, id = seg$ID)
ov <- findOverlaps(gq, sg)
gm <- data.table(gene = gq$symbol[queryHits(ov)], patient = sg$id[subjectHits(ov)], m = sg$m[subjectHits(ov)])[, .(m = min(m)), by = .(gene, patient)]
gw <- dcast(gm, patient ~ gene, value.var = "m"); setnames(gw, -1, paste0("cn_", names(gw)[-1]))
out <- merge(fga, gw, by = "patient")
fwrite(out, file.path(OUT, "stockholm_cn_features.tsv"), sep = "\t")
message(sprintf("tumours segmented: %d (matched normal %d); PTEN seg mean <= -0.15: %d", nrow(out), sum(seg[, any(matched_normal), by = ID]$V1), sum(out$cn_PTEN <= -0.15)))
print(summary(out$cn_PTEN)); print(quantile(out$FGA, c(.1, .5, .9)))
```

### `scripts/gs9_stockholm_pten_caf.R`

*44 lines.*


```r
#!/usr/bin/env Rscript
# DNA-level replication of PTEN loss -> CAF-high in Stockholm (GSE70770: SNP6 copy number from gs8 + HT-12 expression, same patients).
# PTEN_loss = PTEN segment mean <= -0.15 (primary); sensitivity at -0.10 / -0.25 and continuous segment mean.
# Call checks: loss frequency (expected ~15-30% in RP cohorts) and PTEN mRNA ~ call + EPI (a real deletion lowers PTEN mRNA).
# Model as in gs3/gs4: CAF ~ PTEN_loss + GG category (+ FGA); CAF = locked CAF12 score from st8. Then random-effects meta with
# TCGA, MSKCC, CPCGENE (gs3 PTEN_only) and EurUrol (gs4 DNA).
suppressPackageStartupMessages({ library(data.table); library(metafor) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc"; RES <- "/mnt/raid5/martinliu/PRAD/results"
gg_cat <- function(g) factor(fifelse(g >= 4, "GG4-5", fifelse(g == 3, "GG3", "GG1-2")))
epi <- c("EPCAM", "KRT8", "KRT18", "CDH1", "CLDN4", "KRT19")
st <- readRDS(file.path(P, "bulk/Stockholm.rds")); cn <- fread(file.path(P, "genomic/stockholm_cn_features.tsv"))
sc <- fread(file.path(RES, "bulk/st8_stockholm_scores.tsv"))
z <- t(scale(t(st$expr))); z <- z[is.finite(rowSums(z)), ]
d <- merge(st$clin[, .(sample, patient, gg = grade_group)], sc[, .(sample, CAF)], by = "sample")
d[, `:=`(EPI = as.vector(scale(colMeans(z[intersect(epi, rownames(z)), sample]))), PTEN_mrna = z["PTEN", sample])]
d <- merge(d, cn, by = "patient"); d[, `:=`(ggc = gg_cat(gg), FGAz = as.vector(scale(FGA)))]
cat(sprintf("Stockholm with expression + SNP6: %d tumours\n", nrow(d)))
print(summary(d$cn_PTEN))
fit <- function(f, term, dd = d) { s <- summary(lm(f, dd))$coefficients; data.table(n = nrow(dd), beta = s[term, 1], se = s[term, 2], p = s[term, 4]) }
res <- list()
for (th in c(-0.10, -0.15, -0.25)) {
    d[, PTEN_loss := as.integer(cn_PTEN <= th)]
    res[[length(res) + 1]] <- cbind(data.table(threshold = th, n_loss = sum(d$PTEN_loss), model = "PTEN_mRNA ~ loss + EPI"), fit(PTEN_mrna ~ PTEN_loss + EPI, "PTEN_loss"))
    res[[length(res) + 1]] <- cbind(data.table(threshold = th, n_loss = sum(d$PTEN_loss), model = "CAF ~ loss + GG"), fit(CAF ~ PTEN_loss + ggc, "PTEN_loss"))
    res[[length(res) + 1]] <- cbind(data.table(threshold = th, n_loss = sum(d$PTEN_loss), model = "CAF ~ loss + GG + FGA"), fit(CAF ~ PTEN_loss + ggc + FGAz, "PTEN_loss"))
}
d[, PTEN_del_cont := -cn_PTEN / sd(cn_PTEN)]
res[[length(res) + 1]] <- cbind(data.table(threshold = NA, n_loss = NA, model = "PTEN_mRNA ~ -segmean(SD) + EPI"), fit(PTEN_mrna ~ PTEN_del_cont + EPI, "PTEN_del_cont"))
res[[length(res) + 1]] <- cbind(data.table(threshold = NA, n_loss = NA, model = "CAF ~ -segmean(SD) + GG"), fit(CAF ~ PTEN_del_cont + ggc, "PTEN_del_cont"))
res <- rbindlist(res); options(width = 200); print(res, digits = 3)
fwrite(res, file.path(RES, "bulk/gs9_stockholm_pten_caf.tsv"), sep = "\t")
d[, PTEN_loss := as.integer(cn_PTEN <= -0.15)]; fwrite(d, file.path(RES, "bulk/gs9_stockholm_merged.tsv"), sep = "\t")

## pooled DNA-level estimate, 5 cohorts
prev <- rbind(fread(file.path(RES, "bulk/gs3_pten_caf_models.tsv"))[model == "PTEN_only" & term == "PTEN_loss"],
              fread(file.path(RES, "bulk/gs4_pten_proxy_caf.tsv"))[model == "DNA" & term == "PTEN_loss"])
sk <- res[threshold == -0.15 & model == "CAF ~ loss + GG"]
all <- rbind(prev[, .(cohort, n, beta, se, p)], data.table(cohort = "Stockholm", n = sk$n, beta = sk$beta, se = sk$se, p = sk$p))
m <- rma(yi = all$beta, sei = all$se, method = "REML"); print(all, digits = 3)
cat(sprintf("\npooled CAF ~ PTEN_loss (DNA) over %d cohorts: beta %.3f (%.3f to %.3f), p %.2g, I2 %.0f%%\n", nrow(all), m$b[1], m$ci.lb, m$ci.ub, m$pval, m$I2))
m2 <- rma(yi = all[cohort != "TCGA", beta], sei = all[cohort != "TCGA", se], method = "REML")
cat(sprintf("excluding TCGA (discovery): beta %.3f (%.3f to %.3f), p %.2g, I2 %.0f%%\n", m2$b[1], m2$ci.lb, m2$ci.ub, m2$pval, m2$I2))
fwrite(all, file.path(RES, "bulk/gs9_pten_caf_dna_meta_input.tsv"), sep = "\t")
```

### `scripts/gs10_camcap_omni.R`

*92 lines.*


```r
#!/usr/bin/env Rscript
# CamCaP (GSE70770, Illumina HumanOmni2.5-8; GPL16104 + GPL20641) copy number from raw IDATs -> PTEN status, FGA; then CAF ~ PTEN_loss.
# No cluster (egt) file is public, so no GenomeStudio LRR: total intensity is computed directly.
#   Infinium II autosomal probes from the GPL20641 manifest whose address is on every array (GPL16104 arrays carry ~89% of them).
#   Per array: Red and Grn scaled to their probe medians, R = Red + Grn. Tumour log2 R minus matched-normal log2 R from the same patient
#   (germline preferred over benign tissue) cancels probe affinity and germline genotype/CNV; median-centred; 10-probe bins
#   (median) -> DNAcopy CBS (alpha 0.01, sdundo 2), as in gs8.
# Calls as in gs8/gs9: PTEN deletion = segment mean <= -0.15 (pre-specified; sensitivity -0.10 / -0.25, continuous), checked against
#   PTEN mRNA; FGA = fraction of genome with |segment mean| > 0.15. Model CAF ~ PTEN_loss + GG category (RP tumours only, no CRPC);
#   then 6-cohort DNA meta with gs9 inputs.
suppressPackageStartupMessages({ library(illuminaio); library(data.table); library(DNAcopy); library(GenomicRanges); library(metafor)
    library(TxDb.Hsapiens.UCSC.hg19.knownGene); library(org.Hs.eg.db) })
D <- "/mnt/raid5/martinliu/PRAD/data/raw/geo/GSE70770_cnv/omni"; P <- "/mnt/raid5/martinliu/PRAD/data/proc"; RES <- "/mnt/raid5/martinliu/PRAD/results"
OUT <- file.path(P, "genomic"); gg_cat <- function(g) factor(fifelse(g >= 4, "GG4-5", fifelse(g == 3, "GG3", "GG1-2")))
man <- fread(file.path(D, "idat_manifest.tsv"))[, file := file.path(D, Name)][file.exists(file)]
arr <- unique(man[, .(gsm, pid, type2, platform, base = sub("_(Grn|Red)\\.idat\\.gz$", "", file))])
arr <- arr[file.exists(paste0(base, "_Grn.idat.gz")) & file.exists(paste0(base, "_Red.idat.gz"))]
pairs <- merge(arr[type2 == "tumour", .(pid, t = base, tplat = platform)], arr[type2 != "tumour", .(pid, n = base, ntype = type2, nplat = platform)], by = "pid")
cat(sprintf("tumour-normal pairs: %d (normal germline %d, benign %d)\n", nrow(pairs), sum(pairs$ntype == "germline"), sum(pairs$ntype == "benign")))

if (!file.exists(file.path(OUT, "camcap_omni_bins.rds"))) {
    pm <- readRDS(file.path(D, "omni_manifest_min.rds"))[is.na(b) & Chr %in% as.character(1:22) & MapInfo > 0]
    pm[, chr := as.integer(Chr)]
    rd <- function(base) { g <- readIDAT(paste0(base, "_Grn.idat.gz"))$Quants; r <- readIDAT(paste0(base, "_Red.idat.gz"))$Quants
        a <- as.numeric(rownames(g)); list(a = a, g = g[, "Mean"], r = r[match(a, as.numeric(rownames(r))), "Mean"]) }
    ## addresses present on every array
    common <- pm$a
    for (b in unique(c(pairs$t, pairs$n))) { x <- readIDAT(paste0(b, "_Grn.idat.gz"))$Quants; common <- intersect(common, as.numeric(rownames(x))) }
    pm <- pm[a %in% common]; setorder(pm, chr, MapInfo); pm[, bin := (seq_len(.N) - 1) %/% 10, by = chr]
    bins <- pm[, .(pos = as.integer(median(MapInfo))), by = .(chr, bin)]
    cat(sprintf("probes used: %d -> %d bins\n", nrow(pm), nrow(bins)))
    lr <- function(base) { x <- rd(base); i <- match(pm$a, x$a); g <- x$g[i] / median(x$g[i], na.rm = TRUE); r <- x$r[i] / median(x$r[i], na.rm = TRUE)
        log2(pmax(g + r, 0.01)) }
    V <- sapply(seq_len(nrow(pairs)), function(k) { v <- lr(pairs$t[k]) - lr(pairs$n[k]); v <- v - median(v, na.rm = TRUE)
        pm[, .(m = median(v[.I], na.rm = TRUE)), by = .(chr, bin)]$m })
    colnames(V) <- pairs$pid
    saveRDS(list(V = V, bins = bins, pairs = pairs), file.path(OUT, "camcap_omni_bins.rds"))
}
x <- readRDS(file.path(OUT, "camcap_omni_bins.rds")); V <- x$V; bins <- x$bins; pairs <- x$pairs
segs <- rbindlist(lapply(colnames(V), function(s) { ok <- is.finite(V[, s])
    cna <- smooth.CNA(CNA(V[ok, s], bins$chr[ok], bins$pos[ok], data.type = "logratio", sampleid = s))
    as.data.table(segment(cna, alpha = 0.01, min.width = 5, undo.splits = "sdundo", undo.SD = 2, verbose = 0)$output) }))
fwrite(segs, file.path(OUT, "camcap_omni_segments.tsv"), sep = "\t")
segs[, len := as.numeric(loc.end - loc.start)]
noise <- data.table(pid = colnames(V), mapd = apply(V, 2, function(v) median(abs(diff(v)), na.rm = TRUE)))
fga <- segs[, .(FGA = sum(len[abs(seg.mean) > 0.15]) / sum(len)), by = .(pid = ID)]
txg <- suppressMessages(genes(TxDb.Hsapiens.UCSC.hg19.knownGene)); txg$symbol <- suppressMessages(mapIds(org.Hs.eg.db, txg$gene_id, "SYMBOL", "ENTREZID"))
gq <- txg[which(txg$symbol %in% c("PTEN", "NKX3-1", "CHD1", "RB1", "TP53", "BRCA2", "CDKN1B", "MAP3K7", "MYC"))]
gq <- GRanges(sub("^chr", "", as.character(seqnames(gq))), ranges(gq), symbol = gq$symbol)
sg <- GRanges(as.character(segs$chrom), IRanges(segs$loc.start, segs$loc.end), m = segs$seg.mean, id = segs$ID)
ov <- findOverlaps(gq, sg)
gm <- data.table(gene = gq$symbol[queryHits(ov)], pid = sg$id[subjectHits(ov)], m = sg$m[subjectHits(ov)])[, .(m = min(m)), by = .(gene, pid)]
gw <- dcast(gm, pid ~ gene, value.var = "m"); setnames(gw, -1, paste0("cn_", names(gw)[-1]))
cn <- Reduce(function(a, b) merge(a, b, by = "pid"), list(noise, fga, gw, pairs[, .(pid, ntype, tplat, nplat)]))
fwrite(cn, file.path(OUT, "camcap_omni_cn_features.tsv"), sep = "\t")
cat(sprintf("segmented %d tumours; MAPD median %.3f; PTEN seg mean <= -0.15: %d; NKX3-1 <= -0.15: %d\n", nrow(cn), median(cn$mapd),
    sum(cn$cn_PTEN <= -0.15), sum(cn[["cn_NKX3-1"]] <= -0.15, na.rm = TRUE)))
print(summary(cn$cn_PTEN)); print(quantile(cn$FGA, c(.1, .5, .9)))

## PTEN -> CAF in CamCaP (RP tumours with expression)
cc <- readRDS(file.path(P, "bulk/CamCaP.rds")); ph <- fread("/mnt/raid5/martinliu/PRAD/data/raw/geo/pheno/GSE70770_pheno.tsv")[, .(sample = gsm, pid = sub(".*_", "", title))]
caf <- c("POSTN", "COL11A1", "CTHRC1", "MMP11", "FAP", "COMP", "SULF1", "INHBA", "THBS2", "COL10A1", "ASPN", "COL1A1")
epi <- c("EPCAM", "KRT8", "KRT18", "CDH1", "CLDN4", "KRT19")
z <- t(scale(t(cc$expr))); z <- z[is.finite(rowSums(z)), ]
d <- merge(cc$clin[, .(sample, gg = grade_group)], ph, by = "sample")
d[, `:=`(CAF = as.vector(scale(colMeans(z[intersect(caf, rownames(z)), sample]))), EPI = as.vector(scale(colMeans(z[intersect(epi, rownames(z)), sample]))),
         PTEN_mrna = z["PTEN", sample])]
d <- merge(d, cn, by = "pid")[!grepl("^(ALCaP|ARM|NS)", pid)]; d[, `:=`(ggc = gg_cat(gg), FGAz = as.vector(scale(FGA)))]
cat(sprintf("\nCamCaP RP tumours with expression + Omni CN: %d (GG known %d)\n", nrow(d), sum(!is.na(d$gg))))
fit <- function(f, term) { dd <- d[complete.cases(d[, all.vars(f), with = FALSE])]; s <- summary(lm(f, dd))$coefficients
    data.table(n = nrow(dd), beta = s[term, 1], se = s[term, 2], p = s[term, 4]) }
res <- list()
for (th in c(-0.10, -0.15, -0.25)) { d[, PTEN_loss := as.integer(cn_PTEN <= th)]; nl <- sum(d$PTEN_loss)
    res[[length(res) + 1]] <- cbind(data.table(threshold = th, n_loss = nl, model = "PTEN_mRNA ~ loss + EPI"), fit(PTEN_mrna ~ PTEN_loss + EPI, "PTEN_loss"))
    res[[length(res) + 1]] <- cbind(data.table(threshold = th, n_loss = nl, model = "CAF ~ loss + GG"), fit(CAF ~ PTEN_loss + ggc, "PTEN_loss"))
    res[[length(res) + 1]] <- cbind(data.table(threshold = th, n_loss = nl, model = "CAF ~ loss + GG + FGA"), fit(CAF ~ PTEN_loss + ggc + FGAz, "PTEN_loss")) }
d[, PTEN_del_cont := -cn_PTEN / sd(cn_PTEN)]
res[[length(res) + 1]] <- cbind(data.table(threshold = NA, n_loss = NA, model = "PTEN_mRNA ~ -segmean(SD) + EPI"), fit(PTEN_mrna ~ PTEN_del_cont + EPI, "PTEN_del_cont"))
res[[length(res) + 1]] <- cbind(data.table(threshold = NA, n_loss = NA, model = "CAF ~ -segmean(SD) + GG"), fit(CAF ~ PTEN_del_cont + ggc, "PTEN_del_cont"))
res <- rbindlist(res); options(width = 200); print(res, digits = 3)
fwrite(res, file.path(RES, "bulk/gs10_camcap_pten_caf.tsv"), sep = "\t")
d[, PTEN_loss := as.integer(cn_PTEN <= -0.15)]; fwrite(d, file.path(RES, "bulk/gs10_camcap_merged.tsv"), sep = "\t")

## 6-cohort DNA meta
all <- fread(file.path(RES, "bulk/gs9_pten_caf_dna_meta_input.tsv")); ck <- res[threshold == -0.15 & model == "CAF ~ loss + GG"]
all <- rbind(all[cohort != "CamCaP"], data.table(cohort = "CamCaP", n = ck$n, beta = ck$beta, se = ck$se, p = ck$p)); print(all, digits = 3)
m <- rma(yi = all$beta, sei = all$se, method = "REML")
cat(sprintf("\npooled CAF ~ PTEN_loss (DNA) over %d cohorts: beta %.3f (%.3f to %.3f), p %.2g, I2 %.0f%%\n", nrow(all), m$b[1], m$ci.lb, m$ci.ub, m$pval, m$I2))
m2 <- rma(yi = all[cohort != "TCGA", beta], sei = all[cohort != "TCGA", se], method = "REML")
cat(sprintf("excluding TCGA (discovery): beta %.3f (%.3f to %.3f), p %.2g, I2 %.0f%%\n", m2$b[1], m2$ci.lb, m2$ci.ub, m2$pval, m2$I2))
fwrite(all, file.path(RES, "bulk/gs10_pten_caf_dna_meta_input.tsv"), sep = "\t")
```

### `scripts/gs11_pten_caf_mediation.R`

*107 lines.*


```r
#!/usr/bin/env Rscript
# Formal mediation of PTEN loss (DNA) -> candidate mediator M -> CAF12, replacing the coefficient-attenuation look of gs6/gs7.
# Cohorts with DNA PTEN status + expression: TCGA, CPCGENE, MSKCC (gs3), EurUrol (bk6), Stockholm (gs9), CamCaP (gs10, RP only).
# Per cohort, linear models with covariates C = GG category + EPI (epithelial content):
#   a: M ~ PTEN_loss + C;  b: CAF ~ M + PTEN_loss + C;  total: CAF ~ PTEN_loss + C
#   indirect (natural indirect effect under linearity, no exposure-mediator interaction) = a*b; direct = PTEN_loss coef in b.
#   SE of a*b from 1000 nonparametric bootstraps (percentile CI kept per cohort).
# Pooling: random-effects (REML) meta of per-cohort indirect effects; proportion mediated = pooled indirect / pooled total; BH over mediators.
# Mediators (CAF12 genes removed from every score so M and the outcome share no genes):
#   ligands  - 30 known stroma-activating ligands + epithelium-dominant ligands from gs6
#   pathways - 50 MSigDB Hallmark scores (mean z of member genes)
#   cells    - immune marker scores (macrophage, SPP1+ TAM, T cell, B cell, mast)
# Bulk mediation cannot tell a mediator made by tumour cells from one made by the CAFs themselves (reverse path PTEN -> CAF -> M).
# Two guards: (i) scRNA source of each mediator (epithelial vs non-epithelial pseudo-bulk CPM, gn1) and (ii) the reverse model with
# CAF as mediator of PTEN -> M; a tumour-derived mediator should carry more of PTEN -> CAF than CAF carries of PTEN -> M.
# Joint model: all FDR < 0.1 mediators together in the outcome model (sum of a_i*b_i), pooled the same way.
suppressPackageStartupMessages({ library(data.table); library(metafor); library(msigdbr) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc"; RES <- "/mnt/raid5/martinliu/PRAD/results"; set.seed(11); B <- 1000
gg_cat <- function(g) factor(fifelse(g >= 4, "GG4-5", fifelse(g == 3, "GG3", "GG1-2")))
caf <- c("POSTN", "COL11A1", "CTHRC1", "MMP11", "FAP", "COMP", "SULF1", "INHBA", "THBS2", "COL10A1", "ASPN", "COL1A1")
epi <- c("EPCAM", "KRT8", "KRT18", "CDH1", "CLDN4", "KRT19")

## cohorts
pt <- fread(file.path(RES, "bulk/gs3_pten_caf_merged.tsv"))[, .(sample, cohort, PTEN_loss, gg)]
eu <- readRDS(file.path(P, "bulk/EurUrol.rds"))$clin[, .(sample, cohort, PTEN_loss, gg = grade_group)]
sk <- fread(file.path(RES, "bulk/gs9_stockholm_merged.tsv"))[, .(sample, cohort = "Stockholm", PTEN_loss, gg)]
cc <- fread(file.path(RES, "bulk/gs10_camcap_merged.tsv"))[, .(sample, cohort = "CamCaP", PTEN_loss, gg)]
pt <- rbind(pt, eu, sk, cc)[!is.na(PTEN_loss) & !is.na(gg)]
cohorts <- c("TCGA", "CPCGENE", "MSKCC", "EurUrol", "Stockholm", "CamCaP")

## mediator definitions
cpm <- fread(file.path(RES, "sc/gn1_mean_cpm_by_celltype.tsv.gz"))
nonepi <- setdiff(names(cpm), c("gene", "Basal", "Club", "Luminal", "Malignant_luminal"))
cpm[, epi_max := pmax(Malignant_luminal, Luminal, Basal)][, nonepi_max := do.call(pmax, .SD), .SDcols = nonepi]
cpm[, top_non := nonepi[apply(.SD, 1, which.max)], .SDcols = nonepi]
known <- c("TGFB1", "TGFB2", "TGFB3", "PDGFA", "PDGFB", "PDGFC", "PDGFD", "JAG1", "SPP1", "CXCL8", "IL6", "FGF2", "SHH", "IHH", "WNT5A", "GDF15",
           "CCN2", "LIF", "IL1A", "IL1B", "TNF", "VEGFA", "THBS1", "LGALS1", "MIF", "AREG", "NRG1", "HBEGF", "BMP2")
epi_lig <- fread(file.path(RES, "bulk/gs6_ligand_pten_meta.tsv"))$gene
med <- c(lapply(setNames(unique(c(known, epi_lig)), paste0("lig_", unique(c(known, epi_lig)))), identity))
hm <- as.data.table(tryCatch(msigdbr(species = "Homo sapiens", collection = "H"), error = function(e) msigdbr(species = "Homo sapiens", category = "H")))[, .(set = sub("^HALLMARK_", "hm_", gs_name), gene = gene_symbol)]
med <- c(med, lapply(split(hm$gene, hm$set), function(g) setdiff(unique(g), caf)))
med <- c(med, list(cell_macrophage = c("CD68", "CD163", "C1QA", "C1QB", "MS4A7", "CSF1R"), cell_TAM_SPP1 = c("SPP1", "APOE", "TREM2", "GPNMB", "CD9"),
                   cell_T = c("CD3D", "CD3E", "CD2", "TRAC", "CD247"), cell_B = c("MS4A1", "CD79A", "CD19", "BANK1"), cell_mast = c("TPSAB1", "CPA3", "KIT", "MS4A2")))
src <- rbindlist(lapply(names(med), function(m) { g <- intersect(med[[m]], cpm$gene); x <- cpm[gene %in% g]
    data.table(mediator = m, n_genes = length(g), epi_log2ratio = median(log2((x$epi_max + 1) / (x$nonepi_max + 1))),
               top_source = if (length(g) == 1) fifelse(x$epi_max >= x$nonepi_max, "epithelium", x$top_non) else NA_character_) }))

## per-cohort data: z matrix, covariates, mediator scores
dat <- list()
for (co in cohorts) {
    ex <- readRDS(file.path(P, "bulk", paste0(co, ".rds")))$expr; d <- pt[cohort == co & sample %in% colnames(ex)]
    z <- t(scale(t(ex[, d$sample]))); z <- z[is.finite(rowSums(z)), ]
    sm <- function(g) { g <- intersect(g, rownames(z)); if (!length(g)) return(NULL); as.vector(scale(colMeans(z[g, , drop = FALSE]))) }
    d[, `:=`(CAF = sm(caf), EPI = sm(epi), ggc = gg_cat(gg))]
    M <- sapply(med, function(g) { v <- sm(g); if (is.null(v)) rep(NA_real_, nrow(d)) else v })
    dat[[co]] <- list(d = d, M = M); cat(sprintf("%s: n %d, PTEN loss %d\n", co, nrow(d), sum(d$PTEN_loss)))
}

## mediation engine (lm.fit on design matrices for bootstrap speed)
coefx <- function(X, y, j) unname(lm.fit(X, y)$coefficients[j])
med1 <- function(d, m, boot = TRUE) {
    C <- model.matrix(~ PTEN_loss + ggc + EPI, d); Xb <- cbind(C, M = m)
    est <- function(i) { a <- coefx(C[i, ], m[i], "PTEN_loss"); bb <- lm.fit(Xb[i, ], d$CAF[i])$coefficients
        tot <- coefx(C[i, ], d$CAF[i], "PTEN_loss"); c(a = a, b = bb[["M"]], ind = a * bb[["M"]], dir = bb[["PTEN_loss"]], tot = tot) }
    e <- est(seq_len(nrow(d))); if (!boot) return(e)
    bs <- t(replicate(B, est(sample(nrow(d), replace = TRUE))))
    c(e, ind_se = sd(bs[, "ind"], na.rm = TRUE), ind_lo = quantile(bs[, "ind"], 0.025, names = FALSE, na.rm = TRUE), ind_hi = quantile(bs[, "ind"], 0.975, names = FALSE, na.rm = TRUE),
      tot_se = sd(bs[, "tot"], na.rm = TRUE), a_se = sd(bs[, "a"], na.rm = TRUE), b_se = sd(bs[, "b"], na.rm = TRUE))
}
rev1 <- function(d, m) { # reverse: CAF as mediator of PTEN -> M
    C <- model.matrix(~ PTEN_loss + ggc + EPI, d); a <- coefx(C, d$CAF, "PTEN_loss"); b <- lm.fit(cbind(C, CAF = d$CAF), m)$coefficients[["CAF"]]
    tot <- coefx(C, m, "PTEN_loss"); c(rev_ind = a * b, rev_tot = tot) }

pc <- rbindlist(lapply(cohorts, function(co) { d <- dat[[co]]$d; M <- dat[[co]]$M
    rbindlist(lapply(colnames(M), function(m) { v <- M[, m]; if (anyNA(v)) return(NULL)
        r <- med1(d, v); rr <- rev1(d, v); data.table(cohort = co, mediator = m, n = nrow(d), t(r), t(rr)) })) }))
fwrite(pc, file.path(RES, "bulk/gs11_mediation_per_cohort.tsv"), sep = "\t")

pool1 <- function(y, s) { k <- tryCatch(rma(yi = y, sei = s, method = "REML"), error = function(e) rma(yi = y, sei = s, method = "DL")); c(k$b[1], k$ci.lb, k$ci.ub, k$pval, k$I2) }
tot <- rbindlist(lapply(cohorts, function(co) { s <- summary(lm(CAF ~ PTEN_loss + ggc + EPI, dat[[co]]$d))$coefficients["PTEN_loss", ]; data.table(cohort = co, b = s[1], se = s[2]) }))
tp <- pool1(tot$b, tot$se); cat(sprintf("\npooled total effect PTEN_loss -> CAF (adj GG + EPI), 6 cohorts: %.3f (%.3f to %.3f), p %.2g, I2 %.0f%%\n", tp[1], tp[2], tp[3], tp[4], tp[5]))
mt <- rbindlist(lapply(split(pc, by = "mediator"), function(x) { if (nrow(x) < 4) return(NULL)
    i <- pool1(x$ind, x$ind_se); a <- pool1(x$a, x$a_se); b <- pool1(x$b, x$b_se)
    data.table(mediator = x$mediator[1], k = nrow(x), a = a[1], a_p = a[4], b = b[1], b_p = b[4], indirect = i[1], ind_lo = i[2], ind_hi = i[3], ind_p = i[4], ind_I2 = i[5],
               prop_mediated = i[1] / tp[1], rev_indirect = mean(x$rev_ind), rev_prop = mean(x$rev_ind) / mean(x$rev_tot),
               cohorts_pos = sum(x$ind_lo > 0), per_cohort = paste(sprintf("%s %.2f", x$cohort, x$ind), collapse = "; ")) }))
mt[, fdr := p.adjust(ind_p, "BH")]; mt <- merge(mt, src, by = "mediator", all.x = TRUE)[order(ind_p)]
mt[, class := sub("_.*", "", mediator)]
fwrite(mt, file.path(RES, "bulk/gs11_mediation_meta.tsv"), sep = "\t")
options(width = 250)
cat("\n== top 30 mediators by pooled indirect effect (BH over", nrow(mt), "mediators) ==\n")
print(mt[1:30, .(mediator, a = round(a, 2), b = round(b, 2), indirect = round(indirect, 3), lo = round(ind_lo, 3), hi = round(ind_hi, 3), p = signif(ind_p, 2),
                 fdr = signif(fdr, 2), I2 = round(ind_I2), prop = round(prop_mediated, 2), rev_prop = round(rev_prop, 2), pos = cohorts_pos, epi_l2r = round(epi_log2ratio, 1), top_source)])
cat("\n== by class: mediators with FDR < 0.1 ==\n"); print(mt[fdr < 0.1, .N, by = class])

## joint model of FDR < 0.1 mediators that are not stroma-dominated (epithelial log2 ratio >= 0) and pass the reverse check
hits <- mt[fdr < 0.1 & indirect > 0, mediator]; hits_t <- mt[fdr < 0.1 & indirect > 0 & epi_log2ratio >= 0 & prop_mediated > rev_prop, mediator]
cat(sprintf("\nFDR<0.1 positive mediators: %d; tumour-side (epithelial source, forward > reverse): %s\n", length(hits), paste(hits_t, collapse = ", ")))
joint <- function(ms, lab) { if (!length(ms)) return(NULL)
    r <- rbindlist(lapply(cohorts, function(co) { d <- dat[[co]]$d; M <- dat[[co]]$M[, ms, drop = FALSE]; if (anyNA(M)) return(NULL)
        est <- function(i) { C <- model.matrix(~ PTEN_loss + ggc + EPI, d[i]); a <- apply(M[i, , drop = FALSE], 2, function(m) coefx(C, m, "PTEN_loss"))
            bb <- lm.fit(cbind(C, M[i, , drop = FALSE]), d$CAF[i])$coefficients[colnames(M)]; sum(a * bb) }
        bs <- replicate(B, est(sample(nrow(d), replace = TRUE))); data.table(cohort = co, ind = est(seq_len(nrow(d))), se = sd(bs, na.rm = TRUE)) }))
    k <- pool1(r$ind, r$se); data.table(set = lab, n_mediators = length(ms), k = nrow(r), indirect = k[1], lo = k[2], hi = k[3], p = k[4], I2 = k[5], prop = k[1] / tp[1]) }
jt <- rbind(joint(hits, "all FDR<0.1"), joint(hits_t, "tumour-side FDR<0.1"))
if (!is.null(jt)) { cat("\n== joint mediation ==\n"); print(jt, digits = 3); fwrite(jt, file.path(RES, "bulk/gs11_mediation_joint.tsv"), sep = "\t") }
```

### `scripts/gs11b_relaxin_ar_sensitivity.R`

*27 lines.*


```r
suppressPackageStartupMessages({ library(data.table); library(metafor); library(msigdbr) })
src <- readLines("/mnt/raid5/martinliu/PRAD/scripts/gs11_pten_caf_mediation.R")
eval(parse(text = src[1:(grep("^## mediation engine", src) - 1)]))
ar <- setdiff(hm[set == "hm_ANDROGEN_RESPONSE", gene], c(caf, "RLN1", "RLN2", "AZGP1"))
lum <- c("KLK3", "KLK2", "MSMB", "ACPP", "ACP3", "NKX3-1", "TMPRSS2", "FOLH1")
out <- list()
for (co in cohorts) { d <- copy(dat[[co]]$d); MM <- dat[[co]]$M; ex <- readRDS(file.path(P, "bulk", paste0(co, ".rds")))$expr
  z <- t(scale(t(ex[, d$sample]))); z <- z[is.finite(rowSums(z)), ]
  d[, AR := as.vector(scale(colMeans(z[intersect(ar, rownames(z)), ])))][, LUM := as.vector(scale(colMeans(z[intersect(lum, rownames(z)), ])))]
  for (m in c("lig_RLN2", "lig_RLN1", "lig_AZGP1", "lig_SPP1")) for (adj in c("base", "AR", "AR+LUM")) {
    cv <- c("ggc", "EPI", if (adj != "base") "AR", if (adj == "AR+LUM") "LUM"); d[, M := MM[, m]]
    fa <- summary(lm(reformulate(c("PTEN_loss", cv), "M"), d))$coefficients["PTEN_loss", 1:2]
    fb <- summary(lm(reformulate(c("M", "PTEN_loss", cv), "CAF"), d))$coefficients["M", 1:2]
    ind <- fa[1] * fb[1]; se <- sqrt(fa[1]^2 * fb[2]^2 + fb[1]^2 * fa[2]^2)
    out[[length(out) + 1]] <- data.table(cohort = co, mediator = m, adj = adj, a = fa[1], b = fb[1], ind = ind, se = se) } }
out <- rbindlist(out)
pm <- rbindlist(lapply(split(out, by = c("mediator", "adj")), function(x) { k <- tryCatch(rma(yi = x$ind, sei = x$se, method = "REML"), error = function(e) rma(yi = x$ind, sei = x$se, method = "DL")); data.table(mediator = x$mediator[1], adj = x$adj[1], a = mean(x$a), b = mean(x$b), indirect = k$b[1], lo = k$ci.lb, hi = k$ci.ub, p = k$pval) }))
print(pm, digits = 2)
# AR score itself as mediator, and PTEN -> AR
ra <- rbindlist(lapply(cohorts, function(co) { d <- copy(dat[[co]]$d); ex <- readRDS(file.path(P, "bulk", paste0(co, ".rds")))$expr
  z <- t(scale(t(ex[, d$sample]))); z <- z[is.finite(rowSums(z)), ]; d[, AR := as.vector(scale(colMeans(z[intersect(ar, rownames(z)), ])))]
  a <- summary(lm(AR ~ PTEN_loss + ggc + EPI, d))$coefficients["PTEN_loss", ]; b <- summary(lm(CAF ~ AR + PTEN_loss + ggc + EPI, d))$coefficients["AR", ]
  data.table(cohort = co, a = a[1], a_se = a[2], b = b[1], b_se = b[2]) }))
ka <- rma(yi = ra$a, sei = ra$a_se); kb <- rma(yi = ra$b, sei = ra$b_se)
cat(sprintf("PTEN_loss -> AR score: %.2f p %.2g ; AR -> CAF: %.2f p %.2g\n", ka$b[1], ka$pval, kb$b[1], kb$pval))
fwrite(pm, "/mnt/raid5/martinliu/PRAD/results/bulk/gs11_relaxin_ar_sensitivity.tsv", sep = "\t")
```

### `scripts/gs12_basurto_pten_ihc.R`

*84 lines.*


```r
#!/usr/bin/env Rscript
# Independent protein-level validation of PTEN loss -> CAF-high stroma in the Basurto cohort (GSE288484; Rondon-Lorefice 2026
# Mol Oncol, PMID 41247227): RNA-seq of 197 localized PCa (DESeq2-normalised log2 counts from GEO) with epithelial PTEN IHC
# (H-score; status loss / presence / excluded from the paper's supplementary clinical table, supp_tables/MOL2-20-1429-s006.xlsx).
# Pre-specified primary test: locked CAF12 z-mean score ~ PTEN_loss (IHC, loss vs presence; IHC-excluded dropped) + Gleason
#   category (6 / 7 / >=8), linear model, score scaled to SD 1 (same scale as the DNA cohorts, gs3/gs9/gs10).
# Note: all IHC-loss cases have H-score 0, so the H-score dose test is run within PTEN-presence cases.
# Secondary: unadjusted; + ESTIMATE purity (paper's supp table; purity is partly downstream of stroma, so a conservative check);
#   H-score dose (0 / 1-50 / >50 as ordinal trend, and log1p H-score, among IHC-evaluable cases);
#   other readouts with the same model (st3 mesenchymal subtype signatures, SMC share = vSMC + SMC_stromal minus fibroblast,
#   SPP1+ TAM, Hallmark AR minus CAF genes, PTEN mRNA as sanity check);
#   pooled with the six DNA cohorts (gs10 meta input; random-effects REML);
#   CAF12 prognosis for DFS (Cox, Gleason category adjusted, then + PTEN status).
suppressPackageStartupMessages({ library(data.table); library(readxl); library(metafor); library(survival); library(msigdbr) })
R <- "/mnt/raid5/martinliu/PRAD/data/raw/geo/GSE288484"; RES <- "/mnt/raid5/martinliu/PRAD/results"
caf <- c("POSTN", "COL11A1", "CTHRC1", "MMP11", "FAP", "COMP", "SULF1", "INHBA", "THBS2", "COL10A1", "ASPN", "COL1A1")
ex <- fread(file.path(R, "GSE288484_counts_data_normalized_log2_counts_DESeq2.txt.gz"), header = FALSE, skip = 1)
hd <- scan(file.path(R, "GSE288484_counts_data_normalized_log2_counts_DESeq2.txt.gz"), what = "", nlines = 1, quiet = TRUE)
ex <- ex[!duplicated(V1)]; E <- as.matrix(ex[, -1]); rownames(E) <- ex$V1; colnames(E) <- hd
E <- E[rowMeans(E > 1) >= 0.2, ]
cl <- as.data.table(read_excel(file.path(R, "supp_tables/MOL2-20-1429-s006.xlsx")))
setnames(cl, c("sample", "patient", "age", "DV200", "PSA", "dfs_event", "dfs_time", "gleason", "gleason_pattern", "H", "pten_status"))
pur <- as.data.table(read_excel(file.path(R, "supp_tables/MOL2-20-1429-s027.xlsx")))[, .(sample = `Sample ID`, purity)]
cl <- merge(cl, pur, by = "sample", all.x = TRUE)[sample %in% colnames(E)][, H := suppressWarnings(as.numeric(H))]
cat(sprintf("samples with RNA + clinical: %d; IHC status: %s\n", nrow(cl), paste(names(table(cl$pten_status)), table(cl$pten_status), collapse = ", ")))
E <- E[, cl$sample]; gz <- t(scale(t(E))); gz <- gz[is.finite(rowSums(gz)), ]
zs <- function(g) as.vector(scale(colMeans(gz[intersect(g, rownames(gz)), , drop = FALSE])))
cat(sprintf("CAF12 genes found: %d / 12\n", length(intersect(caf, rownames(gz)))))
sig <- fread(file.path(RES, "sc/stroma/st3_signatures.tsv"))
hm <- as.data.table(msigdbr(species = "Homo sapiens", collection = "H"))
cl[, CAF12 := zs(caf)]
for (i in seq_len(nrow(sig))) cl[[paste0("sig_", sig$subtype[i])]] <- zs(strsplit(sig$genes[i], ",")[[1]])
fibs <- intersect(paste0("sig_", c("Fib_APOD", "Fib_PI16", "Myofib_CCL19", "Infl_CCL2_IL6")), names(cl))
cl[, SMC_vs_fib := as.vector(scale(rowMeans(cl[, .(sig_vSMC, sig_SMC_stromal)]) - rowMeans(cl[, fibs, with = FALSE])))]
cl[, `:=`(TAM_SPP1 = zs(c("SPP1", "APOE", "TREM2", "GPNMB", "CD9")),
          AR = zs(setdiff(hm[gs_name == "HALLMARK_ANDROGEN_RESPONSE", gene_symbol], caf)),
          PTEN_mRNA = as.vector(scale(E["PTEN", ])))]
cl[, `:=`(gg = factor(fifelse(gleason >= 8, "8-10", as.character(gleason)), levels = c("6", "7", "8-10")),
          loss = as.integer(pten_status == "PTEN_loss"),
          Hcat = fifelse(H == 0, 0L, fifelse(H <= 50, 1L, 2L)))]
d <- cl[pten_status %in% c("PTEN_loss", "PTEN presence")]
cat(sprintf("analysis set: %d (loss %d, presence %d); H-score in loss: %s\n", nrow(d), sum(d$loss), sum(d$loss == 0),
    paste(range(d[loss == 1, H]), collapse = "-")))

lmx <- function(dd, y, x, covs = NULL) {
    v <- c(y, x, covs); dd <- dd[complete.cases(dd[, ..v])]
    s <- summary(lm(as.formula(paste(y, "~", paste(c(x, covs), collapse = " + "))), dd))$coefficients
    data.table(n = nrow(dd), beta = s[x, 1], se = s[x, 2], p = s[x, 4]) }
## primary + sensitivities
pr <- rbind(cbind(model = "PRIMARY loss vs presence + Gleason", lmx(d, "CAF12", "loss", "gg")),
            cbind(model = "unadjusted", lmx(d, "CAF12", "loss")),
            cbind(model = "+ Gleason + ESTIMATE purity", lmx(d, "CAF12", "loss", c("gg", "purity"))),
            cbind(model = "+ Gleason + age + PSA", lmx(d[, lPSA := log2(PSA)], "CAF12", "loss", c("gg", "age", "lPSA"))),
            cbind(model = "dose: H category 0 / 1-50 / >50 (per step toward loss) + Gleason", lmx(d[, Hrev := 2L - Hcat], "CAF12", "Hrev", "gg")),
            cbind(model = "dose within PTEN presence: log1p H-score (per unit) + Gleason", lmx(d[loss == 0][, lH := log1p(H)], "CAF12", "lH", "gg")))
## other readouts
ro <- c("PTEN_mRNA", "SMC_vs_fib", grep("^sig_", names(d), value = TRUE), "TAM_SPP1", "AR")
sr <- rbindlist(lapply(ro, function(r) cbind(readout = r, lmx(d, r, "loss", "gg"))))
sr[, FDR := p.adjust(p, "BH")]
## pool with the six DNA cohorts
mi <- fread(file.path(RES, "bulk/gs10_pten_caf_dna_meta_input.tsv"))
mi2 <- rbind(mi[, .(cohort, n, beta, se, p)], data.table(cohort = "Basurto (IHC)", pr[1, .(n, beta, se, p)]))
fm <- function(z, lab) { m <- tryCatch(rma(yi = z$beta, sei = z$se, method = "REML"), error = function(e) rma(yi = z$beta, sei = z$se, method = "DL"))
    data.table(set = lab, k = nrow(z), beta = m$b[1], lo = m$ci.lb, hi = m$ci.ub, p = m$pval, I2 = m$I2) }
meta <- rbind(fm(mi, "6 DNA cohorts (gs10)"), fm(mi2, "6 DNA + Basurto IHC"), fm(mi2[cohort != "TCGA"], "non-TCGA + Basurto IHC"))
## prognosis (DFS)
cx <- function(dd, covs) { dd <- dd[complete.cases(dd[, c("dfs_time", "dfs_event", "CAF12", covs), with = FALSE]) & dfs_time > 0]
    s <- summary(coxph(as.formula(paste("Surv(dfs_time, dfs_event) ~", paste(c("CAF12", covs), collapse = " + "))), dd))$coefficients
    data.table(n = nrow(dd), events = sum(dd$dfs_event), HR = exp(s["CAF12", 1]), lo = exp(s["CAF12", 1] - 1.96 * s["CAF12", 3]),
               hi = exp(s["CAF12", 1] + 1.96 * s["CAF12", 3]), p = s["CAF12", 5]) }
pg <- rbind(cbind(model = "CAF12 unadjusted (all with RNA)", cx(cl, NULL)), cbind(model = "CAF12 + Gleason (all with RNA)", cx(cl, "gg")),
            cbind(model = "CAF12 + Gleason + PTEN loss (IHC set)", cx(d, c("gg", "loss"))))

fwrite(cl, file.path(RES, "bulk/gs12_basurto_merged.tsv"), sep = "\t")
fwrite(rbind(cbind(part = "CAF12 primary/sensitivity", pr), cbind(part = "other readouts", sr), fill = TRUE),
       file.path(RES, "bulk/gs12_basurto_pten_ihc_tests.tsv"), sep = "\t")
fwrite(meta, file.path(RES, "bulk/gs12_meta_with_ihc.tsv"), sep = "\t"); fwrite(pg, file.path(RES, "bulk/gs12_basurto_dfs.tsv"), sep = "\t")
options(width = 200)
cat("\n== CAF12 ~ PTEN IHC ==\n"); print(pr, digits = 3)
cat("\nCAF12 mean by H category (0 / 1-50 / >50):\n"); print(d[, .(n = .N, CAF12 = round(mean(CAF12), 2)), by = Hcat][order(Hcat)])
cat("\n== other readouts (loss vs presence + Gleason) ==\n"); print(sr[order(p)], digits = 3)
cat("\n== meta ==\n"); print(meta, digits = 3)
cat("\n== DFS ==\n"); print(pg, digits = 3)
```

### `scripts/st1_stroma_subcluster.R`

*45 lines.*


```r
#!/usr/bin/env Rscript
# Re-cluster stromal cells of the primary atlas: mesenchymal (Fibroblast + SMC_Pericyte) and endothelial, separately.
# Per compartment: HVGs (no MT/RP/HB), PCA, Harmony by sample, Leiden-free Louvain clustering at several resolutions, markers.
suppressPackageStartupMessages({ library(Seurat); library(harmony); library(data.table); library(ggplot2); library(patchwork) })
set.seed(1)
OUT <- "/mnt/raid5/martinliu/PRAD/data/proc/sc"; RES <- "/mnt/raid5/martinliu/PRAD/results/sc/stroma"; FIG <- "/mnt/raid5/martinliu/PRAD/figures/sc/stroma"
o <- readRDS(file.path(OUT, "sc5_primary_annotated.rds"))
comps <- list(mes = c("Fibroblast", "SMC_Pericyte"), endo = "Endothelial")
mk_genes <- list(
    mes = c("DCN", "LUM", "C7", "APOD", "CFD", "PTGDS", "SFRP4", "IGF1", "CXCL12", "PI16", "POSTN", "COL1A1", "COL3A1", "CTHRC1", "MMP11", "COL11A1", "FAP",
            "ACTA2", "MYH11", "CNN1", "DES", "ACTG2", "RGS5", "PDGFRB", "KCNJ8", "NOTCH3", "MCAM", "CCL2", "IL6", "CXCL2", "MKI67", "HSPA1A"),
    endo = c("PECAM1", "VWF", "SEMA3G", "GJA5", "HEY1", "EFNB2", "ACKR1", "SELP", "SELE", "CA4", "RGCC", "PLVAP", "ESM1", "APLN", "PGF", "KDR", "COL4A1",
             "PROX1", "LYVE1", "CCL21", "MKI67", "HSPA1A", "ACTA2", "RGS5"))
for (cp in names(comps)) {
    s <- subset(o, cells = colnames(o)[o$celltype_major %in% comps[[cp]] & !o$stress_cluster])
    s <- JoinLayers(s); s[["RNA"]] <- split(s[["RNA"]], f = s$sample)
    s <- NormalizeData(s, verbose = FALSE)
    s <- FindVariableFeatures(s, nfeatures = 2000, verbose = FALSE)
    VariableFeatures(s) <- setdiff(VariableFeatures(s), grep("^(MT-|RP[SL]|HB[AB])", VariableFeatures(s), value = TRUE))
    s <- ScaleData(s, verbose = FALSE); s <- RunPCA(s, npcs = 30, verbose = FALSE)
    s <- RunHarmony(s, "sample", verbose = FALSE)
    s <- RunUMAP(s, reduction = "harmony", dims = 1:20, verbose = FALSE)
    s <- FindNeighbors(s, reduction = "harmony", dims = 1:20, verbose = FALSE)
    for (r in c(0.2, 0.4, 0.8)) s <- FindClusters(s, resolution = r, verbose = FALSE)
    s <- JoinLayers(s)
    Idents(s) <- "RNA_snn_res.0.4"
    mk <- FindAllMarkers(s, only.pos = TRUE, min.pct = 0.2, logfc.threshold = 0.5, max.cells.per.ident = 1500, verbose = FALSE)
    fwrite(as.data.table(mk), file.path(RES, sprintf("st1_%s_markers_res0.4.tsv", cp)), sep = "\t")
    md <- as.data.table(s@meta.data, keep.rownames = "cell")
    summ <- md[, .(n = .N, n_samples = uniqueN(sample), pct_tumor = round(100 * mean(condition == "tumor"), 1),
                   pct_GSE181294 = round(100 * mean(dataset == "GSE181294"), 1), top_major = names(which.max(table(celltype_major))),
                   median_genes = median(nFeature_RNA)), by = .(cluster = RNA_snn_res.0.4)][order(as.integer(as.character(cluster)))]
    top <- as.data.table(mk)[, .(top_markers = paste(head(gene, 12), collapse = ",")), by = cluster]
    summ <- merge(summ, top, by = "cluster", all.x = TRUE)[order(as.integer(as.character(cluster)))]
    fwrite(summ, file.path(RES, sprintf("st1_%s_cluster_summary.tsv", cp)), sep = "\t")
    g <- intersect(mk_genes[[cp]], rownames(s))
    p <- (DimPlot(s, group.by = "RNA_snn_res.0.4", label = TRUE) + NoLegend()) + DimPlot(s, group.by = "dataset") + DimPlot(s, group.by = "condition")
    ggsave(file.path(FIG, sprintf("st1_%s_umap.png", cp)), p, width = 18, height = 5.5, dpi = 120)
    ggsave(file.path(FIG, sprintf("st1_%s_dotplot.png", cp)), DotPlot(s, features = g) + RotatedAxis(), width = 14, height = 6, dpi = 120)
    avg <- AverageExpression(s, features = g, group.by = "RNA_snn_res.0.4", layer = "data")$RNA
    fwrite(as.data.table(round(as.matrix(avg), 2), keep.rownames = "gene"), file.path(RES, sprintf("st1_%s_marker_avg.tsv", cp)), sep = "\t")
    saveRDS(s, file.path(OUT, sprintf("st1_%s.rds", cp)))
    options(width = 250); print(summ)
}
```

### `scripts/st2_stroma_abundance.R`

*41 lines.*


```r
#!/usr/bin/env Rscript
# Label stromal subclusters (st1, res 0.4) and test per-sample abundance shifts:
# paired tumour vs adjacent normal (GSE181294 + GSE193337, Wilcoxon signed-rank on within-compartment proportions)
# and high vs low grade among GSE181294 tumours.
suppressPackageStartupMessages({ library(Seurat); library(data.table) })
OUT <- "/mnt/raid5/martinliu/PRAD/data/proc/sc"; RES <- "/mnt/raid5/martinliu/PRAD/results/sc/stroma"
lab <- list(
    mes = c("0" = "vSMC", "1" = "Pericyte", "2" = "Fib_APOD", "3" = "SMC_stromal", "4" = "lowQ", "5" = "Myofib_CCL19",
            "6" = "Infl_CCL2_IL6", "7" = "Pericyte_HOPX", "8" = "lowQ", "9" = "Fib_PI16", "10" = "doublet_T", "11" = "Schwann"),
    endo = c("0" = "EC_lowgene_CCL14", "1" = "EC_venous_IL33", "2" = "EC_tip_ESM1", "3" = "EC_stress", "4" = "EC_arterial",
             "5" = "EC_capillary_CA4", "6" = "EC_activated_IRF1", "7" = "EC_venous_SELP", "8" = "lowQ", "9" = "EC_arterial_small", "10" = "EC_TXNIP"))
all <- list(); tests <- list()
for (cp in names(lab)) {
    s <- readRDS(file.path(OUT, sprintf("st1_%s.rds", cp)))
    s$subtype <- unname(lab[[cp]][as.character(s$RNA_snn_res.0.4)])
    saveRDS(s, file.path(OUT, sprintf("st1_%s.rds", cp)))
    md <- as.data.table(s@meta.data, keep.rownames = "cell")[!subtype %in% c("lowQ", "doublet_T", "Schwann")]
    all[[cp]] <- md[, .(cell, compartment_st = cp, subtype)]
    tot <- md[, .(n_tot = .N), by = .(sample, patient, dataset, condition, grade)]
    cnt <- dcast(md[, .N, by = .(sample, subtype)], sample ~ subtype, value.var = "N", fill = 0)
    pr <- merge(tot, melt(cnt, id.vars = "sample", variable.name = "subtype", value.name = "n"), by = "sample")[, prop := n / n_tot]
    pr <- pr[n_tot >= 30]
    fwrite(pr, file.path(RES, sprintf("st2_%s_sample_props.tsv", cp)), sep = "\t")
    pp <- dcast(pr[condition %in% c("tumor", "adjacent_normal")], patient + subtype ~ condition, value.var = "prop")[complete.cases(adjacent_normal, tumor)]
    t1 <- pp[, .(test = "tumor_vs_adjacent_normal", n_pairs = .N, median_normal = median(adjacent_normal), median_tumor = median(tumor),
                 median_diff = median(tumor - adjacent_normal), n_up = sum(tumor > adjacent_normal),
                 p = wilcox.test(tumor, adjacent_normal, paired = TRUE, exact = FALSE)$p.value), by = subtype]
    tg <- pr[dataset == "GSE181294" & condition == "tumor" & grade %in% c("LG", "HG")]
    if (!nrow(tg)) tg <- pr[dataset == "GSE181294" & condition == "tumor"]
    t2 <- tg[, .(test = "HG_vs_LG_tumour", n_pairs = paste0(sum(grepl("HG", sample)), "HG/", sum(grepl("LG", sample)), "LG"),
                 median_normal = median(prop[grepl("LG", sample)]), median_tumor = median(prop[grepl("HG", sample)]),
                 median_diff = median(prop[grepl("HG", sample)]) - median(prop[grepl("LG", sample)]), n_up = NA_integer_,
                 p = tryCatch(wilcox.test(prop[grepl("HG", sample)], prop[grepl("LG", sample)], exact = FALSE)$p.value, error = function(e) NA_real_)), by = subtype]
    tests[[cp]] <- rbind(t1, t2[, n_pairs := as.character(n_pairs)][, names(t1), with = FALSE][, n_pairs := n_pairs], fill = TRUE)[, compartment := cp]
}
fwrite(rbindlist(all), file.path(RES, "st2_stroma_subtype_labels.tsv"), sep = "\t")
tests <- rbindlist(lapply(tests, function(d) d[, n_pairs := as.character(n_pairs)]))
tests[, fdr := p.adjust(p, "BH"), by = test]
fwrite(tests, file.path(RES, "st2_abundance_tests.tsv"), sep = "\t")
options(width = 200); print(tests[order(test, compartment, p), .(compartment, test, subtype, n_pairs, med_N = round(median_normal, 3), med_T = round(median_tumor, 3), med_diff = round(median_diff, 3), n_up, p = signif(p, 2), fdr = signif(fdr, 2))])
```

### `scripts/st3_stroma_signature_bulk.R`

*97 lines.*


```r
#!/usr/bin/env Rscript
# Stromal subtype signatures (st1/st2) -> bulk scores -> BCR (discovery: TCGA, CamCaP, CPCGENE; + PRAD-FR composition-only)
# and first-line progression (YUHS). Scores are tested raw and adjusted for the subtype's parent compartment fraction
# (BayesPrism), so that an association reflects stromal state rather than stromal amount.
# Signature genes: within-compartment marker (avg_log2FC >= 1, pct.1 >= 0.3, p_adj < 0.01), and stromal-specific:
# parent-type mean CPM >= 4x the max over epithelial and immune types (gn1); top 25 by log2FC.
suppressPackageStartupMessages({ library(data.table); library(survival); library(metafor) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc/bulk"; RES <- "/mnt/raid5/martinliu/PRAD/results"
cpm <- fread(file.path(RES, "sc/gn1_mean_cpm_by_celltype.tsv.gz"))
nonstrom <- c("Luminal", "Malignant_luminal", "Basal", "Club", "T", "B", "NK", "Myeloid", "Mast", "Plasma")
cpm[, max_nonstrom := do.call(pmax, .SD), .SDcols = nonstrom]
parent <- c(vSMC = "SMC_Pericyte", Pericyte = "SMC_Pericyte", Pericyte_HOPX = "SMC_Pericyte", SMC_stromal = "SMC_Pericyte", Myofib_CCL19 = "SMC_Pericyte",
            Infl_CCL2_IL6 = "SMC_Pericyte", Fib_APOD = "Fibroblast", Fib_PI16 = "Fibroblast",
            EC_venous_IL33 = "Endothelial", EC_tip_ESM1 = "Endothelial", EC_arterial = "Endothelial", EC_capillary_CA4 = "Endothelial",
            EC_venous_SELP = "Endothelial", EC_activated_IRF1 = "Endothelial")
lab <- fread(file.path(RES, "sc/stroma/st2_stroma_subtype_labels.tsv"))
sigs <- list()
for (cp in c("mes", "endo")) {
    mk <- fread(file.path(RES, sprintf("sc/stroma/st1_%s_markers_res0.4.tsv", cp)))
    s <- readRDS(sprintf("/mnt/raid5/martinliu/PRAD/data/proc/sc/st1_%s.rds", cp))
    map <- unique(data.table(cluster = as.integer(as.character(s$RNA_snn_res.0.4)), subtype = s$subtype))
    mk <- merge(mk, map, by = "cluster")
    for (st in intersect(names(parent), map$subtype)) {
        m <- mk[subtype == st & avg_log2FC >= 1 & pct.1 >= 0.3 & p_val_adj < 0.01]
        m <- merge(m, cpm[, .(gene, par = get(parent[[st]]), all_strom = pmax(Fibroblast, SMC_Pericyte, Endothelial), max_nonstrom)], by = "gene")
        m <- m[all_strom >= 4 * max_nonstrom][order(-avg_log2FC)]
        sigs[[st]] <- head(m$gene, 25)
    }
}
sig_tab <- rbindlist(lapply(names(sigs), function(s) data.table(subtype = s, parent = parent[[s]], n = length(sigs[[s]]), genes = paste(sigs[[s]], collapse = ","))))
fwrite(sig_tab, file.path(RES, "sc/stroma/st3_signatures.tsv"), sep = "\t")
print(sig_tab[, .(subtype, n, genes = substr(genes, 1, 120))])
sigs <- sigs[lengths(sigs) >= 8]

int <- function(x) qnorm((rank(x, ties.method = "average") - 0.5) / length(x))
fr <- rbind(fread(file.path(RES, "deconv/dc2_fractions_all.tsv")), fread(file.path(RES, "deconv/dc3_fractions_YUHS.tsv"))[, Luminal_total := Luminal + Malignant_luminal], fill = TRUE)
fr[, Stroma := Fibroblast + SMC_Pericyte + Endothelial][, Immune := T + B + NK + Myeloid + Mast + Plasma]
fit_cox <- function(time, event, x, covs = NULL) {
    d <- data.table(time, event, x); if (!is.null(covs)) d <- cbind(d, covs)
    d <- d[complete.cases(d) & time > 0]; if (sum(d$event) < 5) return(NULL)
    f <- as.formula(paste("Surv(time, event) ~", paste(c("x", names(covs)), collapse = " + ")))
    s <- tryCatch(summary(coxph(f, data = d))$coefficients["x", ], error = function(e) NULL); if (is.null(s)) return(NULL)
    data.table(n = nrow(d), events = sum(d$event), logHR = s[["coef"]], se = s[["se(coef)"]], p = s[["Pr(>|z|)"]])
}
res <- list()
for (co in c("TCGA", "CamCaP", "CPCGENE", "PRADFR", "YUHS")) {
    o <- readRDS(file.path(P, paste0(co, ".rds"))); cl <- o$clin; ex <- o$expr[rowSums(is.na(o$expr)) == 0, ]
    if (co == "YUHS") ex <- ex[rowMeans(ex > 1) >= 0.2, ]
    f <- fr[cohort == co]; ids <- Reduce(intersect, list(cl$sample, colnames(ex), f$sample))
    cl <- cl[match(ids, sample)]; f <- f[match(ids, sample)]; ex <- ex[, ids]
    stopifnot(identical(cl$sample, f$sample), identical(colnames(ex), cl$sample))
    gz <- t(scale(t(ex)))
    if (co == "YUHS") {
        tt <- cl$prog_time_m; ee <- cl$prog_event
        clin <- cl[, .(gg3 = factor(fifelse(grade_group <= 3, "GG1-3", paste0("GG", grade_group))),
                       cT3 = factor(fifelse(cT %in% c("T1", "T2"), "T1-2", fifelse(cT == "Tx", NA_character_, cT))),
                       cN = factor(cN), cM = factor(cM), lpsa = log2(psa), therapy1 = factor(therapy1))]
    } else {
        tt <- cl$bcr_time_m; ee <- cl$bcr_event
        cl[, gg_cat := factor(fifelse(grade_group >= 4, "GG4-5", fifelse(grade_group == 3, "GG3", "GG1-2")))][, pT_cat := factor(pT)]
        cv <- c(if (cl[!is.na(bcr_event), mean(!is.na(gg_cat)) > 0.8]) "gg_cat", if (cl[!is.na(bcr_event), mean(!is.na(pT_cat)) > 0.8]) "pT_cat")
        clin <- if (length(cv)) cl[, ..cv] else NULL
    }
    for (st in names(sigs)) {
        g <- intersect(sigs[[st]], rownames(gz)); if (length(g) < 5) next
        x <- as.vector(scale(colMeans(gz[g, , drop = FALSE])))
        par_frac <- data.table(parent_frac = int(f[[parent[[st]]]]), stroma = int(f$Stroma))
        add <- function(m, r) if (!is.null(r)) res[[length(res) + 1]] <<- cbind(data.table(cohort = co, subtype = st, model = m, n_genes = length(g),
            rho_parent = cor(x, f[[parent[[st]]]], method = "spearman")), r)
        add("univariable", fit_cox(tt, ee, x))
        add("adj_stroma", fit_cox(tt, ee, x, par_frac))
        if (!is.null(clin)) { add("adj_clin", fit_cox(tt, ee, x, clin)); add("adj_stroma_clin", fit_cox(tt, ee, x, cbind(par_frac, clin))) }
    }
    # parent fractions alone, for reference
    for (pv in c("Fibroblast", "SMC_Pericyte", "Endothelial", "Stroma")) {
        x <- int(f[[pv]])
        res[[length(res) + 1]] <- cbind(data.table(cohort = co, subtype = paste0("FRACTION_", pv), model = "univariable", n_genes = NA_integer_, rho_parent = NA_real_), fit_cox(tt, ee, x))
        if (!is.null(clin)) res[[length(res) + 1]] <- cbind(data.table(cohort = co, subtype = paste0("FRACTION_", pv), model = "adj_clin", n_genes = NA_integer_, rho_parent = NA_real_), fit_cox(tt, ee, x, clin))
    }
}
res <- rbindlist(res)[, HR := exp(logHR)]
fwrite(res, file.path(RES, "bulk/st3_stroma_sig_cox.tsv"), sep = "\t")
disc <- c("TCGA", "CamCaP", "CPCGENE")
meta <- res[cohort %in% disc][, {
    m <- tryCatch(rma(yi = logHR, sei = se, method = "REML"), error = function(e) rma(yi = logHR, sei = se, method = "FE"))
    .(k = .N, HR = exp(m$b[1]), lo = exp(m$ci.lb), hi = exp(m$ci.ub), p = m$pval, I2 = m$I2)
}, by = .(subtype, model)]
fwrite(meta, file.path(RES, "bulk/st3_stroma_sig_meta_bcr.tsv"), sep = "\t")
options(width = 220)
out <- merge(dcast(meta, subtype ~ model, value.var = c("HR", "p")),
             dcast(res[cohort == "YUHS"], subtype ~ model, value.var = c("HR", "p")), by = "subtype", suffixes = c(".disc", ".YUHS"), all = TRUE)
num <- names(out)[sapply(out, is.numeric)]
out[, (num) := lapply(.SD, function(v) signif(v, 2)), .SDcols = num]
setcolorder(out, c("subtype", sort(setdiff(names(out), "subtype"))))
print(out)
print(res[model == "univariable" & !grepl("^FRACTION", subtype), .(rho_parent = round(mean(rho_parent), 2)), by = subtype])
```

### `scripts/st4_caf_score.R`

*87 lines.*


```r
#!/usr/bin/env Rscript
# CAF / ECM-remodelling program: (a) where it sits in the scRNA mesenchymal compartment, (b) prognosis in bulk.
# Pre-specified literature CAF genes (not derived from outcome): POSTN COL11A1 CTHRC1 MMP11 FAP COMP SULF1 INHBA THBS2 COL10A1 ASPN COL1A1.
# Bulk models: univariable; adj clinical; adj composition (Luminal_total, Fibroblast, SMC_Pericyte, Endothelial, Immune); adj both.
# Also the CAF-minus-normal-fibroblast polarity score (CAF z - Fib_APOD signature z).
suppressPackageStartupMessages({ library(Seurat); library(UCell); library(data.table); library(survival); library(metafor) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc"; RES <- "/mnt/raid5/martinliu/PRAD/results"
caf <- c("POSTN", "COL11A1", "CTHRC1", "MMP11", "FAP", "COMP", "SULF1", "INHBA", "THBS2", "COL10A1", "ASPN", "COL1A1")
apod <- strsplit(fread(file.path(RES, "sc/stroma/st3_signatures.tsv"))[subtype == "Fib_APOD", genes], ",")[[1]]

## (a) scRNA: CAF UCell score in mesenchymal cells; per-sample share of CAF-high fibroblasts (> 95th pct of fibroblasts in healthy prostates)
s <- readRDS(file.path(P, "sc/st1_mes.rds"))
s <- AddModuleScore_UCell(s, features = list(CAF = caf), name = "")
md <- as.data.table(s@meta.data, keep.rownames = "cell")[!subtype %in% c("lowQ", "doublet_T", "Schwann")]
thr <- md[subtype %in% c("Fib_APOD", "Fib_PI16") & condition == "healthy", quantile(CAF, 0.95)]
md[, caf_high := CAF > thr]
cat("CAF UCell by subtype x condition (mean):\n"); print(dcast(md[, .(m = round(mean(CAF), 3)), by = .(subtype, condition)], subtype ~ condition, value.var = "m"))
fibs <- md[subtype %in% c("Fib_APOD", "Fib_PI16")]
ps <- fibs[, .(n = .N, frac_caf_high = mean(caf_high)), by = .(sample, patient, condition, grade, dataset)][n >= 10]
pp <- dcast(ps[condition %in% c("tumor", "adjacent_normal")], patient ~ condition, value.var = "frac_caf_high")[complete.cases(adjacent_normal, tumor)]
cat(sprintf("\nCAF-high share of fibroblasts: threshold %.3f; paired tumour vs adjacent normal (n = %d): median %.3f vs %.3f, n_up %d, p = %.2g\n",
    thr, nrow(pp), median(pp$tumor), median(pp$adjacent_normal), sum(pp$tumor > pp$adjacent_normal), wilcox.test(pp$tumor, pp$adjacent_normal, paired = TRUE, exact = FALSE)$p.value))
cat("by condition:\n"); print(ps[, .(n_samples = .N, median = round(median(frac_caf_high), 3), mean = round(mean(frac_caf_high), 3)), by = condition])
fwrite(ps, file.path(RES, "sc/stroma/st4_caf_high_share_by_sample.tsv"), sep = "\t")
dg <- FindMarkers(JoinLayers(s), ident.1 = md[subtype %in% c("Fib_APOD", "Fib_PI16") & caf_high, cell], ident.2 = md[subtype %in% c("Fib_APOD", "Fib_PI16") & !caf_high, cell],
                  only.pos = TRUE, logfc.threshold = 0.5, min.pct = 0.2, verbose = FALSE)
fwrite(as.data.table(dg, keep.rownames = "gene"), file.path(RES, "sc/stroma/st4_caf_high_vs_other_fib_markers.tsv"), sep = "\t")
cat("CAF-high fibroblast top markers: ", paste(head(rownames(dg), 30), collapse = ", "), "\n")

## (b) bulk prognosis
int <- function(x) qnorm((rank(x, ties.method = "average") - 0.5) / length(x))
fr <- rbind(fread(file.path(RES, "deconv/dc2_fractions_all.tsv")), fread(file.path(RES, "deconv/dc3_fractions_YUHS.tsv"))[, Luminal_total := Luminal + Malignant_luminal], fill = TRUE)
fr[, Immune := T + B + NK + Myeloid + Mast + Plasma]
comp <- c("Luminal_total", "Fibroblast", "SMC_Pericyte", "Endothelial", "Immune")
fit_cox <- function(time, event, x, covs = NULL) {
    d <- data.table(time, event, x); if (!is.null(covs)) d <- cbind(d, covs)
    d <- d[complete.cases(d) & time > 0]; if (sum(d$event) < 5) return(NULL)
    f <- as.formula(paste("Surv(time, event) ~", paste(c("x", names(covs)), collapse = " + ")))
    s <- tryCatch(summary(coxph(f, data = d))$coefficients["x", ], error = function(e) NULL); if (is.null(s)) return(NULL)
    data.table(n = nrow(d), events = sum(d$event), logHR = s[["coef"]], se = s[["se(coef)"]], p = s[["Pr(>|z|)"]])
}
res <- list(); scores <- list()
for (co in c("TCGA", "CamCaP", "CPCGENE", "PRADFR", "YUHS")) {
    o <- readRDS(file.path(P, "bulk", paste0(co, ".rds"))); cl <- o$clin; ex <- o$expr[rowSums(is.na(o$expr)) == 0, ]
    if (co == "YUHS") ex <- ex[rowMeans(ex > 1) >= 0.2, ]
    f <- fr[cohort == co]; ids <- Reduce(intersect, list(cl$sample, colnames(ex), f$sample))
    cl <- cl[match(ids, sample)]; f <- f[match(ids, sample)]; ex <- ex[, ids]
    stopifnot(identical(cl$sample, f$sample), identical(colnames(ex), cl$sample))
    gz <- t(scale(t(ex))); gz <- gz[is.finite(rowSums(gz)), ]
    sc <- function(g) as.vector(scale(colMeans(gz[intersect(g, rownames(gz)), , drop = FALSE])))
    feats <- list(CAF = sc(caf), FIB_APOD = sc(apod)); feats$CAF_minus_APOD <- as.vector(scale(feats$CAF - feats$FIB_APOD))
    scores[[co]] <- data.table(sample = ids, cohort = co, as.data.table(feats), Fibroblast = f$Fibroblast)
    cv_comp <- as.data.table(lapply(f[, ..comp], int))
    if (co == "YUHS") {
        tt <- cl$prog_time_m; ee <- cl$prog_event
        clin <- cl[, .(gg3 = factor(fifelse(grade_group <= 3, "GG1-3", paste0("GG", grade_group))),
                       cT3 = factor(fifelse(cT %in% c("T1", "T2"), "T1-2", fifelse(cT == "Tx", NA_character_, cT))),
                       cN = factor(cN), cM = factor(cM), lpsa = log2(psa), therapy1 = factor(therapy1))]
    } else {
        tt <- cl$bcr_time_m; ee <- cl$bcr_event
        cl[, gg_cat := factor(fifelse(grade_group >= 4, "GG4-5", fifelse(grade_group == 3, "GG3", "GG1-2")))][, pT_cat := factor(pT)]
        cv <- c(if (cl[!is.na(bcr_event), mean(!is.na(gg_cat)) > 0.8]) "gg_cat", if (cl[!is.na(bcr_event), mean(!is.na(pT_cat)) > 0.8]) "pT_cat")
        clin <- if (length(cv)) cl[, ..cv] else NULL
    }
    eps <- list(main = list(tt, ee))
    if (co == "TCGA") eps$PFI <- list(cl$pfi_time_m, cl$pfi_event)
    for (ep in names(eps)) for (ft in names(feats)) {
        add <- function(m, r) if (!is.null(r)) res[[length(res) + 1]] <<- cbind(data.table(cohort = co, endpoint = if (ep == "PFI") "PFI" else if (co == "YUHS") "progression" else "BCR", feature = ft, model = m), r)
        x <- feats[[ft]]; t0 <- eps[[ep]][[1]]; e0 <- eps[[ep]][[2]]
        add("univariable", fit_cox(t0, e0, x)); add("adj_comp", fit_cox(t0, e0, x, cv_comp))
        if (!is.null(clin)) { add("adj_clin", fit_cox(t0, e0, x, clin)); add("adj_comp_clin", fit_cox(t0, e0, x, cbind(cv_comp, clin))) }
    }
    message(sprintf("%s: CAF genes present %d/%d; rho(CAF, Fibroblast fraction) = %.2f; rho(CAF, GG) = %.2f", co, sum(caf %in% rownames(gz)), length(caf),
        cor(feats$CAF, f$Fibroblast, method = "spearman"), if (sum(!is.na(cl$grade_group)) > 10) cor(feats$CAF, cl$grade_group, method = "spearman", use = "complete.obs") else NA))
}
res <- rbindlist(res)[, HR := exp(logHR)]
fwrite(res, file.path(RES, "bulk/st4_caf_cox.tsv"), sep = "\t")
fwrite(rbindlist(scores), file.path(RES, "bulk/st4_caf_scores.tsv"), sep = "\t")
meta <- res[endpoint == "BCR" & cohort %in% c("TCGA", "CamCaP", "CPCGENE")][, {
    m <- tryCatch(rma(yi = logHR, sei = se, method = "REML"), error = function(e) rma(yi = logHR, sei = se, method = "FE"))
    .(k = .N, events = sum(events), HR = exp(m$b[1]), lo = exp(m$ci.lb), hi = exp(m$ci.ub), p = m$pval, I2 = m$I2, same_dir = max(sum(logHR > 0), sum(logHR < 0)))
}, by = .(feature, model)]
fwrite(meta, file.path(RES, "bulk/st4_caf_meta_bcr.tsv"), sep = "\t")
options(width = 200)
cat("\n== discovery BCR meta (TCGA, CamCaP, CPCGENE) ==\n"); print(meta[order(feature, model)], digits = 2)
cat("\n== per cohort ==\n"); print(res[, .(cohort, endpoint, feature, model, n, events, HR = round(HR, 2), p = signif(p, 2))][order(cohort, endpoint, feature, model)], nrows = 200)
```

### `scripts/st5_gse244267_caf.py`

*38 lines.*


```python
"""GSE244267 human prostate stroma (9 patients, tumour vs normal regions): independent check of the CAF program.
Uses the author's log-normalised .raw matrix (30,631 genes). Scores (scanpy score_genes) for CAF genes and the
Fib_APOD / SMC_stromal / Pericyte signatures from st3; fibroblasts = cells whose Fib_APOD score is the top of the
three lineage scores. CAF-high = CAF score > 95th percentile of fibroblasts in normal regions (per patient-pooled).
Per patient: share of CAF-high among fibroblasts, tumour vs normal (paired Wilcoxon)."""
import sys
import numpy as np, pandas as pd, scanpy as sc, anndata as ad
from scipy.stats import wilcoxon
f, sigf, out = sys.argv[1:4]
a = ad.read_h5ad(f)
b = ad.AnnData(X=a.raw.X, obs=a.obs[["condition", "tn", "erg", "_scvi_batch", "cluster", "n_genes"]].copy(), var=pd.DataFrame(index=a.raw.var_names))
b.obs["patient"] = "P" + b.obs["_scvi_batch"].astype(str)
b.obs["region"] = np.where(b.obs["condition"] == "tumor", "tumor", np.where(b.obs["condition"].isin(["normal", "near_normal"]), "normal", "other"))
caf = ["POSTN", "COL11A1", "CTHRC1", "MMP11", "FAP", "COMP", "SULF1", "INHBA", "THBS2", "COL10A1", "ASPN", "COL1A1"]
sig = pd.read_csv(sigf, sep="\t").set_index("subtype")["genes"].str.split(",")
sets = {"CAF": caf, "Fib_APOD": sig["Fib_APOD"], "SMC_stromal": sig["SMC_stromal"], "Pericyte": sig["Pericyte"], "EC": ["PECAM1", "VWF", "CDH5", "CLDN5", "EGFL7", "RAMP2"]}
for k, g in sets.items():
    g = [x for x in g if x in b.var_names]
    sc.tl.score_genes(b, g, score_name=k, random_state=0)
lin = b.obs[["Fib_APOD", "SMC_stromal", "Pericyte", "EC"]]
b.obs["lineage"] = lin.idxmax(axis=1).where(lin.max(axis=1) > 0, "unassigned")
print(pd.crosstab(b.obs["cluster"], b.obs["lineage"]))
print(b.obs.groupby(["lineage", "region"], observed=True)["CAF"].mean().unstack().round(3))
fib = b.obs[b.obs["lineage"] == "Fib_APOD"].copy()
thr = fib.loc[fib["region"] == "normal", "CAF"].quantile(0.95)
fib["caf_high"] = fib["CAF"] > thr
ps = fib[fib["region"].isin(["tumor", "normal"])].groupby(["patient", "region"], observed=True).agg(n=("CAF", "size"), share=("caf_high", "mean"), mean_caf=("CAF", "mean")).reset_index()
ps = ps[ps["n"] >= 10]
pw = ps.pivot(index="patient", columns="region", values=["share", "mean_caf"]).dropna()
print(ps.to_string())
for v in ["share", "mean_caf"]:
    t, n = pw[(v, "tumor")], pw[(v, "normal")]
    print(f"{v}: paired n = {len(pw)}, median tumour {t.median():.3f} vs normal {n.median():.3f}, n_up {(t > n).sum()}, Wilcoxon p = {wilcoxon(t, n).pvalue:.3g}")
# composition of the whole stroma per patient: fibroblast share tumour vs normal
cp = b.obs[b.obs["region"].isin(["tumor", "normal"])].groupby(["patient", "region"], observed=True)["lineage"].value_counts(normalize=True).unstack().fillna(0)
print(cp.round(3).to_string())
ps.to_csv(out, sep="\t", index=False)
```

### `scripts/st6_caf_validation.R`

*67 lines.*


```r
#!/usr/bin/env Rscript
# Locked validation of the 12-gene CAF score (st4, unchanged) in independent cohorts not used for any choice so far:
# MSKCC (RP, BCR), Moffitt (RP, BCR), Belfast (biopsy before RT + ADT; BCR and metastasis).
# Clinical adjustment: RP cohorts GG (1-2 / 3 / 4-5) + pT; Belfast biopsy Gleason (<=6 / 7 / >=8) + cT + log2 PSA.
# Comparators: Hallmark EMT ssGSEA and the Fib_APOD signature. Pooled random-effects meta of all external validation
# cohorts (these three + YUHS) for the clinically adjusted model.
suppressPackageStartupMessages({ library(data.table); library(survival); library(metafor); library(GSVA); library(msigdbr) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc/bulk"; RES <- "/mnt/raid5/martinliu/PRAD/results"
caf <- c("POSTN", "COL11A1", "CTHRC1", "MMP11", "FAP", "COMP", "SULF1", "INHBA", "THBS2", "COL10A1", "ASPN", "COL1A1")
apod <- strsplit(fread(file.path(RES, "sc/stroma/st3_signatures.tsv"))[subtype == "Fib_APOD", genes], ",")[[1]]
emt <- msigdbr(species = "Homo sapiens", collection = "H")
emt <- emt$gene_symbol[emt$gs_name == "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]
fit_cox <- function(time, event, x, covs = NULL) {
    d <- data.table(time, event, x); if (!is.null(covs)) d <- cbind(d, covs)
    d <- d[complete.cases(d) & time > 0]; if (sum(d$event) < 5) return(NULL)
    f <- as.formula(paste("Surv(time, event) ~", paste(c("x", names(covs)), collapse = " + ")))
    s <- tryCatch(summary(coxph(f, data = d))$coefficients["x", ], error = function(e) NULL); if (is.null(s)) return(NULL)
    data.table(n = nrow(d), events = sum(d$event), logHR = s[["coef"]], se = s[["se(coef)"]], p = s[["Pr(>|z|)"]])
}
res <- list()
for (co in c("MSKCC", "Moffitt", "Belfast")) {
    o <- readRDS(file.path(P, paste0(co, ".rds"))); cl <- o$clin; ex <- o$expr[rowSums(is.na(o$expr)) == 0, ]
    if (co == "Moffitt") ex <- ex[rowMeans(ex > 1) >= 0.2, ]
    stopifnot(identical(colnames(ex), cl$sample))
    gz <- t(scale(t(ex))); gz <- gz[is.finite(rowSums(gz)), ]
    sc <- function(g) as.vector(scale(colMeans(gz[intersect(g, rownames(gz)), , drop = FALSE])))
    es <- gsva(ssgseaParam(ex, list(EMT = intersect(emt, rownames(ex))), normalize = TRUE), verbose = FALSE)
    feats <- list(CAF = sc(caf), FIB_APOD = sc(apod), EMT = as.vector(scale(es[1, ])))
    message(sprintf("%s: CAF genes present %d/12; n = %d", co, sum(caf %in% rownames(gz)), ncol(ex)))
    if (co == "Belfast") {
        clin <- cl[, .(gleason_cat, cT = factor(cT), lpsa = log2(psa))]
        eps <- list(BCR = c("bcr_time_m", "bcr_event"), MET = c("met_time_m", "met_event"))
    } else {
        clin <- cl[, .(gg_cat = factor(fifelse(grade_group >= 4, "GG4-5", fifelse(grade_group == 3, "GG3", "GG1-2"))), pT_cat = factor(pT))]
        eps <- list(BCR = c("bcr_time_m", "bcr_event"))
    }
    for (ep in names(eps)) for (ft in names(feats)) {
        tt <- cl[[eps[[ep]][1]]]; ee <- cl[[eps[[ep]][2]]]
        for (m in c("univariable", "adj_clin")) {
            r <- fit_cox(tt, ee, feats[[ft]], if (m == "adj_clin") clin else NULL)
            if (!is.null(r)) res[[length(res) + 1]] <- cbind(data.table(cohort = co, endpoint = ep, feature = ft, model = m), r)
        }
        if (ft == "CAF") {   # CAF together with EMT
            r <- fit_cox(tt, ee, feats$CAF, cbind(clin, emt = feats$EMT))
            if (!is.null(r)) res[[length(res) + 1]] <- cbind(data.table(cohort = co, endpoint = ep, feature = "CAF", model = "adj_clin_EMT"), r)
        }
    }
}
res <- rbindlist(res)[, HR := exp(logHR)]
y <- fread(file.path(RES, "bulk/st4_caf_cox.tsv"))[cohort == "YUHS" & feature == "CAF" & model %in% c("univariable", "adj_clin")]
y[, endpoint := "progression"]
fwrite(res, file.path(RES, "bulk/st6_caf_validation_cox.tsv"), sep = "\t")
options(width = 200)
print(res[, .(cohort, endpoint, feature, model, n, events, HR = round(HR, 2), lo = round(exp(logHR - 1.96 * se), 2), hi = round(exp(logHR + 1.96 * se), 2), p = signif(p, 2))][order(cohort, endpoint, feature, model)], nrows = 100)
pool <- rbind(res[feature == "CAF" & endpoint == "BCR", .(cohort, model, logHR, se, events)], y[, .(cohort, model, logHR, se, events)])
pm <- rbindlist(lapply(split(pool, by = "model"), function(d) {
    m <- rma(yi = d$logHR, sei = d$se, method = "REML")
    data.table(model = d$model[1], k = nrow(d), cohorts = paste(d$cohort, collapse = ","), events = sum(d$events), HR = exp(m$b[1]), lo = exp(m$ci.lb), hi = exp(m$ci.ub), p = m$pval, I2 = m$I2)
}))
cat("\n== pooled external validation (MSKCC, Moffitt, Belfast BCR, YUHS progression) ==\n"); print(pm, digits = 3)
fwrite(pm, file.path(RES, "bulk/st6_caf_validation_meta.tsv"), sep = "\t")
## sensitivity: Moffitt without the expression filter (filter leaves 7/12 CAF genes in this FFPE RNA-seq set)
o <- readRDS(file.path(P, "Moffitt.rds")); ex <- o$expr; gz <- t(scale(t(ex[apply(ex, 1, sd) > 0, ]))); g <- intersect(caf, rownames(gz))
x <- as.vector(scale(colMeans(gz[g, ]))); cl <- o$clin
cv <- cl[, .(gg_cat = factor(fifelse(grade_group >= 4, "GG4-5", fifelse(grade_group == 3, "GG3", "GG1-2"))), pT_cat = factor(pT))]
cat("\nMoffitt sensitivity, all", length(g), "CAF genes:\n"); print(rbind(univariable = fit_cox(cl$bcr_time_m, cl$bcr_event, x), adj_clin = fit_cox(cl$bcr_time_m, cl$bcr_event, x, cv))[, HR := exp(logHR)], digits = 3)
```

### `scripts/st7_incremental_value.R`

*85 lines.*


```r
#!/usr/bin/env Rscript
# Incremental prognostic value over an extended clinical model (CAPRA-S components available per cohort) and head-to-head
# comparison with published / generic stromal scores, in all 7 cohorts.
# Clinical models: TCGA GG + pT + R status + pN; CamCaP / CPCGENE GG + pT + log2 PSA; MSKCC GG + pT; Moffitt GG + pT + log2 PSA + margin;
#   Belfast biopsy Gleason + cT + log2 PSA + age; YUHS GG + cT + cN + cM + log2 PSA + first-line therapy.
# Scores: CAF12 (locked); ZHANG3 = mean z of INHBA, FAP, ITGBL1 (Zhang et al. 2026, trained on GSE116918, unweighted here);
#   EMT = Hallmark EMT ssGSEA. Metrics: HR per SD in the clinical model, LRT p, Harrell C clinical vs clinical + score,
#   delta C with 500 bootstrap resamples (percentile CI). Covariates kept if > 80% complete among outcome-known patients; then complete cases.
suppressPackageStartupMessages({ library(data.table); library(survival); library(GSVA); library(msigdbr); library(metafor) })
set.seed(1)
P <- "/mnt/raid5/martinliu/PRAD/data/proc/bulk"; RES <- "/mnt/raid5/martinliu/PRAD/results"
sigs <- list(CAF12 = c("POSTN", "COL11A1", "CTHRC1", "MMP11", "FAP", "COMP", "SULF1", "INHBA", "THBS2", "COL10A1", "ASPN", "COL1A1"),
             ZHANG3 = c("INHBA", "FAP", "ITGBL1"))
hs <- msigdbr(species = "Homo sapiens", collection = "H"); emt <- hs$gene_symbol[hs$gs_name == "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]
tb <- fread("/mnt/raid5/martinliu/PRAD/data/raw/tcga/clinical/biotab_patient.tsv")
tb <- tb[, .(sample = bcr_patient_barcode, R = fifelse(residual_tumor %in% c("R1", "R2"), "R1+", fifelse(residual_tumor == "R0", "R0", NA_character_)),
             pN = fifelse(pathologic_N %in% c("N0", "N1"), pathologic_N, NA_character_))]
ggc <- function(g) factor(fifelse(g >= 4, "GG4-5", fifelse(g == 3, "GG3", "GG1-2")))
cohorts <- c("TCGA", "CamCaP", "CPCGENE", "MSKCC", "Moffitt", "Belfast", "YUHS")
out <- list(); boot_out <- list()
for (co in cohorts) {
    o <- readRDS(file.path(P, paste0(co, ".rds"))); cl <- o$clin; ex <- o$expr[rowSums(is.na(o$expr)) == 0, ]
    if (co %in% c("YUHS", "Moffitt")) ex <- ex[rowMeans(ex > 1) >= 0.2, ]
    ex <- ex[, cl$sample]
    gz <- t(scale(t(ex))); gz <- gz[is.finite(rowSums(gz)), ]
    sc <- lapply(sigs, function(g) as.vector(scale(colMeans(gz[intersect(g, rownames(gz)), , drop = FALSE]))))
    sc$EMT <- as.vector(scale(gsva(ssgseaParam(ex, list(EMT = intersect(emt, rownames(ex))), normalize = TRUE), verbose = FALSE)[1, ]))
    ngen <- c(sapply(sigs, function(g) length(intersect(g, rownames(gz)))), EMT = length(intersect(emt, rownames(ex))))
    if (co == "TCGA") { cl <- merge(cl, tb, by = "sample", all.x = TRUE, sort = FALSE); stopifnot(identical(cl$sample, colnames(ex))) }
    cv <- switch(co,
        TCGA = cl[, .(gg = ggc(grade_group), pT = factor(pT), R = factor(R), pN = factor(pN))],
        CamCaP = , CPCGENE = cl[, .(gg = ggc(grade_group), pT = factor(pT), lpsa = log2(psa + 0.1))],
        MSKCC = cl[, .(gg = ggc(grade_group), pT = factor(pT))],
        Moffitt = cl[, .(gg = ggc(grade_group), pT = factor(pT), lpsa = log2(psa + 0.1), margin = factor(margin))],
        Belfast = cl[, .(gl = gleason_cat, cT = factor(cT), lpsa = log2(psa), age)],
        YUHS = cl[, .(gg = factor(fifelse(grade_group <= 3, "GG1-3", paste0("GG", grade_group))),
                      cT = factor(fifelse(cT %in% c("T1", "T2"), "T1-2", fifelse(cT == "Tx", NA_character_, cT))), cN = factor(cN), cM = factor(cM),
                      lpsa = log2(psa), therapy1 = factor(therapy1))])
    if (co == "Moffitt") cv[, margin := factor(fifelse(margin %in% c("Positive", "Negative"), as.character(margin), NA_character_))]
    tt <- if (co == "YUHS") cl$prog_time_m else cl$bcr_time_m; ee <- if (co == "YUHS") cl$prog_event else cl$bcr_event
    # same rule as bk2/bk3: keep a covariate only if > 80% non-missing among patients with a known outcome
    known <- !is.na(ee) & !is.na(tt)
    cv <- cv[, names(cv)[sapply(cv, function(v) mean(!is.na(v[known])) > 0.8)], with = FALSE]
    d <- cbind(data.table(time = tt, event = ee), cv, as.data.table(sc))
    d <- d[complete.cases(d) & time > 0]
    d <- d[, lapply(.SD, function(v) if (is.factor(v)) droplevels(v) else v)]
    cvars <- names(cv)[sapply(d[, names(cv), with = FALSE], function(v) uniqueN(v) > 1)]
    f0 <- as.formula(paste("Surv(time, event) ~", paste(cvars, collapse = " + ")))
    m0 <- coxph(f0, data = d); c0 <- concordance(m0)$concordance
    for (s in names(sc)) {
        f1 <- update(f0, as.formula(paste(". ~ . +", s))); m1 <- coxph(f1, data = d)
        co1 <- summary(m1)$coefficients[s, ]
        lrt <- anova(m0, m1)$`Pr(>|Chi|)`[2]
        c1 <- concordance(m1)$concordance
        bs <- replicate(500, { i <- sample(nrow(d), replace = TRUE); db <- d[i]
            tryCatch(concordance(coxph(f1, data = db))$concordance - concordance(coxph(f0, data = db))$concordance, error = function(e) NA_real_) })
        out[[length(out) + 1]] <- data.table(cohort = co, score = s, n_genes = ngen[[s]], n = nrow(d), events = sum(d$event),
            clin_covariates = paste(cvars, collapse = "+"), HR = exp(co1[["coef"]]), lo = exp(co1[["coef"]] - 1.96 * co1[["se(coef)"]]),
            hi = exp(co1[["coef"]] + 1.96 * co1[["se(coef)"]]), logHR = co1[["coef"]], se = co1[["se(coef)"]], p_wald = co1[["Pr(>|z|)"]], p_lrt = lrt,
            C_clin = c0, C_clin_score = c1, dC = c1 - c0, dC_lo = quantile(bs, 0.025, na.rm = TRUE), dC_hi = quantile(bs, 0.975, na.rm = TRUE))
    }
    # CAF12 vs ZHANG3 head to head (both in the clinical model)
    mh <- coxph(update(f0, . ~ . + CAF12 + ZHANG3), data = d); sh <- summary(mh)$coefficients
    out[[length(out) + 1]] <- data.table(cohort = co, score = c("CAF12|with_ZHANG3", "ZHANG3|with_CAF12"), n_genes = NA, n = nrow(d), events = sum(d$event),
        clin_covariates = paste(cvars, collapse = "+"), HR = exp(sh[c("CAF12", "ZHANG3"), "coef"]), logHR = sh[c("CAF12", "ZHANG3"), "coef"],
        se = sh[c("CAF12", "ZHANG3"), "se(coef)"], p_wald = sh[c("CAF12", "ZHANG3"), "Pr(>|z|)"])
    message(co, ": n = ", nrow(d), ", events = ", sum(d$event), ", clinical C = ", round(c0, 3), " [", paste(cvars, collapse = "+"), "]")
}
res <- rbindlist(out, fill = TRUE)
fwrite(res, file.path(RES, "bulk/st7_incremental_value.tsv"), sep = "\t")
options(width = 220)
print(res[!grepl("\\|", score), .(cohort, score, n_genes, n, events, HR = round(HR, 2), p_lrt = signif(p_lrt, 2), C_clin = round(C_clin, 3),
      C_new = round(C_clin_score, 3), dC = round(dC, 3), dC_CI = sprintf("%.3f to %.3f", dC_lo, dC_hi))][order(score, cohort)], nrows = 50)
cat("\n== head-to-head CAF12 + ZHANG3 in the same clinical model ==\n")
print(res[grepl("\\|", score), .(cohort, score, HR = round(HR, 2), p = signif(p_wald, 2))], nrows = 30)
cat("\n== random-effects meta (clinical-model HR) ==\n")
grp <- list(all7 = cohorts, external_non_Belfast = c("MSKCC", "Moffitt", "YUHS"), external_all = c("MSKCC", "Moffitt", "Belfast", "YUHS"))
mt <- rbindlist(lapply(names(grp), function(gn) rbindlist(lapply(c("CAF12", "ZHANG3", "EMT", "CAF12|with_ZHANG3", "ZHANG3|with_CAF12"), function(s) {
    d <- res[score == s & cohort %in% grp[[gn]]]; m <- rma(yi = d$logHR, sei = d$se, method = "REML")
    data.table(set = gn, score = s, k = nrow(d), HR = exp(m$b[1]), lo = exp(m$ci.lb), hi = exp(m$ci.ub), p = m$pval, I2 = m$I2,
               mean_dC = if (s %in% c("CAF12", "ZHANG3", "EMT")) mean(d$dC) else NA_real_)
}))))
fwrite(mt, file.path(RES, "bulk/st7_incremental_meta.tsv"), sep = "\t")
print(mt, digits = 3)
```

### `scripts/st8_stockholm_validation.R`

*28 lines.*


```r
#!/usr/bin/env Rscript
# Locked validation of CAF12 (unchanged) in the Stockholm cohort (never used before); comparators ZHANG3 and Hallmark EMT as in st6/st7.
# Models: univariable; GG category + pT; GG + pT + margin + log2 PSA (extended clinical). Then update the pooled external meta (st6 + Stockholm).
suppressPackageStartupMessages({ library(data.table); library(survival); library(metafor); library(GSVA); library(msigdbr) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc/bulk"; RES <- "/mnt/raid5/martinliu/PRAD/results"
caf <- c("POSTN", "COL11A1", "CTHRC1", "MMP11", "FAP", "COMP", "SULF1", "INHBA", "THBS2", "COL10A1", "ASPN", "COL1A1"); zh <- c("INHBA", "FAP", "ITGBL1")
emt <- msigdbr(species = "Homo sapiens", collection = "H"); emt <- emt$gene_symbol[emt$gs_name == "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]
o <- readRDS(file.path(P, "Stockholm.rds")); ex <- o$expr[rowSums(is.na(o$expr)) == 0, ]; cl <- o$clin
message("expression range: ", paste(round(quantile(ex, c(0, .5, 1)), 2), collapse = " / "))
gz <- t(scale(t(ex))); gz <- gz[is.finite(rowSums(gz)), ]; sc <- function(g) as.vector(scale(colMeans(gz[intersect(g, rownames(gz)), , drop = FALSE])))
message("CAF genes present: ", sum(caf %in% rownames(gz)), "/12; ZHANG3 ", sum(zh %in% rownames(gz)), "/3")
cl[, `:=`(CAF = sc(caf), ZHANG3 = sc(zh), EMT = as.vector(scale(gsva(ssgseaParam(ex, list(EMT = intersect(emt, rownames(ex))), normalize = TRUE), verbose = FALSE)[1, ])),
          ggc = factor(fifelse(grade_group >= 4, "GG4-5", fifelse(grade_group == 3, "GG3", "GG1-2"))), pTc = factor(pT), lpsa = log2(psa + 0.1))]
fit <- function(x, covs) { d <- cl[complete.cases(cl[, c("bcr_time_m", "bcr_event", x, covs), with = FALSE])]
    s <- summary(coxph(as.formula(paste("Surv(bcr_time_m, bcr_event) ~", paste(c(x, covs), collapse = " + "))), data = d))$coefficients
    data.table(feature = x, n = nrow(d), events = sum(d$bcr_event), logHR = s[1, 1], se = s[1, 3], p = s[1, 5]) }
mods <- list(univariable = NULL, adj_clin = c("ggc", "pTc"), adj_ext = c("ggc", "pTc", "margin", "lpsa"))
res <- rbindlist(lapply(names(mods), function(m) rbindlist(lapply(c("CAF", "ZHANG3", "EMT"), function(x) cbind(model = m, fit(x, mods[[m]]))))))
res <- rbind(res, cbind(model = "adj_clin_ZHANG3", fit("CAF", c("ggc", "pTc", "ZHANG3"))), cbind(model = "adj_clin_EMT", fit("CAF", c("ggc", "pTc", "EMT"))))
res[, `:=`(cohort = "Stockholm", HR = exp(logHR))]
fwrite(res, file.path(RES, "bulk/st8_stockholm_cox.tsv"), sep = "\t"); fwrite(cl[, .(sample, CAF, ZHANG3, EMT)], file.path(RES, "bulk/st8_stockholm_scores.tsv"), sep = "\t")
options(width = 200); print(res[, .(model, feature, n, events, HR = round(HR, 2), lo = round(exp(logHR - 1.96 * se), 2), hi = round(exp(logHR + 1.96 * se), 2), p = signif(p, 2))])
v <- fread(file.path(RES, "bulk/st6_caf_validation_cox.tsv"))[feature == "CAF" & endpoint == "BCR" & model == "adj_clin", .(cohort, logHR, se)]
y <- fread(file.path(RES, "bulk/st4_caf_cox.tsv"))[cohort == "YUHS" & feature == "CAF" & model == "adj_clin", .(cohort, logHR, se)]
pool <- rbind(v, y, res[feature == "CAF" & model == "adj_clin", .(cohort, logHR, se)])
m <- rma(yi = pool$logHR, sei = pool$se, method = "REML")
cat(sprintf("\npooled external validation, clinically adjusted (%s): HR %.2f (%.2f-%.2f), p %.2g, I2 %.0f%%\n", paste(pool$cohort, collapse = ","), exp(m$b[1]), exp(m$ci.lb), exp(m$ci.ub), m$pval, m$I2))
```

### `scripts/sp2_pten_section_calls.R`

*31 lines.*


```r
#!/usr/bin/env Rscript
# Section-level PTEN status in GSE278936 Visium: spot counts are too sparse for PTEN (spot-level r(10q23 CNV, PTEN) ~ 0), so pool
# epithelial-rich spots (f_epi >= 0.5) per section into a pseudo-bulk.
#   PTEN_rel = log2 PTEN CPM minus mean log2 CPM of 50 expression-matched control genes (closest mean CPM in the BPH epithelial
#   pseudo-bulk, autosomes outside chr10), relative to the same quantity in BPH; removes depth and epithelial-content effects.
#   10q23 CNV = mean smoothed CNV over chr10 84-95 Mb (PTEN excluded) of the section's epithelial spots, vs chr10 control arms.
#   Also: depth (median UMI), fraction of epithelial spots with PTEN detected vs controls detected.
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc/spatial"; RES <- "/mnt/raid5/martinliu/PRAD/results/spatial"
x <- readRDS(file.path(P, "sp1_visium.rds")); cnt <- x$cnt; pos <- x$pos; cv <- readRDS(file.path(P, "sp1_cnv_smoothed.rds"))
ep <- pos[f_epi >= 0.5]
pb <- sapply(split(ep$spot, ep$section), function(s) Matrix::rowSums(cnt[, s, drop = FALSE])); pb <- t(t(pb) / colSums(pb)) * 1e6
bph <- grep("_BPH_", colnames(pb), value = TRUE); bref <- rowMeans(pb[, bph])
gp <- cv$genes; ctl_pool <- setdiff(gp[chr != 10, gene], "PTEN")
ctl <- ctl_pool[order(abs(log2(bref[ctl_pool] + 1) - log2(bref["PTEN"] + 1)))][1:50]
rel <- function(v) log2(v["PTEN"] + 0.5) - mean(log2(v[ctl] + 0.5))
r0 <- mean(sapply(bph, function(s) rel(pb[, s])))
det <- ep[, { m <- cnt[c("PTEN", ctl), spot, drop = FALSE] > 0; .(n_epi = .N, umi_med = median(umi), PTEN_det = mean(m[1, ]), ctl_det = mean(m[-1, ])) }, by = section]
S <- cv$S; i10 <- which(gp$chr == 10 & gp$start >= 84e6 & gp$start <= 95e6 & gp$gene != "PTEN"); ic <- which(gp$chr == 10 & (gp$start < 40e6 | gp$start > 100e6))
i8 <- which(gp$chr == 8 & gp$start >= 20e6 & gp$start <= 28e6)
cn <- ep[, .(cnv_10q23 = mean(S[i10, spot]), cnv_10ctrl = mean(S[ic, spot]), cnv_8p21 = mean(S[i8, spot]), malig = median(f_Malignant_luminal)), by = section]
out <- merge(merge(det, cn, by = "section"), data.table(section = colnames(pb), PTEN_cpm = pb["PTEN", ], PTEN_rel = sapply(colnames(pb), function(s) rel(pb[, s])) - r0), by = "section")
out[, `:=`(group = fifelse(grepl("BPH", section), "BPH", "TRNA"), det_ratio = PTEN_det / ctl_det, cnv_10q23_local = cnv_10q23 - cnv_10ctrl)]
setorder(out, group, PTEN_rel); options(width = 200)
cat(sprintf("control genes: %d, BPH PTEN CPM %.1f, control mean CPM %.1f\n", length(ctl), bref["PTEN"], mean(bref[ctl])))
print(out[, .(section, group, n_epi, umi_med, malig = round(malig, 2), PTEN_cpm = round(PTEN_cpm, 1), PTEN_rel = round(PTEN_rel, 2), det_ratio = round(det_ratio, 2),
              cnv_10q23 = round(cnv_10q23, 3), local = round(cnv_10q23_local, 3), cnv_8p21 = round(cnv_8p21, 3))])
tr <- out[group == "TRNA"]; cat(sprintf("\nTRNA: cor(PTEN_rel, 10q23 local CNV) = %.2f (Spearman %.2f, p %.2g)\n", cor(tr$PTEN_rel, tr$cnv_10q23_local),
    cor(tr$PTEN_rel, tr$cnv_10q23_local, method = "spearman"), cor.test(tr$PTEN_rel, tr$cnv_10q23_local, method = "spearman", exact = FALSE)$p.value))
fwrite(out, file.path(RES, "sp2_pten_section_calls.tsv"), sep = "\t")
```

### `scripts/sp3_rctd.R`

*32 lines.*


```r
#!/usr/bin/env Rscript
# RCTD (spacexr, full mode) deconvolution of the GSE278936 Visium spots (sp1 QC'd spots), replacing the sp1 NNLS as primary.
# Reference: sc5 primary scRNA (celltype_major) with Fibroblast / SMC_Pericyte replaced by st1 mesenchymal subtypes
#   (vSMC, Pericyte, Pericyte_HOPX, SMC_stromal, Myofib_CCL19, Infl_CCL2_IL6, Fib_APOD, Fib_PI16); lowQ / doublet / Schwann / pDC dropped.
#   Up to 1500 cells per type (random), types with >= 50 cells. One RCTD run per section.
suppressPackageStartupMessages({ library(spacexr); library(Seurat); library(Matrix); library(data.table) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc"; RES <- "/mnt/raid5/martinliu/PRAD/results/spatial"; set.seed(3)
o <- readRDS(file.path(P, "sc/sc5_primary_annotated.rds")); m <- readRDS(file.path(P, "sc/st1_mes.rds"))
ct <- setNames(as.character(o$celltype_major), colnames(o)); ct[colnames(m)] <- as.character(m$subtype)
ct <- ct[!ct %in% c("lowQ", "doublet_T", "Schwann", "pDC")]; ct <- ct[ct %in% names(which(table(ct) >= 50))]
cells <- unlist(lapply(split(names(ct), ct), function(v) if (length(v) > 1500) sample(v, 1500) else v))
rc <- GetAssayData(o, assay = "RNA", layer = "counts")[, cells]; rm(o, m); gc()
ref <- Reference(rc, factor(ct[cells]), colSums(rc))
cat("reference types:", paste(levels(factor(ct[cells])), collapse = ", "), "\n")
x <- readRDS(file.path(P, "spatial/sp1_visium.rds")); cnt <- x$cnt; pos <- x$pos
res <- list()
for (s in unique(pos$section)) {
    p <- pos[section == s]; coords <- data.frame(x = p$px, y = -p$py, row.names = p$spot)
    puck <- SpatialRNA(coords, cnt[, p$spot], colSums(cnt[, p$spot]))
    r <- create.RCTD(puck, ref, max_cores = 20, UMI_min = 500, CELL_MIN_INSTANCE = 25)
    r <- run.RCTD(r, doublet_mode = "full")
    w <- as.matrix(normalize_weights(r@results$weights)); res[[s]] <- data.table(spot = rownames(w), w)
    cat(sprintf("%s: %d spots\n", s, nrow(w)))
}
W <- rbindlist(res, fill = TRUE); for (j in names(W)[-1]) set(W, which(is.na(W[[j]])), j, 0)
setnames(W, -1, paste0("r_", names(W)[-1])); fwrite(W, file.path(RES, "sp3_rctd_weights.tsv.gz"), sep = "\t")
pw <- merge(pos[, .(spot, section, group, f_epi, f_SMC, f_Fib_APOD, f_Myeloid)], W, by = "spot")
pw[, `:=`(r_epi = r_Luminal + r_Malignant_luminal + r_Basal + r_Club, r_SMC = r_vSMC + r_SMC_stromal)]
cat("\nagreement RCTD vs NNLS (Pearson over spots):\n")
print(pw[, .(epi = cor(r_epi, f_epi), SMC = cor(r_SMC, f_SMC), Fib_APOD = cor(r_Fib_APOD, f_Fib_APOD), Myeloid = cor(r_Myeloid, f_Myeloid))])
print(pw[, lapply(.SD, function(v) round(median(v), 3)), by = group, .SDcols = patterns("^r_")])
```

### `scripts/sp4_pten_stroma_spatial.R`

*66 lines.*


```r
#!/usr/bin/env Rscript
# Tissue-level test of the bulk finding (PTEN loss -> CAF-high, SMC-low stroma) in GSE278936 treatment-naive Visium sections.
# Tumour spots: RCTD epithelial weight >= 0.4 and malignant share of epithelium >= 0.5. Stroma spots: epithelial weight < 0.3.
# Tiles: square tiles of ~600 um (6 spot pitches, 100 um centre-to-centre = 267 full-res px at 55 um / 147 px). A tile is kept with
#   >= 15 tumour spots; its tumour pseudo-bulk gives PTEN_rel (as sp2: log2 PTEN CPM minus 50 expression-matched autosomal non-chr10
#   control genes, relative to BPH epithelium) and 10q23 local CNV (sp1 smoothed CNV, chr10 84-95 Mb minus chr10 control arms).
#   Tile stroma = stroma spots within the tile or within 1.5 pitches of any of its tumour spots (>= 5 needed): mean CAF12 z, SMC weight
#   (vSMC + SMC_stromal), Fib_APOD weight, myeloid weight, TAM_SPP1 z; tile tumour AR z.
# Tests
#   (a) section level (one value per section; patient-level n = number of TRNA sections): Spearman of PTEN_rel with stroma readouts.
#   (b) tile level within sections: lmer(readout ~ PTEN_rel + stroma epithelial contamination + (1 | section)); Wald z, normal p.
#       PTEN_rel is centred within section so (b) is a pure within-patient contrast.
#   (c) dichotomous: tiles with PTEN_rel <= -1 (about half) and 10q23 local CNV < 0 vs the rest, same mixed model.
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(lme4) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc/spatial"; RES <- "/mnt/raid5/martinliu/PRAD/results/spatial"
x <- readRDS(file.path(P, "sp1_visium.rds")); cnt <- x$cnt; pos <- x$pos; cv <- readRDS(file.path(P, "sp1_cnv_smoothed.rds"))
W <- fread(file.path(RES, "sp3_rctd_weights.tsv.gz")); pos <- merge(pos, W, by = "spot")
pos[, `:=`(r_epi = r_Luminal + r_Malignant_luminal + r_Basal + r_Club, r_SMC = r_vSMC + r_SMC_stromal)]
pos[, malig_share := fifelse(r_epi > 0, r_Malignant_luminal / r_epi, 0)]
pos[, cls := fifelse(r_epi >= 0.4 & malig_share >= 0.5, "tumour", fifelse(r_epi < 0.3, "stroma", "other"))]
cat("spot classes (TRNA):\n"); print(pos[group == "TRNA", .N, by = cls])

## PTEN_rel machinery (as sp2)
ep <- pos[f_epi >= 0.5]; bph <- ep[group == "BPH", spot]
bref <- Matrix::rowSums(cnt[, bph]); bref <- bref / sum(bref) * 1e6
gp <- cv$genes; pool <- setdiff(gp[chr != 10, gene], "PTEN")
ctl <- pool[order(abs(log2(bref[pool] + 1) - log2(bref["PTEN"] + 1)))][1:50]
relv <- function(v) log2(v["PTEN"] / sum(v) * 1e6 + 0.5) - mean(log2(v[ctl] / sum(v) * 1e6 + 0.5))
r0 <- relv(c(Matrix::rowSums(cnt[c("PTEN", ctl), bph]), other = sum(cnt[, bph]) - sum(cnt[c("PTEN", ctl), bph])))
S <- cv$S; i10 <- which(gp$chr == 10 & gp$start >= 84e6 & gp$start <= 95e6 & gp$gene != "PTEN"); ic <- which(gp$chr == 10 & (gp$start < 40e6 | gp$start > 100e6))
pb_rel <- function(sp) { v <- Matrix::rowSums(cnt[c("PTEN", ctl), sp, drop = FALSE]); v <- c(v, other = sum(cnt[, sp]) - sum(v)); relv(v) - r0 }

## tiles
pitch <- 267; tile <- 6 * pitch
tr <- pos[group == "TRNA"]; tr[, tile_id := paste(section, floor(px / tile), floor(py / tile), sep = ":")]
tiles <- tr[cls == "tumour", .N, by = .(section, tile_id)][N >= 15]
cat(sprintf("tiles with >= 15 tumour spots: %d in %d sections\n", nrow(tiles), uniqueN(tiles$section)))
tt <- rbindlist(lapply(seq_len(nrow(tiles)), function(k) { s <- tiles$section[k]; id <- tiles$tile_id[k]
    tu <- tr[tile_id == id & cls == "tumour"]; st <- tr[section == s & cls == "stroma"]
    dmin <- sapply(seq_len(nrow(st)), function(i) min(sqrt((st$px[i] - tu$px)^2 + (st$py[i] - tu$py)^2)))
    near <- st[st$tile_id == id | dmin <= 1.5 * pitch]
    if (nrow(near) < 5) return(NULL)
    data.table(section = s, tile_id = id, n_tum = nrow(tu), n_str = nrow(near), PTEN_rel = pb_rel(tu$spot),
               cnv_local = mean(S[i10, tu$spot]) - mean(S[ic, tu$spot]), AR_tum = mean(tu$AR_z), malig_tum = mean(tu$r_Malignant_luminal),
               CAF12 = mean(near$CAF12_z), SMC = mean(near$r_SMC), Fib_APOD = mean(near$r_Fib_APOD), Myeloid = mean(near$r_Myeloid),
               TAM_SPP1 = mean(near$TAM_SPP1_z), str_epi = mean(near$r_epi)) }))
fwrite(tt, file.path(RES, "sp4_tiles.tsv"), sep = "\t")
cat(sprintf("tiles analysed: %d (sections %d); cor(tile PTEN_rel, 10q23 local CNV) = %.2f\n", nrow(tt), uniqueN(tt$section), cor(tt$PTEN_rel, tt$cnv_local)))
ro <- c("CAF12", "SMC", "Fib_APOD", "Myeloid", "TAM_SPP1", "AR_tum")

## (a) section level
sc <- fread(file.path(RES, "sp2_pten_section_calls.tsv"))[group == "TRNA", .(section, PTEN_rel_sec = PTEN_rel, local_sec = cnv_10q23_local)]
sl <- merge(tt[, c(lapply(.SD, function(v) weighted.mean(v, n_tum)), n_tiles = .N), by = section, .SDcols = ro], sc, by = "section")
a <- rbindlist(lapply(ro, function(r) { t <- cor.test(sl$PTEN_rel_sec, sl[[r]], method = "spearman", exact = FALSE)
    data.table(level = "section", readout = r, n = nrow(sl), estimate = t$estimate, p = t$p.value) }))
## (b) within-section continuous, (c) dichotomous
tt[, PTEN_c := PTEN_rel - mean(PTEN_rel), by = section]; tt[, loss := as.integer(PTEN_rel <= -1 & cnv_local < 0)]
mm <- function(f, d, term) { fit <- lmer(f, d, REML = TRUE); s <- summary(fit)$coefficients; data.table(estimate = s[term, 1], se = s[term, 2], p = 2 * pnorm(-abs(s[term, 3]))) }
b <- rbindlist(lapply(ro, function(r) { d <- copy(tt)[, y := as.vector(scale(get(r)))]
    rbind(cbind(data.table(level = "tile_within (per unit PTEN_rel, SD of readout)", readout = r, n = nrow(d)), mm(y ~ PTEN_c + str_epi + (1 | section), d, "PTEN_c")),
          cbind(data.table(level = "tile_loss_vs_rest (SD of readout)", readout = r, n = nrow(d)), mm(y ~ loss + str_epi + (1 | section), d, "loss"))) }))
out <- rbind(a, b, fill = TRUE); fwrite(out, file.path(RES, "sp4_pten_stroma_tests.tsv"), sep = "\t")
options(width = 200); cat("\n== section-level values ==\n"); print(sl[order(PTEN_rel_sec)], digits = 2)
cat(sprintf("\nloss tiles: %d of %d, in %d sections\n", sum(tt$loss), nrow(tt), uniqueN(tt[loss == 1, section])))
cat("\n== tests (bulk prediction: PTEN loss -> CAF12 up, SMC down, AR down; i.e. negative association of PTEN_rel with CAF12) ==\n"); print(out, digits = 3)
```

### `scripts/sp5_pten_stroma_composition.R`

*45 lines.*


```r
#!/usr/bin/env Rscript
# sp4 v2: sp4 needed >= 5 pure-stroma spots (epithelial weight < 0.3) next to a tile and kept only 65 of 530 tumour tiles, because
# tumour areas are dense. Here stroma readouts come from RCTD composition of ALL spots in the tile plus a 1.5-pitch ring around its
# tumour spots, so mixed spots contribute their mesenchymal part:
#   SMC_share  = sum(vSMC + SMC_stromal) / sum(all mesenchymal weights)      (bulk prediction: lower with PTEN loss)
#   APOD_share = sum(Fib_APOD) / sum(mesenchymal)                              (bulk: no total-fibroblast increase)
#   CAF12_res  = CAF12 log-expression residual after lm(CAF12 ~ mesenchymal weight + epithelial weight) within section, tile mean
#                (CAF programme per unit mesenchyme; bulk prediction: higher)
#   Myeloid    = mean myeloid weight; TAM_SPP1_z; AR_tum = mean AR z of the tile's tumour spots (bulk: lower)
# Tile PTEN_rel / 10q23 CNV and the tests (section-level Spearman; within-section lmer, PTEN_rel centred by section; loss tiles
# PTEN_rel <= -1 with 10q23 local CNV < 0 vs rest) as in sp4. Sensitivity: loss defined by PTEN_rel <= -0.75 alone.
src <- readLines("/mnt/raid5/martinliu/PRAD/scripts/sp4_pten_stroma_spatial.R")
eval(parse(text = src[1:grep("^tiles <- tr\\[cls", src)]))
mesc <- c("r_vSMC", "r_SMC_stromal", "r_Pericyte", "r_Pericyte_HOPX", "r_Myofib_CCL19", "r_Infl_CCL2_IL6", "r_Fib_APOD", "r_Fib_PI16")
mesc <- intersect(mesc, names(tr)); tr[, r_mes := rowSums(.SD), .SDcols = mesc]
tr[, CAF12_res := resid(lm(CAF12 ~ r_mes + r_epi)), by = section]
tt <- rbindlist(lapply(seq_len(nrow(tiles)), function(k) { s <- tiles$section[k]; id <- tiles$tile_id[k]
    tu <- tr[tile_id == id & cls == "tumour"]; al <- tr[section == s]
    dmin <- sapply(seq_len(nrow(al)), function(i) min(sqrt((al$px[i] - tu$px)^2 + (al$py[i] - tu$py)^2)))
    nb <- al[al$tile_id == id | dmin <= 1.5 * pitch]; m <- sum(nb$r_mes); if (m < 2) return(NULL)
    data.table(section = s, tile_id = id, n_tum = nrow(tu), n_spots = nrow(nb), mes_weight = m, PTEN_rel = pb_rel(tu$spot),
               cnv_local = mean(S[i10, tu$spot]) - mean(S[ic, tu$spot]), AR_tum = mean(tu$AR_z),
               SMC_share = sum(nb$r_SMC) / m, APOD_share = sum(nb$r_Fib_APOD) / m, CAF12_res = mean(nb$CAF12_res),
               Myeloid = mean(nb$r_Myeloid), TAM_SPP1 = mean(nb$TAM_SPP1_z), nb_epi = mean(nb$r_epi)) }))
fwrite(tt, file.path(RES, "sp5_tiles.tsv"), sep = "\t")
cat(sprintf("tiles analysed: %d (sections %d); cor(tile PTEN_rel, 10q23 local CNV) = %.2f\n", nrow(tt), uniqueN(tt$section), cor(tt$PTEN_rel, tt$cnv_local)))
ro <- c("CAF12_res", "SMC_share", "APOD_share", "Myeloid", "TAM_SPP1", "AR_tum")
sc <- fread(file.path(RES, "sp2_pten_section_calls.tsv"))[group == "TRNA", .(section, PTEN_rel_sec = PTEN_rel, local_sec = cnv_10q23_local)]
sl <- merge(tt[, c(lapply(.SD, function(v) weighted.mean(v, n_tum)), n_tiles = .N), by = section, .SDcols = ro], sc, by = "section")
a <- rbindlist(lapply(ro, function(r) { t <- cor.test(sl$PTEN_rel_sec, sl[[r]], method = "spearman", exact = FALSE)
    data.table(level = "section (Spearman rho with PTEN_rel)", readout = r, n = nrow(sl), estimate = t$estimate, p = t$p.value) }))
tt[, PTEN_c := PTEN_rel - mean(PTEN_rel), by = section]
tt[, `:=`(loss = as.integer(PTEN_rel <= -1 & cnv_local < 0), loss2 = as.integer(PTEN_rel <= -0.75))]
mm <- function(f, d, term) { fit <- lmer(f, d, REML = TRUE); s <- summary(fit)$coefficients; data.table(estimate = s[term, 1], se = s[term, 2], p = 2 * pnorm(-abs(s[term, 3]))) }
b <- rbindlist(lapply(ro, function(r) { d <- copy(tt)[, y := as.vector(scale(get(r)))]
    rbind(cbind(data.table(level = "tile within-section (per log2 PTEN_rel)", readout = r, n = nrow(d)), mm(y ~ PTEN_c + nb_epi + (1 | section), d, "PTEN_c")),
          cbind(data.table(level = "tile loss (PTEN_rel<=-1 & CNV<0) vs rest", readout = r, n = nrow(d)), mm(y ~ loss + nb_epi + (1 | section), d, "loss")),
          cbind(data.table(level = "tile loss2 (PTEN_rel<=-0.75) vs rest", readout = r, n = nrow(d)), mm(y ~ loss2 + nb_epi + (1 | section), d, "loss2"))) }))
out <- rbind(a, b, fill = TRUE); fwrite(out, file.path(RES, "sp5_pten_stroma_tests.tsv"), sep = "\t")
options(width = 200); cat("\n== section-level values ==\n"); print(sl[order(PTEN_rel_sec)], digits = 2)
cat(sprintf("\nloss tiles: %d of %d in %d sections; loss2 tiles: %d in %d sections\n", sum(tt$loss), nrow(tt), uniqueN(tt[loss == 1, section]),
    sum(tt$loss2), uniqueN(tt[loss2 == 1, section])))
print(tt[, .(tiles = .N, loss = sum(loss), loss2 = sum(loss2), PTEN_rel_med = round(median(PTEN_rel), 2)), by = section][order(PTEN_rel_med)])
cat("\n== tests (bulk prediction: PTEN loss -> CAF12_res up, SMC_share down, AR down; PTEN_rel is high when PTEN is intact) ==\n"); print(out, digits = 3)
```

### `scripts/sp5b_sensitivity.R`

*30 lines.*


```r
#!/usr/bin/env Rscript
# Robustness of sp5 tile results: (1) per-section Spearman of tile PTEN_rel vs readouts and sign test across sections (tiles are
# spatially autocorrelated, so the lmer p values are optimistic); (2) lmer adding tumour-spot epithelial weight and malignant share;
# (3) loss-tile contrast without TRNA_4 (24 of 29 loss tiles).
suppressPackageStartupMessages({ library(data.table); library(lme4) })
RES <- "/mnt/raid5/martinliu/PRAD/results/spatial"
tt <- fread(file.path(RES, "sp5_tiles.tsv")); sp <- fread(file.path(RES, "sp1_spots.tsv.gz"))
W <- fread(file.path(RES, "sp3_rctd_weights.tsv.gz")); sp <- merge(sp[, .(spot, section, px, py)], W, by = "spot")
sp[, r_epi := r_Luminal + r_Malignant_luminal + r_Basal + r_Club][, msh := fifelse(r_epi > 0, r_Malignant_luminal / r_epi, 0)]
sp[, tile_id := paste(section, floor(px / (6 * 267)), floor(py / (6 * 267)), sep = ":")]
tu <- sp[r_epi >= 0.4 & msh >= 0.5, .(tum_epi = mean(r_epi), tum_malig = mean(r_Malignant_luminal)), by = tile_id]
tt <- merge(tt, tu, by = "tile_id"); tt[, PTEN_c := PTEN_rel - mean(PTEN_rel), by = section]
tt[, loss := as.integer(PTEN_rel <= -1 & cnv_local < 0)]
ro <- c("CAF12_res", "SMC_share", "APOD_share", "TAM_SPP1", "AR_tum")
ps <- tt[, { n <- .N; if (n < 8) NULL else c(n_tiles = n, lapply(.SD, function(v) cor(PTEN_rel, v, method = "spearman"))) }, by = section, .SDcols = ro]
options(width = 200); cat("== per-section Spearman (tile PTEN_rel vs readout), sections with >= 8 tiles ==\n"); print(ps, digits = 2)
st <- rbindlist(lapply(ro, function(r) { v <- ps[[r]]; data.table(readout = r, sections = length(v), negative = sum(v < 0), median_rho = median(v),
    sign_p = binom.test(sum(v < 0), length(v))$p.value, wilcox_p = wilcox.test(v)$p.value) }))
cat("\n== across sections (bulk prediction: CAF12_res negative, SMC_share positive, AR_tum positive) ==\n"); print(st, digits = 2)
mm <- function(f, d, term) { s <- summary(lmer(f, d))$coefficients; c(est = s[term, 1], p = 2 * pnorm(-abs(s[term, 3]))) }
adj <- rbindlist(lapply(ro, function(r) { d <- copy(tt)[, y := as.vector(scale(get(r)))]
    data.table(readout = r, t(mm(y ~ PTEN_c + nb_epi + tum_epi + tum_malig + (1 | section), d, "PTEN_c")),
               t(setNames(mm(y ~ loss + nb_epi + tum_epi + tum_malig + (1 | section), d[section != "GSM8557983_TRNA_4"], "loss"), c("loss_noT4_est", "loss_noT4_p")))) }))
cat(sprintf("\n== lmer adjusted for tumour epithelial weight + malignant share; loss contrast excluding TRNA_4 (%d loss tiles left) ==\n", tt[section != "GSM8557983_TRNA_4", sum(loss)]))
print(adj, digits = 3)
t4 <- tt[section == "GSM8557983_TRNA_4"]; cat("\n== TRNA_4 only: loss vs non-loss tiles (Wilcoxon) ==\n")
print(rbindlist(lapply(ro, function(r) data.table(readout = r, loss_med = median(t4[loss == 1][[r]]), rest_med = median(t4[loss == 0][[r]]),
    n = paste(sum(t4$loss), sum(1 - t4$loss), sep = "/"), p = wilcox.test(t4[loss == 1][[r]], t4[loss == 0][[r]])$p.value))), digits = 3)
fwrite(ps, file.path(RES, "sp5b_per_section_rho.tsv"), sep = "\t"); fwrite(adj, file.path(RES, "sp5b_adjusted.tsv"), sep = "\t")
```

### `scripts/sp5c_ar_purity.R`

*28 lines.*


```r
#!/usr/bin/env Rscript
# Is the spatial "low PTEN -> higher AR" (sp5, opposite to bulk) an epithelial-purity artefact? AR_z is z-scored over all spots of a
# section, so tumour spots with more epithelium score higher. Here, per tile: tumour-spot epithelial / malignant weight, and AR
# residualised on r_epi + r_Malignant_luminal within section (spot level) before averaging. Same lmer as sp5 (within-section PTEN_c).
suppressPackageStartupMessages({ library(data.table); library(lme4) })
RES <- "/mnt/raid5/martinliu/PRAD/results/spatial"
pos <- fread(file.path(RES, "sp1_spots.tsv.gz"), select = c("spot", "section", "group", "px", "py", "AR_z", "AR"))
pos <- merge(pos, fread(file.path(RES, "sp3_rctd_weights.tsv.gz")), by = "spot")
pos[, r_epi := r_Luminal + r_Malignant_luminal + r_Basal + r_Club][, malig_share := fifelse(r_epi > 0, r_Malignant_luminal / r_epi, 0)]
tr <- pos[group == "TRNA" & r_epi >= 0.4 & malig_share >= 0.5]; tile <- 6 * 267
tr[, tile_id := paste(section, floor(px / tile), floor(py / tile), sep = ":")]
tr[, AR_res := resid(lm(AR ~ r_epi + r_Malignant_luminal)), by = section]
tr[, AR_pure := fifelse(r_epi >= 0.7, AR, NA_real_)]
tt <- merge(fread(file.path(RES, "sp5_tiles.tsv"))[, .(section, tile_id, PTEN_rel, cnv_local, AR_tum)],
            tr[, .(epi_tum = mean(r_epi), malig_tum = mean(r_Malignant_luminal), AR_res = mean(AR_res), AR_pure = mean(AR_pure, na.rm = TRUE),
                   n_pure = sum(r_epi >= 0.7)), by = tile_id], by = "tile_id")
tt[, PTEN_c := PTEN_rel - mean(PTEN_rel), by = section]
cat(sprintf("tiles %d; within-section cor(PTEN_c, tumour epi weight) = %.2f, cor(PTEN_c, malignant weight) = %.2f\n", nrow(tt),
    cor(tt$PTEN_c, tt$epi_tum - ave(tt$epi_tum, tt$section)), cor(tt$PTEN_c, tt$malig_tum - ave(tt$malig_tum, tt$section))))
mm <- function(f, d) { s <- summary(lmer(f, d))$coefficients; data.table(estimate = s["PTEN_c", 1], se = s["PTEN_c", 2], p = 2 * pnorm(-abs(s["PTEN_c", 3]))) }
z <- function(v) as.vector(scale(v))
d2 <- tt[n_pure >= 5]
out <- rbind(cbind(model = "AR_tum (sp5)", n = nrow(tt), mm(z(AR_tum) ~ PTEN_c + (1 | section), tt)),
             cbind(model = "AR_tum + tumour epi + malignant weight", n = nrow(tt), mm(z(AR_tum) ~ PTEN_c + epi_tum + malig_tum + (1 | section), tt)),
             cbind(model = "AR residualised on epi/malignant at spot level", n = nrow(tt), mm(z(AR_res) ~ PTEN_c + (1 | section), tt)),
             cbind(model = "AR in near-pure tumour spots (epi >= 0.7, >= 5 per tile)", n = nrow(d2), mm(z(AR_pure) ~ PTEN_c + (1 | section), d2)))
print(out, digits = 3); fwrite(out, file.path(RES, "sp5c_ar_purity.tsv"), sep = "\t")
```

### `scripts/dc1_bayesprism_validate.R`

*59 lines.*


```r
#!/usr/bin/env Rscript
# BayesPrism reference from annotated primary scRNA; validate on pseudo-bulk of held-out data:
#  V1 cross-dataset: ref = GSE181294 + GSE157703, test = GSE193337 samples
#  V2 cross-patient: GSE181294 patients split in half; ref = half A + GSE193337, test = half B samples
suppressPackageStartupMessages({ library(Seurat); library(BayesPrism); library(data.table); library(Matrix) })
set.seed(1)
OUT <- "/mnt/raid5/martinliu/PRAD/data/proc"; RES <- "/mnt/raid5/martinliu/PRAD/results/deconv"
obj <- readRDS(file.path(OUT, "sc/sc5_primary_annotated.rds"))
ct <- obj$celltype_major; ct[ct == "pDC"] <- "Myeloid"   # pDC too rare for its own profile
obj$ct_ref <- ct
obj$cs_ref <- ifelse(obj$stress_cluster, paste0(ct, "_stress"), paste0(ct, "_", obj$RNA_snn_res.1))   # cell states
counts <- LayerData(obj, assay = "RNA", layer = "counts")
md <- as.data.table(obj@meta.data, keep.rownames = "cell")

make_ref <- function(cells, max_per_type = 1500) {
    d <- md[cell %in% cells]
    keep <- d[, .SD[sample(.N, min(.N, max_per_type))], by = ct_ref]$cell
    list(X = t(as.matrix(counts[, keep])), ct = md[match(keep, cell)]$ct_ref, cs = md[match(keep, cell)]$cs_ref)
}
pseudobulk <- function(samples) {
    d <- md[sample %in% samples]
    X <- vapply(samples, function(s) rowSums(counts[, d[sample == s]$cell, drop = FALSE]), numeric(nrow(counts)))
    truth <- dcast(d[, .N, by = .(sample, ct_ref)][, frac := N / sum(N), by = sample], sample ~ ct_ref, value.var = "frac", fill = 0)
    list(X = t(X), truth = truth)
}
run_bp <- function(ref, bulk_X, key) {
    bulk_X <- bulk_X[, intersect(colnames(bulk_X), colnames(ref$X)), drop = FALSE]
    refX <- cleanup.genes(ref$X, input.type = "count.matrix", species = "hs",
                          gene.group = c("Rb", "Mrp", "other_Rb", "chrM", "MALAT1", "chrX", "chrY"), exp.cells = 5)
    refX <- select.gene.type(refX, gene.type = "protein_coding")
    mk <- get.exp.stat(refX, cell.type.labels = ref$ct, cell.state.labels = ref$cs, pseudo.count = 0.1, cell.count.cutoff = 50, n.cores = 16)
    refX <- select.marker(refX, stat = mk, pval.max = 0.01, lfc.min = 0.1)
    pr <- new.prism(reference = refX, mixture = bulk_X, input.type = "count.matrix", cell.type.labels = ref$ct,
                    cell.state.labels = ref$cs, key = key, outlier.cut = 0.01, outlier.fraction = 0.1)
    bp <- run.prism(prism = pr, n.cores = 16)
    get.fraction(bp, which.theta = "final", state.or.type = "type")
}
evaluate <- function(est, truth, tag) {
    long_e <- melt(as.data.table(est, keep.rownames = "sample"), id.vars = "sample", variable.name = "cell_type", value.name = "est")
    long_t <- melt(truth, id.vars = "sample", variable.name = "cell_type", value.name = "truth")
    x <- merge(long_e, long_t, by = c("sample", "cell_type"), all = TRUE); x[is.na(truth), truth := 0]; x[is.na(est), est := 0]; x[, validation := tag]
    s <- x[, .(pearson_r = suppressWarnings(cor(est, truth)), spearman = suppressWarnings(cor(est, truth, method = "spearman")),
               rmse = sqrt(mean((est - truth)^2)), mean_truth = mean(truth), mean_est = mean(est)), by = .(validation, cell_type)]
    list(long = x, summ = s)
}
res <- list()
## V1
ref <- make_ref(md[dataset != "GSE193337"]$cell)
pb <- pseudobulk(unique(md[dataset == "GSE193337"]$sample))
res$V1 <- evaluate(run_bp(ref, pb$X, key = NULL), pb$truth, "V1_cross_dataset")
## V2
pts <- unique(md[dataset == "GSE181294"]$patient); half <- sample(pts, floor(length(pts) / 2))
ref <- make_ref(md[(dataset == "GSE181294" & patient %in% half) | dataset == "GSE193337"]$cell)
pb <- pseudobulk(unique(md[dataset == "GSE181294" & !patient %in% half]$sample))
res$V2 <- evaluate(run_bp(ref, pb$X, key = NULL), pb$truth, "V2_cross_patient")
fwrite(rbindlist(lapply(res, `[[`, "long")), file.path(RES, "dc1_validation_long.tsv"), sep = "\t")
s <- rbindlist(lapply(res, `[[`, "summ")); fwrite(s, file.path(RES, "dc1_validation_summary.tsv"), sep = "\t")
print(s[order(validation, -mean_truth)], digits = 3)
```

### `scripts/dc2_bayesprism_bulk.R`

*37 lines.*


```r
#!/usr/bin/env Rscript
# BayesPrism with the full annotated primary scRNA reference on the four bulk cohorts.
# RNA-seq: RSEM (TCGA) / DESeq2-normalized (PRAD-FR) values on linear scale; arrays (CamCaP, CPC-GENE): 2^log2 intensity.
suppressPackageStartupMessages({ library(Seurat); library(BayesPrism); library(data.table); library(Matrix) })
set.seed(1)
OUT <- "/mnt/raid5/martinliu/PRAD/data/proc"; RES <- "/mnt/raid5/martinliu/PRAD/results/deconv"
obj <- readRDS(file.path(OUT, "sc/sc5_primary_annotated.rds"))
ct <- obj$celltype_major; ct[ct == "pDC"] <- "Myeloid"
cs <- ifelse(obj$stress_cluster, paste0(ct, "_stress"), paste0(ct, "_", obj$RNA_snn_res.1))
md <- data.table(cell = colnames(obj), ct = ct, cs = cs)
keep <- md[, .SD[sample(.N, min(.N, 1500))], by = ct]$cell
counts <- LayerData(obj, assay = "RNA", layer = "counts")
refX <- t(as.matrix(counts[, keep])); ref_ct <- md[match(keep, cell)]$ct; ref_cs <- md[match(keep, cell)]$cs
refX <- cleanup.genes(refX, input.type = "count.matrix", species = "hs", gene.group = c("Rb", "Mrp", "other_Rb", "chrM", "MALAT1", "chrX", "chrY"), exp.cells = 5)
refX <- select.gene.type(refX, gene.type = "protein_coding")
mk <- get.exp.stat(refX, cell.type.labels = ref_ct, cell.state.labels = ref_cs, pseudo.count = 0.1, cell.count.cutoff = 50, n.cores = 16)
refX <- select.marker(refX, stat = mk, pval.max = 0.01, lfc.min = 0.1)
message("reference: ", nrow(refX), " cells x ", ncol(refX), " marker genes")
out <- list()
for (co in c("TCGA", "CamCaP", "CPCGENE", "PRADFR")) {
    o <- readRDS(file.path(OUT, "bulk", paste0(co, ".rds")))
    ex <- o$expr[rowSums(is.na(o$expr)) == 0, ]
    lin <- if (co %in% c("CamCaP", "CPCGENE")) 2^ex else 2^ex - 1
    g <- intersect(colnames(refX), rownames(lin))
    message(co, ": ", length(g), " / ", ncol(refX), " marker genes present")
    pr <- new.prism(reference = refX[, g], mixture = t(lin[g, ]), input.type = "count.matrix", cell.type.labels = ref_ct,
                    cell.state.labels = ref_cs, key = NULL, outlier.cut = 0.01, outlier.fraction = 0.1)
    bp <- run.prism(prism = pr, n.cores = 16)
    fr <- as.data.table(get.fraction(bp, which.theta = "final", state.or.type = "type"), keep.rownames = "sample")
    fr[, cohort := co]; out[[co]] <- fr
    fwrite(fr, file.path(RES, sprintf("dc2_fractions_%s.tsv", co)), sep = "\t")
}
fr <- rbindlist(out, fill = TRUE)
fr[, Luminal_total := Luminal + Malignant_luminal]
fwrite(fr, file.path(RES, "dc2_fractions_all.tsv"), sep = "\t")
print(fr[, lapply(.SD, function(v) round(median(v), 3)), by = cohort, .SDcols = setdiff(names(fr), c("sample", "cohort"))])
```

### `scripts/dc3_bayesprism_yuhs.R`

*37 lines.*


```r
#!/usr/bin/env Rscript
# BayesPrism (same reference build as dc2) on GSE297742 / YUHS diagnostic biopsies.
# Input: TPM on linear scale (2^x - 1 of the stored log2(TPM + 1)).
suppressPackageStartupMessages({ library(Seurat); library(BayesPrism); library(data.table); library(Matrix) })
set.seed(1)
OUT <- "/mnt/raid5/martinliu/PRAD/data/proc"; RES <- "/mnt/raid5/martinliu/PRAD/results/deconv"
obj <- readRDS(file.path(OUT, "sc/sc5_primary_annotated.rds"))
ct <- obj$celltype_major; ct[ct == "pDC"] <- "Myeloid"
cs <- ifelse(obj$stress_cluster, paste0(ct, "_stress"), paste0(ct, "_", obj$RNA_snn_res.1))
md <- data.table(cell = colnames(obj), ct = ct, cs = cs)
keep <- md[, .SD[sample(.N, min(.N, 1500))], by = ct]$cell
counts <- LayerData(obj, assay = "RNA", layer = "counts")
refX <- t(as.matrix(counts[, keep])); ref_ct <- md[match(keep, cell)]$ct; ref_cs <- md[match(keep, cell)]$cs
refX <- cleanup.genes(refX, input.type = "count.matrix", species = "hs", gene.group = c("Rb", "Mrp", "other_Rb", "chrM", "MALAT1", "chrX", "chrY"), exp.cells = 5)
refX <- select.gene.type(refX, gene.type = "protein_coding")
mk <- get.exp.stat(refX, cell.type.labels = ref_ct, cell.state.labels = ref_cs, pseudo.count = 0.1, cell.count.cutoff = 50, n.cores = 16)
refX <- select.marker(refX, stat = mk, pval.max = 0.01, lfc.min = 0.1)
message("reference: ", nrow(refX), " cells x ", ncol(refX), " marker genes")
out <- list()
for (co in "YUHS") {
    o <- readRDS(file.path(OUT, "bulk", paste0(co, ".rds")))
    ex <- o$expr[rowSums(is.na(o$expr)) == 0, ]
    lin <- if (co %in% c("CamCaP", "CPCGENE")) 2^ex else 2^ex - 1
    g <- intersect(colnames(refX), rownames(lin))
    message(co, ": ", length(g), " / ", ncol(refX), " marker genes present")
    pr <- new.prism(reference = refX[, g], mixture = t(lin[g, ]), input.type = "count.matrix", cell.type.labels = ref_ct,
                    cell.state.labels = ref_cs, key = NULL, outlier.cut = 0.01, outlier.fraction = 0.1)
    bp <- run.prism(prism = pr, n.cores = 16)
    fr <- as.data.table(get.fraction(bp, which.theta = "final", state.or.type = "type"), keep.rownames = "sample")
    fr[, cohort := co]; out[[co]] <- fr
    fwrite(fr, file.path(RES, sprintf("dc3_fractions_%s.tsv", co)), sep = "\t")
}
fr <- rbindlist(out, fill = TRUE)
fr[, Luminal_total := Luminal + Malignant_luminal]
fwrite(fr, file.path(RES, "dc3_fractions_YUHS_all.tsv"), sep = "\t")
print(fr[, lapply(.SD, function(v) round(median(v), 3)), by = cohort, .SDcols = setdiff(names(fr), c("sample", "cohort"))])
```

### `scripts/bk2_ssgsea_cox.R`

*57 lines.*


```r
#!/usr/bin/env Rscript
# ssGSEA (Hallmark) per cohort -> z-scored pathway activity; Cox (univariable and adjusted for grade group + pT)
# per cohort for BCR (TCGA also PFI); random-effects meta-analysis of BCR across cohorts.
suppressPackageStartupMessages({ library(data.table); library(GSVA); library(msigdbr); library(survival); library(metafor) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc/bulk"; RES <- "/mnt/raid5/martinliu/PRAD/results/bulk"
hs <- msigdbr(species = "Homo sapiens", collection = "H")
gsets <- split(hs$gene_symbol, hs$gs_name); names(gsets) <- sub("^HALLMARK_", "", names(gsets))
cohorts <- c("TCGA", "CamCaP", "CPCGENE", "PRADFR")
scores <- list(); cox <- list()
fit_cox <- function(time, event, x, covs = NULL) {
    d <- data.table(time, event, x); if (!is.null(covs)) d <- cbind(d, covs)
    d <- d[complete.cases(d) & time > 0]
    if (sum(d$event) < 5) return(NULL)
    f <- if (is.null(covs)) Surv(time, event) ~ x else as.formula(paste("Surv(time, event) ~ x +", paste(names(covs), collapse = " + ")))
    s <- tryCatch(summary(coxph(f, data = d))$coefficients["x", ], error = function(e) NULL)
    if (is.null(s)) return(NULL)
    data.table(n = nrow(d), events = sum(d$event), logHR = s[["coef"]], se = s[["se(coef)"]], p = s[["Pr(>|z|)"]])
}
for (co in cohorts) {
    o <- readRDS(file.path(P, paste0(co, ".rds")))
    ex <- o$expr[rowSums(is.na(o$expr)) == 0, ]
    gs <- lapply(gsets, intersect, rownames(ex))
    es <- gsva(ssgseaParam(ex, gs, minSize = 10, normalize = TRUE), verbose = FALSE)
    z <- t(scale(t(es)))
    scores[[co]] <- z
    cl <- o$clin
    cl[, gg_cat := factor(fifelse(grade_group >= 4, "GG4-5", fifelse(grade_group == 3, "GG3", "GG1-2")))]
    cl[, pT_cat := factor(pT)]
    # covariate coverage judged among patients with a known BCR outcome
    adj_vars <- c(if (cl[!is.na(bcr_event), mean(!is.na(gg_cat)) > 0.8]) "gg_cat", if (cl[!is.na(bcr_event), mean(!is.na(pT_cat)) > 0.8]) "pT_cat")
    ends <- list(BCR = c("bcr_time_m", "bcr_event")); if ("pfi_event" %in% names(cl)) ends$PFI <- c("pfi_time_m", "pfi_event")
    for (ep in names(ends)) for (pw in rownames(z)) {
        u <- fit_cox(cl[[ends[[ep]][1]]], cl[[ends[[ep]][2]]], z[pw, ])
        a <- if (length(adj_vars)) fit_cox(cl[[ends[[ep]][1]]], cl[[ends[[ep]][2]]], z[pw, ], cl[, ..adj_vars]) else NULL
        if (!is.null(u)) cox[[length(cox) + 1]] <- cbind(data.table(cohort = co, endpoint = ep, pathway = pw, model = "univariable"), u)
        if (!is.null(a)) cox[[length(cox) + 1]] <- cbind(data.table(cohort = co, endpoint = ep, pathway = pw, model = paste0("adj:", paste(adj_vars, collapse = "+"))), a)
    }
    message(co, ": ", ncol(z), " samples; adjusted for: ", paste(adj_vars, collapse = ", "))
}
saveRDS(scores, file.path(P, "bk2_ssgsea_hallmark_z.rds"))
cox <- rbindlist(cox); cox[, fdr := p.adjust(p, "BH"), by = .(cohort, endpoint, model)]
fwrite(cox, file.path(RES, "bk2_cox_per_cohort.tsv"), sep = "\t")

## random-effects meta-analysis of BCR (univariable and adjusted)
bcr <- cox[endpoint == "BCR"][, model_type := ifelse(model == "univariable", "univariable", "adjusted")]
meta <- rbindlist(lapply(split(bcr, by = c("pathway", "model_type")), function(d) {
    m <- rma(yi = d$logHR, sei = d$se, method = "REML")
    data.table(pathway = d$pathway[1], model_type = d$model_type[1], k = nrow(d), cohorts = paste(d$cohort, collapse = ","),
               total_events = sum(d$events), HR = exp(m$b[1]), lo = exp(m$ci.lb), hi = exp(m$ci.ub), p = m$pval, I2 = m$I2,
               n_same_dir = max(sum(d$logHR > 0), sum(d$logHR < 0)))
}))
meta[, fdr := p.adjust(p, "BH"), by = model_type]
fwrite(meta[order(model_type, p)], file.path(RES, "bk2_meta_bcr.tsv"), sep = "\t")
print(meta[model_type == "univariable"][order(p)][1:20], digits = 3)
print(meta[model_type == "adjusted"][order(p)][1:20], digits = 3)
tp <- cox[cohort == "TCGA" & endpoint == "PFI"][order(p)][1:15]; print(tp, digits = 3)
```

### `scripts/bk3_composition_cox.R`

*83 lines.*


```r
#!/usr/bin/env Rscript
# BayesPrism composition (dc2) vs BCR / PFI, and Hallmark pathway Cox re-tested with composition adjustment.
# Fractions are rank-inverse-normal transformed within cohort (several are near zero in most samples), HR per SD.
# Compartments: Luminal_total (Luminal + Malignant_luminal), Stroma (Fibroblast + SMC_Pericyte + Endothelial), Immune (T, B, NK, Myeloid, Mast, Plasma).
suppressPackageStartupMessages({ library(data.table); library(survival); library(metafor) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc/bulk"; RES <- "/mnt/raid5/martinliu/PRAD/results/bulk"
cohorts <- c("TCGA", "CamCaP", "CPCGENE", "PRADFR")
fr <- fread("/mnt/raid5/martinliu/PRAD/results/deconv/dc2_fractions_all.tsv")
fr[, Stroma := Fibroblast + SMC_Pericyte + Endothelial][, Immune := T + B + NK + Myeloid + Mast + Plasma][, Basal_club := Basal + Club]
comp_vars <- c("Luminal_total", "Stroma", "Immune", "Basal_club", "Endothelial", "Fibroblast", "SMC_Pericyte", "T", "Myeloid", "B")
adj_comp <- c("Luminal_total", "Stroma", "Immune")
scores <- readRDS(file.path(P, "bk2_ssgsea_hallmark_z.rds"))
int <- function(x) qnorm((rank(x, ties.method = "average") - 0.5) / length(x))
fit_cox <- function(time, event, x, covs = NULL) {
    d <- data.table(time, event, x); if (!is.null(covs)) d <- cbind(d, covs)
    d <- d[complete.cases(d) & time > 0]
    if (sum(d$event) < 5) return(NULL)
    f <- if (is.null(covs)) Surv(time, event) ~ x else as.formula(paste("Surv(time, event) ~ x +", paste(names(covs), collapse = " + ")))
    s <- tryCatch(summary(coxph(f, data = d))$coefficients["x", ], error = function(e) NULL)
    if (is.null(s)) return(NULL)
    data.table(n = nrow(d), events = sum(d$event), logHR = s[["coef"]], se = s[["se(coef)"]], p = s[["Pr(>|z|)"]])
}
res <- list(); cors <- list()
for (co in cohorts) {
    cl <- readRDS(file.path(P, paste0(co, ".rds")))$clin
    z <- scores[[co]]
    f <- fr[cohort == co]
    ids <- Reduce(intersect, list(cl$sample, colnames(z), f$sample))
    cl <- cl[match(ids, sample)]; z <- z[, ids]; f <- f[match(ids, sample)]
    stopifnot(identical(cl$sample, f$sample), identical(colnames(z), cl$sample))
    cv <- as.data.table(lapply(f[, ..comp_vars], int))
    cl[, gg_cat := factor(fifelse(grade_group >= 4, "GG4-5", fifelse(grade_group == 3, "GG3", "GG1-2")))][, pT_cat := factor(pT)]
    clin_vars <- c(if (cl[!is.na(bcr_event), mean(!is.na(gg_cat)) > 0.8]) "gg_cat", if (cl[!is.na(bcr_event), mean(!is.na(pT_cat)) > 0.8]) "pT_cat")
    # composition vs grade group (Spearman), to see whether composition tracks grade
    gg <- cl$grade_group
    cors[[co]] <- data.table(cohort = co, var = comp_vars, rho_gg = sapply(comp_vars, function(v) if (sum(!is.na(gg)) < 10) NA_real_ else cor(cv[[v]], gg, method = "spearman", use = "complete.obs")),
                             median_fraction = sapply(comp_vars, function(v) median(f[[v]])))
    ends <- list(BCR = c("bcr_time_m", "bcr_event")); if ("pfi_event" %in% names(cl)) ends$PFI <- c("pfi_time_m", "pfi_event")
    for (ep in names(ends)) {
        tt <- cl[[ends[[ep]][1]]]; ee <- cl[[ends[[ep]][2]]]
        add <- function(type, feat, model, r) if (!is.null(r)) res[[length(res) + 1]] <<- cbind(data.table(cohort = co, endpoint = ep, type = type, feature = feat, model = model), r)
        for (v in comp_vars) {
            add("composition", v, "univariable", fit_cox(tt, ee, cv[[v]]))
            if (length(clin_vars)) add("composition", v, "adj_clin", fit_cox(tt, ee, cv[[v]], cl[, ..clin_vars]))
        }
        for (pw in rownames(z)) {
            add("pathway", pw, "univariable", fit_cox(tt, ee, z[pw, ]))
            add("pathway", pw, "adj_comp", fit_cox(tt, ee, z[pw, ], cv[, ..adj_comp]))
            if (length(clin_vars)) {
                add("pathway", pw, "adj_clin", fit_cox(tt, ee, z[pw, ], cl[, ..clin_vars]))
                add("pathway", pw, "adj_comp_clin", fit_cox(tt, ee, z[pw, ], cbind(cv[, ..adj_comp], cl[, ..clin_vars])))
            }
        }
    }
    message(co, ": n = ", length(ids), "; clinical covariates: ", paste(clin_vars, collapse = ", "))
}
res <- rbindlist(res); res[, fdr := p.adjust(p, "BH"), by = .(cohort, endpoint, type, model)]
fwrite(res, file.path(RES, "bk3_cox_per_cohort.tsv"), sep = "\t")
fwrite(rbindlist(cors), file.path(RES, "bk3_composition_vs_grade.tsv"), sep = "\t")

meta <- rbindlist(lapply(split(res[endpoint == "BCR"], by = c("type", "feature", "model")), function(d) {
    if (nrow(d) < 2) return(NULL)
    m <- rma(yi = d$logHR, sei = d$se, method = "REML")
    data.table(type = d$type[1], feature = d$feature[1], model = d$model[1], k = nrow(d), total_events = sum(d$events),
               HR = exp(m$b[1]), lo = exp(m$ci.lb), hi = exp(m$ci.ub), p = m$pval, I2 = m$I2, n_same_dir = max(sum(d$logHR > 0), sum(d$logHR < 0)))
}))
meta[, fdr := p.adjust(p, "BH"), by = .(type, model)]
fwrite(meta[order(type, model, p)], file.path(RES, "bk3_meta_bcr.tsv"), sep = "\t")

options(width = 200)
print(rbindlist(cors)[, .(cohort, var, rho_gg = round(rho_gg, 2), med = signif(median_fraction, 2))][, dcast(.SD, var ~ cohort, value.var = "rho_gg")])
print(meta[type == "composition"][order(model, p)], digits = 3)
print(res[type == "composition" & endpoint == "PFI"][order(model, p)], digits = 3)
focus <- c("XENOBIOTIC_METABOLISM", "FATTY_ACID_METABOLISM", "BILE_ACID_METABOLISM", "ESTROGEN_RESPONSE_EARLY", "ESTROGEN_RESPONSE_LATE",
           "ADIPOGENESIS", "ANDROGEN_RESPONSE", "PROTEIN_SECRETION", "ANGIOGENESIS", "MITOTIC_SPINDLE", "E2F_TARGETS", "G2M_CHECKPOINT", "MYC_TARGETS_V1")
pm <- meta[type == "pathway" & feature %in% focus]
print(dcast(pm, feature ~ model, value.var = "HR")[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])
print(dcast(pm, feature ~ model, value.var = "p")[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 2) else x)])
print(meta[type == "pathway" & model == "adj_comp"][order(p)][1:12], digits = 3)
print(meta[type == "pathway" & model == "adj_comp_clin"][order(p)][1:12], digits = 3)
tp <- res[cohort == "TCGA" & endpoint == "PFI" & type == "pathway" & feature %in% focus]
print(dcast(tp, feature ~ model, value.var = "p")[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 2) else x)])
```

### `scripts/bk4_build_yuhs.R`

*28 lines.*


```r
#!/usr/bin/env Rscript
# GSE297742 (Yonsei, diagnostic biopsies, M0 + M1) -> data/proc/bulk/YUHS.rds, list(expr = log2(TPM + 1), clin).
# Ten patients with two cores are averaged to one profile.
# Endpoint: progression on first-line therapy (1st_Follow_Up_Period, months). Therapy grouped into ADT / ARPi / Chemo.
suppressPackageStartupMessages(library(data.table))
S <- "/mnt/raid5/martinliu/PRAD/data/raw/geo/GSE297742/suppl"
ex <- fread(file.path(S, "GSE297742_YUHS_TPM_EXPR_Biopsy_processed.csv.gz"))
g <- ex$gene_name; m <- as.matrix(ex[, -1]); rownames(m) <- g
message("genes: ", nrow(m), "; duplicated symbols: ", sum(duplicated(g)))
m <- m[!duplicated(g) & !is.na(g) & g != "", ]
cl <- fread(file.path(S, "GSE297742_clinical_metadata.csv.gz"))
stopifnot(setequal(cl$Sample_Name, colnames(m)))
# 10 patients have two biopsy cores with identical clinical rows: average TPM per patient, keep the first core's ID
pid <- cl$patient_id[match(colnames(m), cl$Sample_Name)]
m <- sapply(split(seq_along(pid), pid), function(i) rowMeans(m[, i, drop = FALSE]))
cl <- cl[!duplicated(patient_id)]; colnames(m) <- cl$Sample_Name[match(colnames(m), cl$patient_id)]
tx <- tolower(cl$`1st_Type_of_therapy`)
clin <- data.table(sample = cl$Sample_Name, cohort = "YUHS", age = as.numeric(cl$Age_at_Dx),
    gleason_sum = cl$Gleason_Score_Biopsy, grade_group = cl$Gleason_Group_Biopsy,
    cT = cl$Clinical_stage_T_Group, cN = cl$Clinical_stage_N, cM = cl$Clinical_stage_M, psa = as.numeric(cl$PSA_Numeric),
    therapy1 = fcase(grepl("docetaxel", tx), "Chemo", grepl("abiraterone|enzalutamide", tx), "ARPi", grepl("adt", tx), "ADT", default = NA_character_),
    prog_time_m = cl$`1st_Follow_Up_Period`, prog_event = cl$`1st_Progression_(0=No/1=Yes)`,
    author_subtype = cl$Molecular_Subtype, author_arpi_sens = cl$ARPi_Sensitivity)
m <- m[, clin$sample]
saveRDS(list(expr = log2(m + 1), clin = clin), "/mnt/raid5/martinliu/PRAD/data/proc/bulk/YUHS.rds")
print(summary(clin[, .(prog_time_m, psa, age)]))
print(clin[, .N, by = .(therapy1, cM, prog_event)][order(therapy1, cM, prog_event)])
```

### `scripts/bk6_build_eururol.R`

*19 lines.*


```r
#!/usr/bin/env Rscript
# EurUrol 2017 (SMMU, 65 RP, WGS + RNA-seq; cBioPortal prad_eururol_2017) as a bulk cohort object with DNA PTEN status.
# expr: log2(FPKM + 1), genes with FPKM > 1 in >= 20% of samples. No outcome data. PTEN_loss = GISTIC <= -1 or non-silent mutation.
suppressPackageStartupMessages(library(data.table))
eu <- "/mnt/raid5/martinliu/PRAD/data/raw/cbioportal/prad_eururol_2017"
fp <- fread(file.path(eu, "data_mrna_seq_fpkm.txt")); fp <- fp[!duplicated(Hugo_Symbol) & Hugo_Symbol != ""]
ex <- log2(as.matrix(fp[, -(1:2)]) + 1); rownames(ex) <- fp$Hugo_Symbol; ex <- ex[rowMeans(ex > 1) >= 0.2, ]
l <- readLines(file.path(eu, "data_clinical_patient.txt")); cl <- fread(text = l[!grepl("^#", l)])
cl[, gs := sapply(strsplit(GLEASON_SCORE, "\\+"), function(z) sum(as.numeric(z)))][, pp := as.numeric(sub("\\+.*", "", GLEASON_SCORE))]
cl[, grade_group := fifelse(gs <= 6, 1, fifelse(gs == 7 & pp == 3, 2, fifelse(gs == 7, 3, fifelse(gs == 8, 4, 5))))]
cn <- fread(file.path(eu, "data_cna.txt"))[Hugo_Symbol == "PTEN"]; cn <- data.table(sample = names(cn)[-(1:2)], lvl = unlist(cn[, -(1:2)]))
mu <- fread(file.path(eu, "data_mutations.txt"), select = c("Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode"))
mu <- mu[Hugo_Symbol == "PTEN" & !Variant_Classification %in% c("Silent", "Intron", "3'UTR", "5'UTR", "3'Flank", "5'Flank", "RNA")]
clin <- data.table(sample = colnames(ex), cohort = "EurUrol", age = cl[match(sub("T$", "", colnames(ex)), PATIENT_ID), AGE],
                   gleason_sum = cl[match(sub("T$", "", colnames(ex)), PATIENT_ID), gs], grade_group = cl[match(sub("T$", "", colnames(ex)), PATIENT_ID), grade_group])
clin[cn, PTEN_lvl := i.lvl, on = "sample"][, PTEN_loss := as.integer(PTEN_lvl <= -1 | sample %in% mu$Tumor_Sample_Barcode)]
saveRDS(list(expr = ex, clin = clin), "/mnt/raid5/martinliu/PRAD/data/proc/bulk/EurUrol.rds")
message("EurUrol: ", ncol(ex), " samples x ", nrow(ex), " genes; PTEN loss ", sum(clin$PTEN_loss, na.rm = TRUE))
```

### `scripts/gn1_scrna_gene_specificity.R`

*42 lines.*


```r
#!/usr/bin/env Rscript
# Gene-level cell-type specificity from the annotated primary scRNA atlas (all genes).
# Pseudo-bulk CPM per sample x celltype (>= 30 cells), averaged over samples within each cell type so that
# GSE181294 (37 samples) does not dominate by cell count; plus % expressing cells per cell type.
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(data.table) })
o <- readRDS("/mnt/raid5/martinliu/PRAD/data/proc/sc/sc5_primary_annotated.rds")
o <- JoinLayers(o)
cnt <- LayerData(o, assay = "RNA", layer = "counts")
md <- as.data.table(o@meta.data, keep.rownames = "cell")
md[, ct := fifelse(celltype_major == "pDC", "Myeloid", celltype_major)]
stopifnot(identical(md$cell, colnames(cnt)))
grp <- md[, .(n = .N), by = .(sample, ct)][n >= 30]
md[, key := paste(sample, ct, sep = "|")]
keep <- md$key %in% grp[, paste(sample, ct, sep = "|")]
f <- factor(md$key[keep])
agg <- cnt[, keep] %*% sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1, dims = c(length(f), nlevels(f)))
colnames(agg) <- levels(f)
cpm <- t(t(as.matrix(agg)) / colSums(agg)) * 1e6
ct_of <- sub(".*\\|", "", colnames(cpm))
mean_cpm <- sapply(split(seq_along(ct_of), ct_of), function(i) rowMeans(cpm[, i, drop = FALSE]))
n_samp <- table(ct_of)
# % expressing per cell type (all cells)
bin <- cnt > 0
ctf <- factor(md$ct)
pct <- as.matrix(bin %*% sparseMatrix(i = seq_along(ctf), j = as.integer(ctf), x = 1, dims = c(length(ctf), nlevels(ctf))))
pct <- t(t(pct) / as.vector(table(ctf))) * 100; colnames(pct) <- levels(ctf)
lum <- c("Luminal", "Malignant_luminal"); epi_other <- c("Basal", "Club")
nonepi <- setdiff(colnames(mean_cpm), c(lum, epi_other))
out <- data.table(gene = rownames(mean_cpm),
    cpm_lum = mean_cpm[, "Luminal"], cpm_mal = mean_cpm[, "Malignant_luminal"],
    cpm_basal = mean_cpm[, "Basal"], cpm_club = mean_cpm[, "Club"],
    max_nonepi = apply(mean_cpm[, nonepi], 1, max), top_nonepi = nonepi[apply(mean_cpm[, nonepi], 1, which.max)],
    pct_lum = pct[, "Luminal"], pct_mal = pct[, "Malignant_luminal"])
out[, lum_vs_nonepi_log2 := log2((pmax(cpm_lum, cpm_mal) + 1) / (max_nonepi + 1))]
out[, mal_vs_lum_log2 := log2((cpm_mal + 1) / (cpm_lum + 1))]
out[, top_celltype := colnames(mean_cpm)[apply(mean_cpm, 1, which.max)]]
fwrite(out, "/mnt/raid5/martinliu/PRAD/results/sc/gn1_gene_celltype_specificity.tsv", sep = "\t")
fwrite(as.data.table(mean_cpm, keep.rownames = "gene"), "/mnt/raid5/martinliu/PRAD/results/sc/gn1_mean_cpm_by_celltype.tsv.gz", sep = "\t")
print(n_samp)
message("genes luminal-enriched (log2 >= 1 vs every non-epithelial type, >=10% of luminal or malignant cells): ",
        out[lum_vs_nonepi_log2 >= 1 & pmax(pct_lum, pct_mal) >= 10, .N])
```

### `scripts/gn2_gene_cox_select.R`

*107 lines.*


```r
#!/usr/bin/env Rscript
# Gene-level Cox for members of the three luminal secretory/metabolic Hallmark sets that kept independent BCR signal (bk3),
# then a pre-specified selection: luminal-enriched in scRNA (gn1) + protective in the composition+GG+pT adjusted meta (p < 0.05,
# same direction in all cohorts). Score = mean within-cohort z of the selected genes. Leave-one-cohort-out to check selection overfit.
suppressPackageStartupMessages({ library(data.table); library(survival); library(metafor); library(msigdbr) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc/bulk"; RES <- "/mnt/raid5/martinliu/PRAD/results/bulk"
pws <- c("PROTEIN_SECRETION", "BILE_ACID_METABOLISM", "XENOBIOTIC_METABOLISM")
hs <- as.data.table(msigdbr(species = "Homo sapiens", collection = "H"))[, pathway := sub("^HALLMARK_", "", gs_name)][pathway %in% pws]
memb <- hs[, .(pathways = paste(sort(unique(pathway)), collapse = ",")), by = .(gene = gene_symbol)]
spec <- fread("/mnt/raid5/martinliu/PRAD/results/sc/gn1_gene_celltype_specificity.tsv")
spec[, lum_enriched := lum_vs_nonepi_log2 >= 1 & pmax(pct_lum, pct_mal) >= 10]
fr <- fread("/mnt/raid5/martinliu/PRAD/results/deconv/dc2_fractions_all.tsv")
fr[, Stroma := Fibroblast + SMC_Pericyte + Endothelial][, Immune := T + B + NK + Myeloid + Mast + Plasma]
adj_comp <- c("Luminal_total", "Stroma", "Immune")
int <- function(x) qnorm((rank(x, ties.method = "average") - 0.5) / length(x))
fit_cox <- function(time, event, x, covs = NULL) {
    d <- data.table(time, event, x); if (!is.null(covs)) d <- cbind(d, covs)
    d <- d[complete.cases(d) & time > 0]
    if (sum(d$event) < 5) return(NULL)
    f <- if (is.null(covs)) Surv(time, event) ~ x else as.formula(paste("Surv(time, event) ~ x +", paste(names(covs), collapse = " + ")))
    s <- tryCatch(summary(coxph(f, data = d))$coefficients["x", ], error = function(e) NULL)
    if (is.null(s)) return(NULL)
    data.table(n = nrow(d), events = sum(d$event), logHR = s[["coef"]], se = s[["se(coef)"]], p = s[["Pr(>|z|)"]])
}
## per-cohort data: z-scored expression, BCR, clinical + composition covariates
cohorts <- c("TCGA", "CamCaP", "CPCGENE")   # cohorts with GG (+pT); PRAD-FR has no pathology so is used only for composition-adjusted checks
D <- list()
for (co in c(cohorts, "PRADFR")) {
    o <- readRDS(file.path(P, paste0(co, ".rds"))); cl <- o$clin; ex <- o$expr
    f <- fr[cohort == co]; ids <- Reduce(intersect, list(cl$sample, colnames(ex), f$sample))
    cl <- cl[match(ids, sample)]; f <- f[match(ids, sample)]; ex <- ex[, ids]
    cl[, gg_cat := factor(fifelse(grade_group >= 4, "GG4-5", fifelse(grade_group == 3, "GG3", "GG1-2")))][, pT_cat := factor(pT)]
    clin_vars <- c(if (cl[!is.na(bcr_event), mean(!is.na(gg_cat)) > 0.8]) "gg_cat", if (cl[!is.na(bcr_event), mean(!is.na(pT_cat)) > 0.8]) "pT_cat")
    g <- intersect(memb$gene, rownames(ex)); g <- g[rowSums(is.na(ex[g, , drop = FALSE])) == 0]
    z <- t(scale(t(ex[g, , drop = FALSE]))); z <- z[is.finite(rowSums(z)), , drop = FALSE]
    D[[co]] <- list(z = z, cl = cl, covs = cbind(as.data.table(lapply(f[, ..adj_comp], int)), cl[, ..clin_vars]), clin_vars = clin_vars)
}
res <- list()
for (co in names(D)) for (gn in rownames(D[[co]]$z)) {
    d <- D[[co]]; x <- d$z[gn, ]
    for (m in c("univariable", "adj_clin", "adj_comp_clin")) {
        cv <- switch(m, univariable = NULL, adj_clin = if (length(d$clin_vars)) d$cl[, d$clin_vars, with = FALSE] else NULL, adj_comp_clin = d$covs)
        if (m == "adj_clin" && is.null(cv)) next
        r <- fit_cox(d$cl$bcr_time_m, d$cl$bcr_event, x, cv)
        if (!is.null(r)) res[[length(res) + 1]] <- cbind(data.table(cohort = co, gene = gn, model = m), r)
    }
}
res <- rbindlist(res)
fwrite(res, file.path(RES, "gn2_gene_cox_per_cohort.tsv"), sep = "\t")
meta_fun <- function(d) {
    m <- tryCatch(rma(yi = d$logHR, sei = d$se, method = "REML"), error = function(e) rma(yi = d$logHR, sei = d$se, method = "FE"))
    data.table(k = nrow(d), HR = exp(m$b[1]), lo = exp(m$ci.lb), hi = exp(m$ci.ub), p = m$pval, I2 = m$I2,
               all_protective = all(d$logHR < 0), all_risk = all(d$logHR > 0))
}
meta <- res[cohort %in% cohorts][, meta_fun(.SD), by = .(gene, model)]
meta[, fdr := p.adjust(p, "BH"), by = model]
meta <- merge(meta, memb, by = "gene")
meta <- merge(meta, spec[, .(gene, lum_enriched, lum_vs_nonepi_log2, mal_vs_lum_log2, top_celltype, pct_lum, pct_mal)], by = "gene", all.x = TRUE)
fwrite(meta[order(model, p)], file.path(RES, "gn2_gene_meta_bcr.tsv"), sep = "\t")

## pre-specified selection
sel_rule <- function(mt) mt[model == "adj_comp_clin" & k == length(cohorts) & p < 0.05 & all_protective & lum_enriched %in% TRUE, gene]
sel <- sel_rule(meta)
message("selected genes (", length(sel), "): ", paste(sel, collapse = ", "))
options(width = 220)
print(meta[model == "adj_comp_clin" & gene %in% sel][order(p), .(gene, pathways, HR = round(HR, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2), fdr = signif(fdr, 2), I2 = round(I2),
      lum_log2 = round(lum_vs_nonepi_log2, 1), mal_vs_lum = round(mal_vs_lum_log2, 1), pct_mal = round(pct_mal))])
print(meta[model == "adj_comp_clin" & p < 0.05][, .N, by = .(direction = fifelse(HR < 1, "protective", "risk"), lum_enriched)])
saveRDS(list(selected = sel, D = D), file.path(P, "gn2_selection.rds"))

## score evaluation: in-sample (optimistic) and leave-one-cohort-out (selection repeated without the test cohort)
score_cox <- function(co, genes) {
    d <- D[[co]]; g <- intersect(genes, rownames(d$z)); if (length(g) < 2) return(NULL)
    s <- as.vector(scale(colMeans(d$z[g, , drop = FALSE])))
    rbindlist(lapply(c("univariable", "adj_clin", "adj_comp_clin"), function(m) {
        cv <- switch(m, univariable = NULL, adj_clin = if (length(d$clin_vars)) d$cl[, d$clin_vars, with = FALSE] else NULL, adj_comp_clin = d$covs)
        if (m == "adj_clin" && is.null(cv)) return(NULL)
        r <- fit_cox(d$cl$bcr_time_m, d$cl$bcr_event, s, cv); if (is.null(r)) NULL else cbind(data.table(cohort = co, model = m, n_genes = length(g)), r)
    }))
}
insample <- rbindlist(lapply(names(D), score_cox, genes = sel))[, eval := "in_sample"]
loco <- rbindlist(lapply(cohorts, function(co) {
    tr <- setdiff(cohorts, co)
    mt <- res[cohort %in% tr][, meta_fun(.SD), by = .(gene, model)]
    mt <- merge(mt, spec[, .(gene, lum_enriched)], by = "gene", all.x = TRUE)
    g <- mt[model == "adj_comp_clin" & k == length(tr) & p < 0.05 & all_protective & lum_enriched %in% TRUE, gene]
    message("LOCO without ", co, ": ", length(g), " genes; overlap with full selection ", length(intersect(g, sel)))
    score_cox(co, g)
}))[, eval := "leave_one_cohort_out"]
sc <- rbind(insample, loco)[, HR := exp(logHR)]
fwrite(sc, file.path(RES, "gn2_score_cox.tsv"), sep = "\t")
print(sc[, .(eval, cohort, model, n_genes, n, events, HR = round(HR, 2), p = signif(p, 2))])

## outcome-blind luminal-member score (all luminal-enriched members of the three sets; no outcome-based selection), BCR and TCGA PFI
lum_members <- intersect(spec[lum_enriched %in% TRUE, gene], memb$gene)
lm <- rbindlist(lapply(names(D), score_cox, genes = lum_members))[, eval := "luminal_member_score"]
tc <- D$TCGA; tcl <- readRDS(file.path(P, "TCGA.rds"))$clin[match(tc$cl$sample, sample)]
s <- as.vector(scale(colMeans(tc$z[intersect(lum_members, rownames(tc$z)), ])))
pfi <- rbindlist(lapply(list(univariable = NULL, adj_clin = tc$cl[, tc$clin_vars, with = FALSE], adj_comp_clin = tc$covs), function(cv) fit_cox(tcl$pfi_time_m, tcl$pfi_event, s, cv)), idcol = "model")
lm_meta <- lm[cohort %in% cohorts][, meta_fun(.SD), by = model]
fwrite(rbind(lm[, HR := exp(logHR)], cbind(pfi[, .(cohort = "TCGA_PFI", model, n_genes = length(lum_members))], pfi[, -"model"], data.table(eval = "luminal_member_score", HR = exp(pfi$logHR))), fill = TRUE),
       file.path(RES, "gn2_luminal_member_score_cox.tsv"), sep = "\t")
message("luminal-member score: ", length(lum_members), " genes")
print(lm[, .(cohort, model, n_genes, n, events, HR = round(exp(logHR), 2), p = signif(p, 2))])
print(lm_meta[, .(model, k, HR = round(HR, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2), I2 = round(I2))])
print(pfi[, .(model, n, events, HR = round(exp(logHR), 2), p = signif(p, 2))])
```

### `scripts/gn3_validate_yuhs.R`

*74 lines.*


```r
#!/usr/bin/env Rscript
# External validation in GSE297742 / YUHS (diagnostic biopsies, M0 + M1; endpoint = progression on first-line therapy).
# Pre-specified primary tests: PROTEIN_SECRETION, BILE_ACID_METABOLISM, XENOBIOTIC_METABOLISM ssGSEA (expected protective, HR < 1).
# Secondary: luminal-member score (luminal-enriched members of the three sets, no outcome-based selection), the gn2 4-gene score,
# and the concordance of all 50 Hallmark log HRs with the discovery meta (bk3).
# Adjustment: GG (<=3 / 4 / 5), cT group, cN, cM, log2 PSA, first-line therapy class; + composition (dc3) when available.
suppressPackageStartupMessages({ library(data.table); library(GSVA); library(msigdbr); library(survival) })
P <- "/mnt/raid5/martinliu/PRAD/data/proc/bulk"; RES <- "/mnt/raid5/martinliu/PRAD/results/bulk"
o <- readRDS(file.path(P, "YUHS.rds")); cl <- o$clin
ex <- o$expr[rowMeans(o$expr > 1) >= 0.2, ]   # genes with TPM > 1 in >= 20% of samples
hs <- msigdbr(species = "Homo sapiens", collection = "H")
gsets <- split(hs$gene_symbol, hs$gs_name); names(gsets) <- sub("^HALLMARK_", "", names(gsets))
es <- gsva(ssgseaParam(ex, lapply(gsets, intersect, rownames(ex)), minSize = 10, normalize = TRUE), verbose = FALSE)
z <- t(scale(t(es)))
primary <- c("PROTEIN_SECRETION", "BILE_ACID_METABOLISM", "XENOBIOTIC_METABOLISM")
spec <- fread("/mnt/raid5/martinliu/PRAD/results/sc/gn1_gene_celltype_specificity.tsv")
lum_members <- intersect(spec[lum_vs_nonepi_log2 >= 1 & pmax(pct_lum, pct_mal) >= 10, gene], unlist(gsets[primary]))
sel4 <- readRDS(file.path(P, "gn2_selection.rds"))$selected
gz <- t(scale(t(ex)))
mk_score <- function(g) { g <- intersect(g, rownames(gz)); message("score genes present: ", length(g)); as.vector(scale(colMeans(gz[g, , drop = FALSE]))) }
feats <- rbind(z, LUMINAL_MEMBER_SCORE = mk_score(lum_members), GN2_4GENE_SCORE = mk_score(sel4))

cl[, gg3 := factor(fifelse(grade_group <= 3, "GG1-3", paste0("GG", grade_group)))]
cl[, cT3 := factor(fifelse(cT %in% c("T1", "T2"), "T1-2", fifelse(cT == "Tx", NA_character_, cT)))]
cl[, lpsa := log2(psa)][, therapy1 := factor(therapy1)][, cN := factor(cN)][, cM := factor(cM)]
clin_vars <- c("gg3", "cT3", "cN", "cM", "lpsa", "therapy1")
fp <- "/mnt/raid5/martinliu/PRAD/results/deconv/dc3_fractions_YUHS.tsv"
has_comp <- file.exists(fp)
if (has_comp) {
    int <- function(x) qnorm((rank(x, ties.method = "average") - 0.5) / length(x))
    fr <- fread(fp)[match(cl$sample, sample)]; stopifnot(identical(fr$sample, cl$sample))
    fr[, Luminal_total := Luminal + Malignant_luminal][, Stroma := Fibroblast + SMC_Pericyte + Endothelial][, Immune := T + B + NK + Myeloid + Mast + Plasma]
    for (v in c("Luminal_total", "Stroma", "Immune")) cl[, (v) := int(fr[[v]])]
    print(fr[, lapply(.SD, function(v) round(median(v), 3)), .SDcols = c("Luminal_total", "Malignant_luminal", "Stroma", "Immune", "Basal", "Club")])
}
stopifnot(identical(colnames(feats), cl$sample))
fit <- function(x, covs) {
    d <- cbind(data.table(time = cl$prog_time_m, event = cl$prog_event, x = x), cl[, ..covs]); d <- d[complete.cases(d) & time > 0]
    f <- as.formula(paste("Surv(time, event) ~", paste(c("x", covs), collapse = " + ")))
    s <- summary(coxph(f, data = d))$coefficients["x", ]
    data.table(n = nrow(d), events = sum(d$event), HR = exp(s[["coef"]]), lo = exp(s[["coef"]] - 1.96 * s[["se(coef)"]]), hi = exp(s[["coef"]] + 1.96 * s[["se(coef)"]]), logHR = s[["coef"]], p = s[["Pr(>|z|)"]])
}
models <- list(univariable = character(0), adj_clin = clin_vars)
if (has_comp) { models$adj_comp <- c("Luminal_total", "Stroma", "Immune"); models$adj_comp_clin <- c(clin_vars, "Luminal_total", "Stroma", "Immune") }
res <- rbindlist(lapply(rownames(feats), function(ft) rbindlist(lapply(names(models), function(m) cbind(data.table(feature = ft, model = m), fit(feats[ft, ], models[[m]]))))))
res[, fdr_all50 := NA_real_]
res[feature %in% names(gsets), fdr_all50 := p.adjust(p, "BH"), by = model]
fwrite(res, file.path(RES, "gn3_yuhs_cox.tsv"), sep = "\t")
fwrite(as.data.table(t(feats), keep.rownames = "sample"), file.path(RES, "gn3_yuhs_scores.tsv"), sep = "\t")

options(width = 200)
cat("\n== clinical covariates alone (positive control) ==\n")
print(summary(coxph(as.formula(paste("Surv(prog_time_m, prog_event) ~", paste(clin_vars, collapse = " + "))), data = cl[prog_time_m > 0]))$coefficients[, c(2, 5)], digits = 3)
cat("\n== primary + secondary scores ==\n")
print(res[feature %in% c(primary, "LUMINAL_MEMBER_SCORE", "GN2_4GENE_SCORE", "ANDROGEN_RESPONSE")][, .(feature, model, n, events, HR = round(HR, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2))])
cat("\n== concordance with discovery meta (bk3 BCR) across 50 Hallmarks ==\n")
disc <- fread(file.path(RES, "bk3_meta_bcr.tsv"))[type == "pathway"]
for (pair in list(c("univariable", "univariable"), c("adj_clin", "adj_clin"), c("adj_comp_clin", if (has_comp) "adj_comp_clin" else "adj_clin"))) {
    a <- disc[model == pair[1], .(feature, d = log(HR), dp = p)]; b <- res[model == pair[2], .(feature, v = logHR, vp = p)]
    m <- merge(a, b, by = "feature")
    ct <- cor.test(m$d, m$v, method = "spearman")
    message(sprintf("discovery %s vs YUHS %s: Spearman rho = %.2f (p = %.2g); sign agreement among discovery p<0.05: %d / %d",
        pair[1], pair[2], ct$estimate, ct$p.value, m[dp < 0.05, sum(sign(d) == sign(v))], m[dp < 0.05, .N]))
}
cat("\n== top Hallmarks in YUHS (adj_clin) ==\n")
print(res[model == "adj_clin" & feature %in% names(gsets)][order(p)][1:12, .(feature, HR = round(HR, 2), p = signif(p, 2), fdr = signif(fdr_all50, 2))])
cat("\n== scores vs author subtype (AVPC vs Luminal) and ARPi sensitivity ==\n")
for (ft in c(primary, "LUMINAL_MEMBER_SCORE", "ANDROGEN_RESPONSE")) {
    w <- wilcox.test(feats[ft, ] ~ cl$author_subtype)
    message(sprintf("%-22s mean AVPC %.2f / Luminal %.2f, p = %.2g; rho with ARPi_sens = %.2f", ft,
        mean(feats[ft, cl$author_subtype == "AVPC"]), mean(feats[ft, cl$author_subtype == "Luminal"]), w$p.value,
        cor(feats[ft, ], cl$author_arpi_sens, method = "spearman", use = "complete.obs")))
}
```

### `scripts/sc6_pathway_attribution.R`

*44 lines.*


```r
#!/usr/bin/env Rscript
# Which cell types carry the bulk BCR-associated Hallmark pathways?
# (1) share of pathway-gene reads contributed by each cell type in tumour samples (what a bulk profile would "see")
# (2) pseudo-bulk (sample x cell type, >=30 cells) ssGSEA, z-scored per pathway across all pseudo-bulks
suppressPackageStartupMessages({ library(Seurat); library(data.table); library(GSVA); library(msigdbr); library(Matrix) })
OUT <- "/mnt/raid5/martinliu/PRAD/data/proc/sc"; RES <- "/mnt/raid5/martinliu/PRAD/results/sc"
obj <- readRDS(file.path(OUT, "sc5_primary_annotated.rds"))
ct <- obj$celltype_major; ct[ct == "pDC"] <- "Myeloid"; obj$ct <- ct
hs <- msigdbr(species = "Homo sapiens", collection = "H"); gsets <- split(hs$gene_symbol, sub("^HALLMARK_", "", hs$gs_name))
meta <- fread("/mnt/raid5/martinliu/PRAD/results/bulk/bk2_meta_bcr.tsv")[model_type == "univariable"][order(p)]
focus <- unique(c(meta[fdr < 0.1]$pathway, "E2F_TARGETS", "G2M_CHECKPOINT", "PROTEIN_SECRETION"))
counts <- LayerData(obj, assay = "RNA", layer = "counts")
md <- as.data.table(obj@meta.data, keep.rownames = "cell")

## (1) read-share in tumour samples
tum <- md[condition == "tumor"]
cs <- sapply(split(tum$cell, tum$ct), function(cc) rowSums(counts[, cc, drop = FALSE]))
lib_share <- colSums(cs) / sum(cs)
share <- rbindlist(lapply(focus, function(pw) {
    g <- intersect(gsets[[pw]], rownames(cs)); v <- colSums(cs[g, , drop = FALSE]); v <- v / sum(v)
    data.table(pathway = pw, cell_type = names(v), read_share = v, lib_share = lib_share[names(v)], enrichment = v / lib_share[names(v)])
}))
fwrite(share, file.path(RES, "sc6_pathway_read_share_tumor.tsv"), sep = "\t")

## (2) pseudo-bulk ssGSEA
grp <- md[, .(n = .N), by = .(sample, ct)][n >= 30]
pb <- sapply(seq_len(nrow(grp)), function(i) rowSums(counts[, md[sample == grp$sample[i] & ct == grp$ct[i]]$cell, drop = FALSE]))
colnames(pb) <- paste(grp$sample, grp$ct, sep = "|")
lcpm <- log2(t(t(pb) / colSums(pb)) * 1e6 + 1)
es <- gsva(ssgseaParam(lcpm, lapply(gsets[focus], intersect, rownames(lcpm)), minSize = 10, normalize = TRUE), verbose = FALSE)
z <- t(scale(t(es)))
long <- melt(as.data.table(z, keep.rownames = "pathway"), id.vars = "pathway", variable.name = "pb", value.name = "z")
long[, c("sample", "cell_type") := tstrsplit(pb, "|", fixed = TRUE)]
long <- merge(long, unique(md[, .(sample, condition, patient, dataset)]), by = "sample")
fwrite(long, file.path(RES, "sc6_pseudobulk_ssgsea_long.tsv"), sep = "\t")
s <- long[, .(mean_z = mean(z), n_pb = .N), by = .(pathway, cell_type)]
print(dcast(s, pathway ~ cell_type, value.var = "mean_z"), digits = 2)
cat("\nTop read-share cell types per pathway (tumour samples):\n")
print(share[order(-read_share)][, head(.SD, 3), by = pathway][, .(pathway, cell_type, read_share = round(read_share, 2), enrichment = round(enrichment, 2))])
# malignant vs benign luminal within the same tumour sample
lum <- dcast(long[cell_type %in% c("Malignant_luminal", "Luminal") & condition == "tumor"], pathway + sample ~ cell_type, value.var = "z")[complete.cases(Luminal, Malignant_luminal)]
cat("\nMalignant - benign luminal (paired within tumour sample):\n")
print(lum[, .(n_pairs = .N, mean_diff = mean(Malignant_luminal - Luminal), p = tryCatch(wilcox.test(Malignant_luminal, Luminal, paired = TRUE)$p.value, error = function(e) NA_real_)), by = pathway], digits = 2)
```
