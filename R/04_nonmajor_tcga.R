#!/usr/bin/env Rscript
# Step 4. Non-major classification of TCGA-PRAD (cBioPortal prad_tcga_pan_can_atlas_2018; tumours with mutation + copy-number data).
# Major = any biomarker that the NCCN Prostate Cancer guideline v5.2026 matches to a drug, or an FDA tumour-agnostic target:
#   HRR, olaparib list   BRCA1 BRCA2 ATM BARD1 BRIP1 CDK12 CHEK1 CHEK2 FANCL PALB2 RAD51B RAD51C RAD51D RAD54L
#   HRR, talazoparib     ATM ATR BRCA1 BRCA2 CDK12 CHEK2 FANCA MLH1 MRE11 NBN PALB2 RAD51C
#   pembrolizumab        MSI-H (MSIsensor > 10 or MANTIS > 0.6), deleterious MLH1 / MSH2 / MSH6 / PMS2 (dMMR proxy), TMB >= 10 mut/Mb
#   tumour-agnostic      NTRK1/2/3 or RET fusion, BRAF V600E, ERBB2 amplification (GISTIC +2)
# Deleterious = truncating (nonsense, frameshift, splice site, nonstop, start loss), or missense / in-frame that is a hotspot or ClinVar
# pathogenic / likely pathogenic, or GISTIC deep deletion (-2). Mono-allelic alterations count (as in the FDA labels). Somatic data only.
# Non-major = no NCCN biomarker and no tumour-agnostic target.
# Output: results/tables/nonmajor_tcga_calls.tsv, nonmajor_tcga_alterations.tsv, nonmajor_tcga_summary.tsv.
source("R/00_setup.R")
D <- file.path(CB, "prad_tcga_pan_can_atlas_2018")
hrr_t <- HRR_T; genes <- unique(c(HRR_O, hrr_t, MMR))
cs <- fread(file.path(D, "data_clinical_sample.txt"), skip = 4)
mu <- fread(file.path(D, "data_mutations.txt"), select = c("Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode", "HGVSp_Short", "Hotspot", "CLIN_SIG"))
cn <- fread(file.path(D, "data_cna.txt")); sv <- fread(file.path(D, "data_sv.txt"))
smp <- intersect(cs$SAMPLE_ID, intersect(unique(mu$Tumor_Sample_Barcode), names(cn)))
smp <- union(smp, intersect(cs[SOMATIC_STATUS == "Matched", SAMPLE_ID], names(cn)))  # tumours with zero mutations still count
trunc <- c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Nonstop_Mutation", "Translation_Start_Site")
mu <- mu[Hugo_Symbol %in% genes & Tumor_Sample_Barcode %in% smp]
mu[, deleterious := Variant_Classification %in% trunc | Hotspot == 1 |
       (grepl("pathogenic", CLIN_SIG, ignore.case = TRUE) & !grepl("conflicting|benign", CLIN_SIG, ignore.case = TRUE))]
dd <- melt(cn[Hugo_Symbol %in% genes, c("Hugo_Symbol", smp), with = FALSE], id.vars = "Hugo_Symbol", variable.name = "sample", value.name = "gistic")[gistic == -2]
alt <- rbind(mu[deleterious == TRUE, .(sample = Tumor_Sample_Barcode, gene = Hugo_Symbol, type = paste0("mut:", HGVSp_Short))],
             dd[, .(sample = as.character(sample), gene = Hugo_Symbol, type = "deep_del")])
alt[gene == "MRE11A", gene := "MRE11"]; hrr_t[hrr_t == "MRE11A"] <- "MRE11"; hrr_t <- unique(hrr_t)
has <- function(g) smp %in% alt[gene %in% g, sample]
tab <- data.table(sample = smp)
tab[, `:=`(BRCA = has(c("BRCA1", "BRCA2")), HRR_olaparib = has(HRR_O), HRR_talazoparib = has(hrr_t), MMR_gene = has(MMR))]
c2 <- cs[match(smp, SAMPLE_ID)]
tab[, `:=`(MSIsensor = c2$MSI_SENSOR_SCORE, MANTIS = c2$MSI_SCORE_MANTIS, TMB = c2$TMB_NONSYNONYMOUS)]
tab[, `:=`(MSI_H = (!is.na(MSIsensor) & MSIsensor > 10) | (!is.na(MANTIS) & MANTIS > 0.6), TMB_H = !is.na(TMB) & TMB >= 10)]
tab[, pembro := MSI_H | MMR_gene | TMB_H]
tab[, NCCN_any := HRR_olaparib | HRR_talazoparib | pembro]
fus <- sv[Sample_Id %in% smp & (Site1_Hugo_Symbol %in% c("NTRK1", "NTRK2", "NTRK3", "RET") | Site2_Hugo_Symbol %in% c("NTRK1", "NTRK2", "NTRK3", "RET")) &
          Site1_Hugo_Symbol != Site2_Hugo_Symbol]
bm <- fread(file.path(D, "data_mutations.txt"), select = c("Hugo_Symbol", "Tumor_Sample_Barcode", "HGVSp_Short"))[Hugo_Symbol == "BRAF" & HGVSp_Short == "p.V600E"]
er <- unlist(cn[Hugo_Symbol == "ERBB2", smp, with = FALSE])
tab[, `:=`(NTRK_RET_fusion = sample %in% fus$Sample_Id, BRAF_V600E = sample %in% bm$Tumor_Sample_Barcode, ERBB2_amp = er[sample] == 2)]
tab[, agnostic := NTRK_RET_fusion | BRAF_V600E | ERBB2_amp]
tab[, nonmajor := !NCCN_any & !agnostic]
fwrite(tab, file.path(TAB, "nonmajor_tcga_calls.tsv"), sep = "\t"); fwrite(alt, file.path(TAB, "nonmajor_tcga_alterations.tsv"), sep = "\t")
pc <- function(x) sprintf("%d (%.1f%%)", sum(x, na.rm = TRUE), 100 * mean(x, na.rm = TRUE))
sm <- data.table(category = c("BRCA1/2", "HRR, olaparib list", "HRR, talazoparib list", "MSI-H (MSIsensor > 10 or MANTIS > 0.6)", "MMR gene deleterious",
                              "TMB >= 10", "pembrolizumab-eligible (any of the above three)", "any NCCN biomarker-matched drug", "no NCCN biomarker-matched drug",
                              "tumour-agnostic target only", "non-major (no NCCN biomarker and no tumour-agnostic target)"),
                 n_pct = c(pc(tab$BRCA), pc(tab$HRR_olaparib), pc(tab$HRR_talazoparib), pc(tab$MSI_H), pc(tab$MMR_gene), pc(tab$TMB_H), pc(tab$pembro),
                           pc(tab$NCCN_any), pc(!tab$NCCN_any), pc(!tab$NCCN_any & tab$agnostic), pc(tab$nonmajor)))
fwrite(sm, file.path(TAB, "nonmajor_tcga_summary.tsv"), sep = "\t"); msg("TCGA tumours with mutation + CNA data: %d", nrow(tab)); print(sm)
