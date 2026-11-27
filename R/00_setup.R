# Common paths, constants and helpers. Every script in R/ starts with source("R/00_setup.R") and is run from the repository root.
# Paths: PRAD_DATA (default <repo>/data) holds data/raw (downloads, see download/) and data/proc (intermediate files);
# PRAD_RESULTS (default <repo>/results) holds results/tables and results/figures.
suppressPackageStartupMessages({ library(data.table) })
ROOT <- normalizePath(Sys.getenv("PRAD_ROOT", "."))
DATA <- Sys.getenv("PRAD_DATA", file.path(ROOT, "data")); RAW <- file.path(DATA, "raw"); PROC <- file.path(DATA, "proc")
RES <- Sys.getenv("PRAD_RESULTS", file.path(ROOT, "results")); TAB <- file.path(RES, "tables"); FIG <- file.path(RES, "figures")
for (d in c(PROC, TAB, FIG)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
NCORES <- as.integer(Sys.getenv("PRAD_CORES", "20"))
TRUNC_M <- 60                      # follow-up truncated at 60 months in every survival analysis
CO <- c("TCGA", "Stockholm", "CamCaP", "DKFZ"); VC <- CO[-1]
CB <- file.path(RAW, "cbioportal")

## NCCN Prostate Cancer v5.2026 biomarker genes (HRR lists of the olaparib and talazoparib labels; MMR proxy genes)
HRR_O <- c("BRCA1", "BRCA2", "ATM", "BARD1", "BRIP1", "CDK12", "CHEK1", "CHEK2", "FANCL", "PALB2", "RAD51B", "RAD51C", "RAD51D", "RAD54L")
HRR_T <- c("ATM", "ATR", "BRCA1", "BRCA2", "CDK12", "CHEK2", "FANCA", "MLH1", "MRE11A", "MRE11", "NBN", "PALB2", "RAD51C")
MMR <- c("MLH1", "MSH2", "MSH6", "PMS2")
NCCN22 <- c("BRCA1", "BRCA2", "ATM", "BARD1", "BRIP1", "CDK12", "CHEK1", "CHEK2", "FANCL", "PALB2", "RAD51B", "RAD51C", "RAD51D", "RAD54L",
            "ATR", "FANCA", "MRE11", "NBN", MMR)

## clinical helpers
NA_STR <- c("", "NA", "[Not Available]", "[Unknown]", "[Not Applicable]", "[Discrepancy]", "N/A", "UNKNOWN", "unknown")
num <- function(v) suppressWarnings(as.numeric(v))
gg <- function(p, s) { g <- p + s; fifelse(g <= 6, 1L, fifelse(p == 3 & s == 4, 2L, fifelse(p == 4 & s == 3, 3L, fifelse(g == 8, 4L, fifelse(g >= 9, 5L, NA_integer_))))) }
pT_simplify <- function(x) { x <- toupper(gsub("^P", "", x))
    fifelse(grepl("^T[12]", x), "T2", fifelse(grepl("^T3A", x), "T3a", fifelse(grepl("^T3B|^T4", x), "T3b+", fifelse(grepl("^T3", x), "T3a", NA_character_)))) }
pT3 <- function(x) fifelse(is.na(x), NA_integer_, as.integer(grepl("T3|T4", x)))
cbio_clin <- function(study, level) fread(file.path(CB, study, sprintf("data_clinical_%s.txt", level)), skip = 4, na.strings = NA_STR)
truncate_fu <- function(d) d[, `:=`(event = as.integer(event == 1 & time <= TRUNC_M), time = pmin(time, TRUNC_M))]

## expression helpers
collapse_max_mean <- function(m, sym) {  # one row per gene symbol: the probe / transcript with the highest mean
    ok <- !is.na(sym) & sym != "" & sym != "---"; m <- m[ok, , drop = FALSE]; sym <- sym[ok]
    o <- order(-rowMeans(m, na.rm = TRUE)); m <- m[o, , drop = FALSE]; sym <- sym[o]
    k <- !duplicated(sym); m <- m[k, , drop = FALSE]; rownames(m) <- sym[k]; m }
# TCGA-PRAD log2(TPM + 1), GDC STAR (UCSC Xena GDC hub), primary tumours (-01A), one column per patient
read_tcga_tpm <- function() {
    XD <- file.path(RAW, "tcga", "xena"); pm <- fread(file.path(XD, "gencode.v36.annotation.gtf.gene.probemap"))
    tp <- fread(file.path(XD, "TCGA-PRAD.star_tpm.tsv.gz")); X <- as.matrix(tp[, -1]); rownames(X) <- pm$gene[match(tp$Ensembl_ID, pm$id)]
    X <- X[!is.na(rownames(X)), grepl("-01A$", colnames(X))]; X <- X[order(-rowMeans(X)), ]; X <- X[!duplicated(rownames(X)), ]
    colnames(X) <- substr(colnames(X), 1, 12); X[, !duplicated(colnames(X))] }
# DKFZ: cBioPortal RPKM converted to TPM per sample (RPKM / sum RPKM x 1e6); log2(TPM + 1) unless log = FALSE
read_dkfz_tpm <- function(log = TRUE) {
    r <- fread(file.path(CB, "prostate_dkfz_2018", "data_mrna_seq_rpkm.txt")); r <- r[!is.na(Hugo_Symbol) & Hugo_Symbol != ""]
    m <- as.matrix(r[, -(1:2)]); m[is.na(m)] <- 0; m <- t(t(m) / colSums(m)) * 1e6; if (log) m <- log2(m + 1); rownames(m) <- r$Hugo_Symbol
    m <- m[order(-rowMeans(m)), ]; m[!duplicated(rownames(m)), ] }

## scores: 5-gene signature (locked weights), GPS (Klein et al. 2014, published module weights; SRD5A2 not available) and
## CCP (Cuzick et al. 2011, 28 of the 31 cell-cycle genes, unweighted mean); all on the same log2 values, no z-scores
SIG <- fread(file.path(ROOT, "signature", "locked_signature_genes.tsv")); W <- setNames(SIG$weight, SIG$gene); G <- SIG$gene
G_ORDER <- c("FEN1", "RPS6KA4", "PTER", "GHDC", "SLC16A9")
CCP <- c("FOXM1", "CDC20", "CDKN3", "CDK1", "KIF11", "NUSAP1", "CENPF", "ASPM", "BUB1B", "RRM2", "DLGAP5", "BIRC5", "KIF20A", "PLK1", "TOP2A",
         "TK1", "PBK", "ASF1B", "PTTG1", "CDCA3", "MCM10", "PRC1", "DTL", "CEP55", "RAD51", "CENPM", "CDCA8", "SKA1")
gps <- function(X) { f <- function(g, b) colSums(X[g, , drop = FALSE] * b)
    0.735 * f(c("BGN", "COL1A1", "SFRP4"), c(0.527, 0.457, 0.156)) - 0.368 * f(c("FLNC", "GSN", "TPM2", "GSTM2"), c(0.163, 0.504, 0.421, 0.394)) -
    0.352 * f(c("FAM13C", "KLK2", "AZGP1"), c(0.634, 1.079, 0.997)) + 0.095 * X["TPX2", ] }
scores <- function(X) list(Signature = colSums(X[names(W), , drop = FALSE] * W), GPS = gps(X), CCP = colMeans(X[intersect(CCP, rownames(X)), , drop = FALSE]))
LAB <- c(Signature = "5-gene signature", GPS = "GPS", CCP = "CCP")
CNAME <- c(TCGA = "TCGA-PRAD (training)", Stockholm = "Stockholm", CamCaP = "CamCaP", DKFZ = "DKFZ")
msg <- function(...) message(sprintf(...))
