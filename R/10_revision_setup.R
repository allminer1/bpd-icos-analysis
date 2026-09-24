if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- Sys.getenv("BPD_PROJECT_ROOT", ".")
# =====================================================================
# Revision (IJMS-4587310) -- shared data object for all reviewer analyses
#   GSE32472 timeline B, 12-17 days of life, n = 95 (57 BPD+, 38 BPD-)
# =====================================================================
REV <- file.path(PROJECT_ROOT, "revision")
BAL <- PROJECT_ROOT
suppressPackageStartupMessages({library(hugene10sttranscriptcluster.db); library(AnnotationDbi)})

GENES9 <- c("HOOK1","KLF12","PRKCH","RASGRP1","GCNT4","TOX","CD28","ICOS","CD96")
FRAC13 <- c("B.cells.naive","B.cells.memory","Plasma.cells","T.cells.CD8","T.cells.CD4.naive",
            "T.cells.CD4.memory.resting","T.cells.CD4.memory.activated","NK.cells.resting",
            "Monocytes","Macrophages.M0","Macrophages.M2","Dendritic.cells.activated","Mast.cells.resting")
LIS6   <- c("IL6","TNF","IL1B","CXCL8","S100A8","S100A9")

# gene-level matrix from the Step-5 CIBERSORT preparation (RMA log2)
g <- readRDS(file.path(BAL,"GSE32472_cibersort","data","gse32472_timelineB.rds"))
expr <- g$expr; ph <- g$pheno
cb <- read.csv(file.path(BAL,"GSE32472_cibersort","results","CIBERSORT_LM22_timelineB.csv"), check.names=FALSE)
cb <- cb[match(ph$gsm, cb$gsm), ]
stopifnot(identical(cb$gsm, ph$gsm), all(GENES9 %in% rownames(expr)), all(LIS6 %in% rownames(expr)))

# probe-level matrix for differential expression (as in GEO2R), same 95 samples
SM <- file.path(BAL,"stage6_final","data","GSE32472_series_matrix.txt.gz")
con <- gzfile(SM,"rt"); L <- readLines(con); close(con)
b <- grep("^!series_matrix_table_begin",L); e <- grep("^!series_matrix_table_end",L)
pr <- as.matrix(read.delim(text=L[(b+1):(e-1)], row.names=1, check.names=FALSE))
pr <- pr[, ph$gsm]
sym <- AnnotationDbi::mapIds(hugene10sttranscriptcluster.db, rownames(pr), "SYMBOL", "PROBEID", multiVals="first")

d <- list(
  y      = as.integer(ph$group == "BPD+"),
  gsm    = ph$gsm,
  clin   = data.frame(ga_weeks = ph$ga_weeks, birthweight_g = ph$birthweight_g,
                      male = as.integer(ph$sex == "male"), day = ph$day,
                      bpd_label = ph$bpd_label),
  genes9 = t(expr[GENES9, , drop=FALSE]),
  expr   = expr,              # gene x sample (19,997 genes)
  probes = pr, probe_sym = sym,
  frac   = as.matrix(cb[, grep("^(B\\.|Plasma|T\\.|NK\\.|Mono|Macro|Dendr|Mast|Eosin|Neutro)", names(cb))]),
  cb_qc  = cb[, c("P-value","Correlation","RMSE")],
  FRAC13 = FRAC13, GENES9 = GENES9, LIS6 = LIS6)
rownames(d$genes9) <- d$gsm
saveRDS(d, file.path(REV, "revision_data.rds"))

cat(sprintf("n=%d  BPD+=%d  BPD-=%d\n", length(d$y), sum(d$y), sum(1-d$y)))
cat(sprintf("gene-level: %d genes | probe-level: %d probes | LM22 fractions: %d\n",
            nrow(expr), nrow(pr), ncol(d$frac)))
cat("GA missing:", sum(is.na(d$clin$ga_weeks)), " BW missing:", sum(is.na(d$clin$birthweight_g)), "\n")
ref <- c(HOOK1=5.59647482632942, ICOS=7.35247440704607)
cat(sprintf("check vs supplied file (GSM804116): max diff = %.1e\n",
            max(abs(d$genes9["GSM804116", names(ref)] - ref))))
