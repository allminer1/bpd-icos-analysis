if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- Sys.getenv("BPD_PROJECT_ROOT", ".")
# Reproduce the GEO2R differential expression (Section 2.4) on the 97 timeline-B samples
suppressPackageStartupMessages({library(limma); library(hugene10sttranscriptcluster.db); library(AnnotationDbi)})
REV <- file.path(PROJECT_ROOT, "revision"); BAL <- PROJECT_ROOT
g <- readRDS(file.path(BAL,"GSE32472_cibersort","data","gse32472_timelineB.rds")); pa <- g$pheno_all
d <- readRDS(file.path(REV,"revision_data.rds"))
s97 <- pa[pa$timepoint=="B" & !is.na(pa$bpd_code), ]
SM <- file.path(BAL,"stage6_final","data","GSE32472_series_matrix.txt.gz")
con <- gzfile(SM,"rt"); L <- readLines(con); close(con)
b <- grep("^!series_matrix_table_begin",L); e <- grep("^!series_matrix_table_end",L)
pr <- as.matrix(read.delim(text=L[(b+1):(e-1)], row.names=1, check.names=FALSE))[, s97$gsm]
sym <- AnnotationDbi::mapIds(hugene10sttranscriptcluster.db, rownames(pr), "SYMBOL", "PROBEID", multiVals="first")
yb <- factor(ifelse(s97$bpd_code>0,"bpd","cont"), levels=c("cont","bpd"))
cat(sprintf("samples: %d (BPD+ %d, BPD- %d)\n", ncol(pr), sum(yb=="bpd"), sum(yb=="cont")))
des <- model.matrix(~yb)
run <- function(M, label, weights=FALSE) {
  if (weights) { v <- vooma(M, des); fit <- eBayes(lmFit(v, des)) } else fit <- eBayes(lmFit(M, des))
  tt <- topTable(fit, coef=2, number=Inf, adjust.method="BH", sort.by="none")
  sig <- tt$adj.P.Val < 0.05
  sigfc <- sig & abs(tt$logFC) >= 0.5
  dn <- unique(na.omit(sym[rownames(tt)[sigfc & tt$logFC < 0]]))
  up <- unique(na.omit(sym[rownames(tt)[sigfc & tt$logFC > 0]]))
  cat(sprintf("%-38s padj<0.05: %4d | +|logFC|>=0.5: %4d | genes down %3d up %3d | 9 candidates in down-set: %d/9\n",
      label, sum(sig), sum(sigfc), length(dn), length(up), sum(d$GENES9 %in% dn)))
  invisible(list(tt=tt, dn=dn, up=up)) }
r1 <- run(pr, "limma, RMA as supplied")
r2 <- run(normalizeBetweenArrays(pr, method="quantile"), "limma, quantile ('force normalization')")
r3 <- run(normalizeBetweenArrays(pr, method="quantile"), "limma + vooma, quantile  [GEO2R]", weights=TRUE)
cat("\nmanuscript: 127 significant transcripts; 65 down / 56 up annotated genes; 9 candidates\n")
saveRDS(list(r1=r1, r2=r2, r3=r3), file.path(REV,"results_DE_reproduction.rds"))
