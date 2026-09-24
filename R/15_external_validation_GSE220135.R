if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- Sys.getenv("BPD_PROJECT_ROOT", ".")
# =====================================================================
# R2.1 / R3.4 -- external validation in an independent cohort
#   GSE220135 (Rochester), peripheral whole-blood RNA-seq, Day 14
#   14 BPD vs 54 non-BPD; GA, birth weight, sex and estimated blood-cell %
#
# Everything is LOCKED from GSE32472 before looking at GSE220135:
#   * hypothesis direction  : candidate genes lower in BPD
#   * LASSO model           : ICOS only -> external AUC = AUC of ICOS
#   * ridge / elastic-net   : 9-gene coefficients fitted on GSE32472
# Platforms differ (array vs RNA-seq; Ficoll-enriched vs whole blood), so
# genes are z-scored within each cohort and only discrimination is assessed;
# calibration is not transportable across platforms.
# =====================================================================
REV <- file.path(PROJECT_ROOT, "revision")
VD  <- file.path(REV,"validation","gse220135")
suppressPackageStartupMessages({library(DESeq2); library(pROC); library(dplyr); library(tidyr); library(ggplot2); library(glmnet)})
source(file.path(PROJECT_ROOT, "R", "04_ml_core.R"))
G <- c("HOOK1","KLF12","PRKCH","RASGRP1","GCNT4","TOX","CD28","ICOS","CD96")

# ---- metadata ---------------------------------------------------------
L <- readLines(gzfile(file.path(VD,"sm.txt.gz")))
gsm <- gsub('"','',strsplit(grep("^!Sample_geo_accession",L,value=TRUE),"\t")[[1]][-1])
ch  <- grep("^!Sample_characteristics_ch1",L,value=TRUE)
# characteristics are not in a fixed row order across samples, so parse every
# "key: value" cell per sample and look fields up by key
cells <- do.call(cbind, lapply(ch, function(l) gsub('"','',strsplit(l,"\t")[[1]][-1])))
kv <- lapply(seq_len(nrow(cells)), function(i) {
  x <- cells[i, ]; x <- x[nzchar(x)]
  k <- tolower(trimws(sub(":\\s*[^:]*$", "", x))); v <- trimws(sub("^.*:\\s*", "", x))
  setNames(v, k) })
fld <- function(key) vapply(kv, function(z) { k <- names(z)[names(z) == tolower(key)]
  if (length(k)) z[[k[1]]] else NA_character_ }, character(1))
meta <- data.frame(gsm=gsm, id=fld("sample id"), time=fld("variable-time"), bpd=fld("variable-disease"),
                   ga=suppressWarnings(as.numeric(fld("covariate-ga"))), bw=suppressWarnings(as.numeric(fld("covariate-bw"))),
                   sex=fld("covariate-sex"),
                   gran=as.numeric(sub("%","",fld("covariate: granulocyte_%"))),
                   cd4=as.numeric(sub("%","",fld("covariate: cd4t_%"))),
                   cd8=as.numeric(sub("%","",fld("covariate: cd8t_%"))),
                   mono=as.numeric(sub("%","",fld("covariate: monocyte_%"))))
meta <- meta[meta$time=="Day14", ]
meta$y <- as.integer(meta$bpd=="BPD")

# ---- counts -> VST (outcome-blind) ------------------------------------
fs <- list.files(file.path(VD,"counts"), full.names=TRUE)
fgsm <- sub("_.*","",basename(fs))
cnt <- do.call(cbind, lapply(fs, function(f) { x <- read.delim(gzfile(f), header=FALSE); setNames(x$V2, x$V1) }))
colnames(cnt) <- fgsm; cnt <- cnt[, meta$gsm]
cnt <- cnt[!duplicated(rownames(cnt)), ]
keep <- rowSums(cnt >= 10) >= 10; cnt <- cnt[keep, ]
dds <- DESeqDataSetFromMatrix(cnt, data.frame(row.names=colnames(cnt), y=factor(meta$y)), ~1)
vs  <- assay(vst(dds, blind=TRUE))
stopifnot(all(G %in% rownames(vs)))
Xv <- t(vs[G, ]); yv <- meta$y
cat(sprintf("GSE220135 Day 14: n = %d (BPD %d, non-BPD %d) | genes after filtering: %d\n",
            length(yv), sum(yv), sum(1-yv), nrow(vs)))
cat(sprintf("GA  BPD %.1f vs non-BPD %.1f wk (p = %.3g) | BW %.0f vs %.0f g (p = %.3g) | GA missing %d\n",
            mean(meta$ga[yv==1],na.rm=TRUE), mean(meta$ga[yv==0],na.rm=TRUE),
            wilcox.test(ga~y, meta, exact=FALSE)$p.value,
            mean(meta$bw[yv==1],na.rm=TRUE), mean(meta$bw[yv==0],na.rm=TRUE),
            wilcox.test(bw~y, meta, exact=FALSE)$p.value, sum(is.na(meta$ga))))

# ---- 1. replication of direction for every candidate gene -----------
rep <- do.call(rbind, lapply(G, function(g) {
  r <- roc(yv, Xv[,g], quiet=TRUE, direction=">")          # locked: lower in BPD
  ci <- as.numeric(ci.auc(r))
  data.frame(Gene=g, log2FC_BPD_vs_non=mean(Xv[yv==1,g])-mean(Xv[yv==0,g]),
             AUC_locked_direction=as.numeric(auc(r)), lo=ci[1], hi=ci[3],
             P_two_sided=wilcox.test(Xv[yv==1,g], Xv[yv==0,g], exact=FALSE)$p.value,
             P_one_sided_lower=wilcox.test(Xv[yv==1,g], Xv[yv==0,g], alternative="less", exact=FALSE)$p.value) })) %>%
  mutate(direction_replicated = log2FC_BPD_vs_non < 0,
         q_BH_one_sided = p.adjust(P_one_sided_lower,"BH")) %>% arrange(-AUC_locked_direction)
cat("\n== Candidate genes in the validation cohort (direction locked: lower in BPD) ==\n")
print(rep %>% mutate(across(where(is.numeric), ~signif(.x,3))), row.names=FALSE)
cat(sprintf("direction replicated for %d of 9 genes (sign test p = %.3g)\n",
            sum(rep$direction_replicated), binom.test(sum(rep$direction_replicated), 9, alternative="greater")$p.value))

# ---- 2. locked models from GSE32472 -----------------------------------
d <- readRDS(file.path(REV,"revision_data.rds")); Xd <- d$genes9[,G]; yd <- d$y
zd <- scale(Xd); zv <- scale(Xv)                          # within-cohort standardisation
locked <- lapply(c(LASSO=1, `Elastic net`=0.5, Ridge=0), function(a) {
  set.seed(2026); f <- cv.glmnet(zd, yd, family="binomial", alpha=a, foldid=strat_folds(yd,10,2026), standardize=FALSE)
  as.numeric(coef(f, s="lambda.min"))[-1] })
score <- lapply(locked, function(b) as.numeric(zv %*% b))
score$`9-gene mean score (unweighted)` <- -rowMeans(zv)     # lower expression -> higher risk
ext <- do.call(rbind, lapply(names(score), function(k) {
  r <- roc(yv, score[[k]], quiet=TRUE, direction="<"); ci <- as.numeric(ci.auc(r))
  data.frame(Model=k, n_genes=if (k %in% names(locked)) sum(abs(locked[[k]])>1e-8) else 9,
             AUC_external=as.numeric(auc(r)), lo=ci[1], hi=ci[3],
             P_vs_0.5=wilcox.test(score[[k]][yv==1], score[[k]][yv==0], alternative="greater", exact=FALSE)$p.value) }))
cat("\n== Locked GSE32472 models applied to GSE220135 (no refitting) ==\n")
print(ext, row.names=FALSE, digits=3)

# ---- 3. adjusted association of ICOS -------------------------------------
# ICOS has zero reads in 2 non-BPD samples (VST floor, z = -4.3) despite normal
# CD4 T-cell fractions -- a dropout that dominates a linear fit.  The primary
# model therefore uses rank-based normal scores, consistent with the rank-based
# AUC; the linear z-score and a zero-count exclusion are reported alongside.
icos_raw <- cnt["ICOS", meta$gsm]
ns <- function(v) qnorm((rank(v) - 0.5) / length(v))
dv <- data.frame(y=yv, icos_ns=ns(Xv[,"ICOS"]), icos_z=as.numeric(scale(Xv[,"ICOS"])),
                 ga=meta$ga, bw100=meta$bw/100, male=as.integer(meta$sex=="M"),
                 gran=meta$gran, cd4=meta$cd4, cd8=meta$cd8, zero=icos_raw==0)
cat(sprintf("\nICOS zero-count samples: %d (BPD %d, non-BPD %d)\n", sum(dv$zero), sum(dv$zero & dv$y==1), sum(dv$zero & dv$y==0)))
orr <- function(m, term, lab) { s <- summary(m)$coefficients; ci <- suppressMessages(confint.default(m))
  data.frame(Model=lab, n=nobs(m), OR_ICOS_per_SD=exp(s[term,1]), lo=exp(ci[term,1]), hi=exp(ci[term,2]), P=s[term,4]) }
adj <- rbind(
  orr(glm(y~icos_ns, binomial, dv), "icos_ns", "Rank-based ICOS, unadjusted"),
  orr(glm(y~icos_ns+ga+bw100+male, binomial, dv), "icos_ns", "Rank-based ICOS + GA, birth weight, sex"),
  orr(glm(y~icos_ns+ga+bw100+male+gran+cd4+cd8, binomial, dv), "icos_ns", "Rank-based ICOS + GA, BW, sex + granulocyte/CD4/CD8 %"),
  orr(glm(y~icos_z, binomial, dv), "icos_z", "Linear ICOS z-score, unadjusted (sensitive to 2 zero-count samples)"),
  orr(glm(y~icos_z+ga+bw100+male, binomial, dv), "icos_z", "Linear ICOS z-score + GA, BW, sex"),
  orr(glm(y~icos_z, binomial, dv[!dv$zero,]), "icos_z", "Linear ICOS z-score, zero-count samples excluded"),
  orr(glm(y~icos_z+ga+bw100+male, binomial, dv[!dv$zero,]), "icos_z", "Linear ICOS z-score + GA, BW, sex, zero-count samples excluded"))
cat("\n== ICOS and BPD in GSE220135, logistic regression (OR per SD) ==\n"); print(adj, row.names=FALSE, digits=3)
cat(sprintf("\nSpearman ICOS vs estimated CD4 T-cell %%: %.2f\n", cor(Xv[,"ICOS"], meta$cd4, method="spearman", use="complete.obs")))

# ---- 4. sensitivity: outcome-blind library QC --------------------------
# Rule: exclude libraries whose log total count is < -2.5 SD from the mean.
# Chosen on library metrics only (blind to BPD status); primary analysis keeps all 68.
libsz <- colSums(cnt); lz <- (log(libsz) - mean(log(libsz))) / sd(log(libsz))
qc_ok <- lz >= -2.5
cat(sprintf("\nLibrary QC: %d excluded (%s; BPD %d), library sizes %s reads\n", sum(!qc_ok),
            paste(names(libsz)[!qc_ok], collapse=", "), sum(yv[!qc_ok]),
            paste(format(round(libsz[!qc_ok]/1e6, 2), nsmall=2), "M", collapse=", ")))
sens <- do.call(rbind, lapply(names(score), function(k) {
  r <- roc(yv[qc_ok], score[[k]][qc_ok], quiet=TRUE, direction="<"); ci <- as.numeric(ci.auc(r))
  data.frame(Model=k, AUC_all68=ext$AUC_external[ext$Model==k], AUC_QC=as.numeric(auc(r)), lo_QC=ci[1], hi_QC=ci[3]) }))
cat("\n== Sensitivity: locked models after library QC ==\n"); print(sens, row.names=FALSE, digits=3)
dq <- dv[qc_ok, ]; dq$icos_ns <- ns(Xv[qc_ok, "ICOS"])
adjq <- rbind(orr(glm(y~icos_ns, binomial, dq), "icos_ns", "QC-passed: rank-based ICOS, unadjusted"),
              orr(glm(y~icos_ns+ga+bw100+male, binomial, dq), "icos_ns", "QC-passed: rank-based ICOS + GA, BW, sex"))
print(adjq, row.names=FALSE, digits=3)
adj <- rbind(adj, adjq)
repq <- sapply(G, function(g) as.numeric(auc(roc(yv[qc_ok], Xv[qc_ok,g], quiet=TRUE, direction=">"))))
rep$AUC_after_QC <- as.numeric(repq[rep$Gene])

saveRDS(list(meta=meta, Xv=Xv, rep=rep, ext=ext, adj=adj, score=score, locked=locked,
             sens=sens, qc_ok=qc_ok, libsz=libsz),
        file.path(REV,"results_validation.rds"))
write.csv(rep, file.path(REV,"tables","TableS_validation_genes.csv"), row.names=FALSE)
write.csv(merge(ext, sens[,c("Model","AUC_QC","lo_QC","hi_QC")], by="Model"), file.path(REV,"tables","TableS_validation_models.csv"), row.names=FALSE)
write.csv(adj, file.path(REV,"tables","TableS_validation_ICOS_adjusted.csv"), row.names=FALSE)
