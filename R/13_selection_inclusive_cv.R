if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- Sys.getenv("BPD_PROJECT_ROOT", ".")
# =====================================================================
# R3.4 -- optimism from selecting candidate genes on the full dataset
#
# Published pipeline:  candidates = DE-down(all samples) AND target-predicted
#                      -> LASSO, 20 x 10-fold CV  -> AUC 0.818
# The DE step saw the samples later used as test folds (selection bias,
# Ambroise & McLachlan 2002; Varma & Simon 2006).
#
# The miRNA target filter is fixed and outcome-independent, so it is modelled
# as a random gene filter T* whose inclusion rate reproduces ~9 candidates
# among the full-data down-regulated genes.  For each T*:
#   LEAKY : DE on all 95 samples            -> candidates -> CV LASSO
#   HONEST: DE redone inside each training fold -> candidates -> LASSO -> test
# Optimism = LEAKY - HONEST.  A label-permutation arm measures pure selection
# bias (true AUC = 0.5).  DE reproduces GEO2R: quantile normalisation + limma,
# adj. p < 0.05 and log2FC <= -0.5 (127 transcripts / 65 down genes).
# =====================================================================
REV <- file.path(PROJECT_ROOT, "revision")
source(file.path(PROJECT_ROOT, "R", "04_ml_core.R"))
suppressPackageStartupMessages({library(limma); library(dplyr); library(parallel)})
d <- readRDS(file.path(REV,"revision_data.rds"))
P <- d$probes; sym <- d$probe_sym; y0 <- d$y; E <- t(d$expr)          # samples x genes
universe <- colnames(E)

de_down <- function(cols, y, topk = NULL) {
  M <- normalizeBetweenArrays(P[, cols, drop=FALSE], method="quantile")
  fit <- eBayes(lmFit(M, model.matrix(~ factor(y, levels=c(0,1)))))
  tt <- topTable(fit, coef=2, number=Inf, adjust.method="BH", sort.by="none")
  tt$sym <- sym[rownames(tt)]; tt <- tt[!is.na(tt$sym) & tt$sym %in% universe, ]
  tt <- tt[order(tt$t), ]                                   # most down-regulated first
  list(thr = unique(tt$sym[tt$adj.P.Val < 0.05 & tt$logFC <= -0.5]),
       rank = unique(tt$sym))
}
fitpred <- function(Xtr, ytr, Xte) {
  if (is.null(Xtr) || ncol(Xtr) == 0) return(rep(mean(ytr), nrow(Xte)))
  fit_predict(Xtr, ytr, Xte, alpha = if (ncol(Xtr) == 1) NA else 1)$p
}
auc <- function(y, p) as.numeric(pROC::auc(pROC::roc(y, p, quiet=TRUE, direction="<")))

NREP <- 5; NF <- 10; SEED <- 2026
folds <- lapply(1:NREP, function(r) strat_folds(y0, NF, SEED + r))

run_arm <- function(y, Tsets, mode = c("thr","topk"), k = 9, tag = "") {
  mode <- match.arg(mode)
  full <- de_down(seq_along(y), y)
  fold_de <- lapply(1:NREP, function(r) lapply(1:NF, function(f) de_down(which(folds[[r]] != f), y[folds[[r]] != f])))
  pick <- function(de, Tset) {
    if (mode == "thr") intersect(de$thr, Tset) else head(de$rank[de$rank %in% Tset], k) }
  res <- lapply(Tsets, function(Tset) {
    cf <- pick(full, Tset)
    leak <- honest <- numeric(NREP); nh <- c()
    for (r in 1:NREP) { pl <- ph <- numeric(length(y))
      for (f in 1:NF) { te <- which(folds[[r]] == f); tr <- which(folds[[r]] != f)
        pl[te] <- fitpred(E[tr, cf, drop=FALSE], y[tr], E[te, cf, drop=FALSE])
        ch <- pick(fold_de[[r]][[f]], Tset); nh <- c(nh, length(ch))
        ph[te] <- fitpred(E[tr, ch, drop=FALSE], y[tr], E[te, ch, drop=FALSE]) }
      leak[r] <- auc(y, pl); honest[r] <- auc(y, ph) }
    c(n_full = length(cf), n_fold_mean = mean(nh), leaky = mean(leak), honest = mean(honest)) })
  out <- as.data.frame(do.call(rbind, res)); out$optimism <- out$leaky - out$honest; out$arm <- tag
  out
}

# ---- target filter calibrated to the published pipeline ---------------
full_true <- de_down(seq_along(y0), y0)
pi_T <- 9 / length(full_true$thr)
cat(sprintf("full-data down-regulated genes (n=95): %d ; 9 candidates present: %d/9 ; target-filter rate = %.3f\n",
            length(full_true$thr), sum(d$GENES9 %in% full_true$thr), pi_T))

set.seed(99); NT <- 100
Tsets <- lapply(1:NT, function(i) universe[runif(length(universe)) < pi_T])

cat("\n[1] true labels, published threshold rule, random target filter (100 sets) ...\n")
A1 <- run_arm(y0, Tsets, "thr", tag = "true labels, threshold rule")
cat("[2] true labels, no target filter (all DE-down genes) ...\n")
A2 <- run_arm(y0, list(universe), "thr", tag = "true labels, all DE-down genes")
cat("[3] true labels, top-9 rule ...\n")
A3 <- run_arm(y0, Tsets[1:30], "topk", tag = "true labels, top-9 rule")

cat("[4] permuted labels, top-9 rule (pure selection bias; truth = 0.5) ...\n")
NP <- 20
A4 <- do.call(rbind, mclapply(1:NP, function(i) {
  set.seed(500 + i); yp <- sample(y0)
  run_arm(yp, Tsets[i], "topk", tag = "permuted labels, top-9 rule") }, mc.cores = NCORE))

summ <- function(A) data.frame(arm = A$arm[1], n_sets = nrow(A),
  candidates_full = mean(A$n_full), candidates_fold = mean(A$n_fold_mean),
  AUC_leaky = mean(A$leaky), AUC_honest = mean(A$honest),
  optimism = mean(A$optimism), opt_lo = quantile(A$optimism, .025), opt_hi = quantile(A$optimism, .975))
S <- rbind(summ(A1), summ(A2), summ(A3), summ(A4))
cat("\n== Selection-inclusive nested CV ==\n"); print(S, row.names = FALSE, digits = 3)
cat(sprintf("\nReported AUC 0.818 minus mean optimism (threshold rule) = %.3f\n", 0.818 - mean(A1$optimism)))
cat(sprintf("Share of random target sets whose HONEST AUC >= 0.80: %.0f%%\n", 100*mean(A1$honest >= 0.80)))

saveRDS(list(S = S, A1 = A1, A2 = A2, A3 = A3, A4 = A4, pi_T = pi_T), file.path(REV, "results_R3_4.rds"))
write.csv(S, file.path(REV, "tables", "R3_4_selection_inclusive_cv.csv"), row.names = FALSE)
