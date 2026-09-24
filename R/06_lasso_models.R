if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- Sys.getenv("BPD_PROJECT_ROOT", ".")
# =====================================================================
# FINAL Stage 6 -- two models, run identically
#   Model 1 : 4 microRNAs        internal cohort,     n = 41
#   Model 2 : 9 candidate genes  GSE32472 timeline B, n = 95
#
# 1. LASSO logistic regression (L1) for penalisation of secondary features
# 2. Feature importance: |beta| from LASSO + Mean Decrease Gini (random forest)
# 3. Validation: 10-fold cross-validation, ROC/AUC, sensitivity/specificity
# 4. Nomogram and DCA (script 03)
# Feature selection is performed inside training folds only.
# =====================================================================
FN <- file.path(PROJECT_ROOT, "models")
source(file.path(FN,"ml_core.R"))
suppressPackageStartupMessages({library(dplyr); library(glmnet); library(randomForest)})

NFOLD <- 10; NREP <- 20; SEED <- 2026

run_model <- function(md, tag) {
  X <- md$X; y <- md$y; vars <- md$vars
  cat(sprintf("\n=====================================================\n%s\nCohort: %s | n=%d  BPD+=%d  BPD-=%d  predictors=%d  EPV=%.1f\n",
              md$name, md$cohort, length(y), sum(y), sum(1-y), ncol(X),
              min(sum(y),sum(1-y))/ncol(X)))

  # ---- 3. validation: single 10-fold and repeated 10-fold ------------
  fold1 <- strat_folds(y, NFOLD, SEED); p1 <- numeric(length(y))
  for (k in seq_len(NFOLD)) { te <- which(fold1==k); tr <- which(fold1!=k)
    p1[te] <- fit_predict(X[tr,,drop=FALSE], y[tr], X[te,,drop=FALSE], alpha=1)$p }
  auc_single <- as.numeric(pROC::auc(pROC::roc(y, p1, quiet=TRUE, direction="<")))

  cv <- nested_cv(X, y, alpha=1, n_rep=NREP, n_fold=NFOLD, seed=SEED)
  pf <- perf(y, cv$oof_mean)
  cat(sprintf("\n-- 10-fold cross-validation --\nsingle 10-fold AUC      : %.3f\nrepeated 10-fold AUC    : %.3f (SD %.3f over %d repeats)\npooled out-of-fold AUC  : %.3f (95%% CI %.3f-%.3f)\nSensitivity/Specificity : %.3f / %.3f   (threshold %.3f)\nPPV / NPV / accuracy    : %.3f / %.3f / %.3f\nBrier / calibration slope: %.3f / %.3f\n",
    auc_single, mean(cv$auc_rep,na.rm=TRUE), sd(cv$auc_rep,na.rm=TRUE), NREP,
    pf$AUC, pf$AUC_lo, pf$AUC_hi, pf$sens, pf$spec, pf$threshold,
    pf$PPV, pf$NPV, pf$accuracy, pf$Brier, pf$cal_slope))

  bo <- boot_optimism(X, y, alpha=1, B=500, seed=99)
  cat(sprintf("Bootstrap: apparent %.3f | optimism %.3f | corrected %.3f (%d resamples)\n",
              bo$auc_apparent, bo$optimism, bo$auc_corrected, bo$n_boot))
  pt <- perm_test(X, y, alpha=1, n_perm=500, n_fold=NFOLD,
                  obs_auc=mean(cv$auc_rep,na.rm=TRUE))
  cat(sprintf("Permutation test (500 shuffles): p = %.4f\n", pt$p_value))

  # ---- 1. final LASSO model ------------------------------------------
  mu <- colMeans(X); sdv <- apply(X,2,sd); Z <- scale(X,mu,sdv)
  set.seed(SEED)
  cvfit <- cv.glmnet(Z, y, family="binomial", alpha=1,
                     foldid=strat_folds(y,NFOLD,SEED), standardize=FALSE)
  lam <- cvfit$lambda.min
  cf  <- as.numeric(coef(cvfit, s=lam))
  coefs <- data.frame(Variable=c("(Intercept)", vars), Coefficient=cf) %>%
    mutate(OR_per_SD=ifelse(Variable=="(Intercept)", NA, exp(Coefficient)),
           Selected=ifelse(Variable=="(Intercept)","", ifelse(abs(Coefficient)>1e-8,"yes","no")))
  cat(sprintf("\n-- Final LASSO model (lambda.min = %.4f) --\n", lam))
  print(coefs, row.names=FALSE, digits=3)
  sel <- vars[abs(cf[-1])>1e-8]
  cat(sprintf("Selected: %s\n", paste(sel, collapse=", ")))

  # ---- 2. feature importance -----------------------------------------
  bs <- boot_stability(X, y, alpha=1, B=500, seed=7)
  set.seed(SEED)
  rf <- randomForest(x=as.data.frame(X), y=factor(y, labels=c("BPD_neg","BPD_pos")),
                     ntree=2000, importance=TRUE)
  mdg <- rf$importance[, "MeanDecreaseGini"]
  mda <- rf$importance[, "MeanDecreaseAccuracy"]
  imp <- data.frame(Variable=vars,
                    beta_abs=abs(as.numeric(cf[-1])),
                    OR_per_SD=exp(as.numeric(cf[-1])),
                    MeanDecreaseGini=as.numeric(mdg[vars]),
                    MeanDecreaseAccuracy=as.numeric(mda[vars]),
                    cv_selection=as.numeric(cv$sel_freq[vars]),
                    boot_selection=as.numeric(bs[vars])) %>%
    mutate(rank_beta=rank(-beta_abs, ties.method="min"),
           rank_gini=rank(-MeanDecreaseGini, ties.method="min"),
           rank_mean=(rank_beta+rank_gini)/2) %>%
    arrange(rank_mean, rank_beta)
  cat("\n-- Feature importance --\n"); print(imp, row.names=FALSE, digits=3)
  cat(sprintf("Random forest OOB error: %.1f%%\n", 100*rf$err.rate[nrow(rf$err.rate),"OOB"]))
  rf_auc <- as.numeric(pROC::auc(pROC::roc(y, rf$votes[,"BPD_pos"], quiet=TRUE, direction="<")))
  cat(sprintf("Random forest OOB AUC  : %.3f\n", rf_auc))

  # ---- univariate description ----------------------------------------
  # AUC is reported direction-corrected (>= 0.5) with the direction stated,
  # because every candidate here is lower in BPD+ than in BPD-.
  uni <- do.call(rbind, lapply(vars, function(v) {
    r <- pROC::roc(y, X[,v], quiet=TRUE, direction="auto"); ci <- as.numeric(pROC::ci.auc(r))
    mp <- mean(X[y==1,v]); mn <- mean(X[y==0,v])
    data.frame(Variable=v, AUC=as.numeric(pROC::auc(r)), AUC_lo=ci[1], AUC_hi=ci[3],
               mean_BPDpos=mp, mean_BPDneg=mn, difference=mp-mn,
               direction=ifelse(mp<mn,"lower in BPD+","higher in BPD+"),
               P=wilcox.test(X[,v]~y, exact=FALSE)$p.value) })) %>%
    mutate(q_BH=p.adjust(P,"BH")) %>% arrange(-AUC)
  cat("\n-- Univariate discrimination --\n"); print(uni, row.names=FALSE, digits=3)

  res <- list(md=md, cv=cv, perf=pf, auc_single=auc_single, boot=bo, perm=pt,
              cvfit=cvfit, lambda=lam, coefs=coefs, sel=sel, imp=imp, uni=uni,
              rf=rf, rf_auc=rf_auc, Z=Z, mu=mu, sdv=sdv, X=X, y=y, vars=vars)
  saveRDS(res, file.path(FN,"results",sprintf("%s.rds",tag)))
  n <- ifelse(tag=="model1","1","2")
  write.csv(data.frame(Metric=c("n","BPD+","BPD-","Predictors",
      "AUC single 10-fold","AUC repeated 10-fold (mean)","AUC SD across repeats",
      "AUC pooled out-of-fold","95% CI lower","95% CI upper",
      "Sensitivity","Specificity","PPV","NPV","Accuracy","Threshold",
      "Brier score","Calibration slope","Calibration intercept",
      "AUC apparent","Bootstrap optimism","AUC optimism-corrected",
      "Permutation P","Random forest OOB AUC"),
    Value=c(length(y),sum(y),sum(1-y),ncol(X),
      round(c(auc_single, mean(cv$auc_rep,na.rm=TRUE), sd(cv$auc_rep,na.rm=TRUE),
        pf$AUC,pf$AUC_lo,pf$AUC_hi,pf$sens,pf$spec,pf$PPV,pf$NPV,pf$accuracy,pf$threshold,
        pf$Brier,pf$cal_slope,pf$cal_intercept,
        bo$auc_apparent,bo$optimism,bo$auc_corrected,pt$p_value,rf_auc),3))),
    file.path(FN,"tables",sprintf("Table_%s1_performance_model%s.csv",n,n)), row.names=FALSE)
  write.csv(coefs, file.path(FN,"tables",sprintf("Table_%s2_coefficients_model%s.csv",n,n)), row.names=FALSE)
  write.csv(imp,   file.path(FN,"tables",sprintf("Table_%s3_importance_model%s.csv",n,n)), row.names=FALSE)
  write.csv(uni,   file.path(FN,"tables",sprintf("Table_%s4_univariate_model%s.csv",n,n)), row.names=FALSE)
  res
}

for (tag in c("model1","model2")) {
  f <- file.path(FN,"data",paste0(tag,".rds"))
  if (file.exists(f)) run_model(readRDS(f), tag)
  else cat(sprintf("\n[skipped] %s -- %s not found\n", tag, f))
}
cat("\nDone.\n")
