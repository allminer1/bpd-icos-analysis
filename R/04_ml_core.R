if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- Sys.getenv("BPD_PROJECT_ROOT", ".")
# =====================================================================
# Modelling engine -- LASSO logistic regression with strict leakage control
#
# Every data-driven step (centring, scaling, penalty selection and therefore
# feature selection) is performed inside the outer training fold only.  The
# held-out fold is used once, for prediction.
# =====================================================================
suppressPackageStartupMessages({library(glmnet); library(pROC); library(parallel)})
NCORE <- max(1L, parallel::detectCores() - 1L)

strat_folds <- function(y, k, seed) {
  set.seed(seed); f <- integer(length(y))
  for (lv in unique(y)) { i <- which(y == lv); f[i] <- sample(rep_len(seq_len(k), length(i))) }
  f
}

fit_predict <- function(Xtr, ytr, Xte, alpha = 1, lambda_rule = "lambda.min", inner_k = 10) {
  mu <- colMeans(Xtr); sdv <- apply(Xtr, 2, stats::sd)
  sdv[sdv == 0 | !is.finite(sdv)] <- 1
  Ztr <- scale(Xtr, mu, sdv); Zte <- scale(Xte, mu, sdv)
  if (is.na(alpha)) {
    d <- data.frame(y = ytr, Ztr, check.names = FALSE)
    m <- suppressWarnings(glm(y ~ ., data = d, family = binomial))
    p <- suppressWarnings(predict(m, newdata = data.frame(Zte, check.names = FALSE), type = "response"))
    co <- coef(m)[-1]; names(co) <- colnames(Xtr)
    return(list(p = as.numeric(p), coef = co, lambda = NA_real_))
  }
  nf <- max(3L, min(inner_k, floor(min(table(ytr)))))
  cv <- tryCatch(glmnet::cv.glmnet(Ztr, ytr, family = "binomial", alpha = alpha,
           foldid = strat_folds(ytr, nf, seed = 7), type.measure = "deviance",
           standardize = FALSE), error = function(e) NULL)
  if (is.null(cv)) return(list(p = rep(mean(ytr), nrow(Zte)),
      coef = setNames(rep(0, ncol(Xtr)), colnames(Xtr)), lambda = NA_real_))
  lam <- cv[[lambda_rule]]
  co <- as.numeric(coef(cv, s = lam))[-1]; names(co) <- colnames(Xtr)
  list(p = as.numeric(predict(cv, newx = Zte, s = lam, type = "response")),
       coef = co, lambda = lam)
}

# repeated stratified K-fold cross-validation
nested_cv <- function(X, y, alpha = 1, n_rep = 20, n_fold = 10, seed = 2026,
                      lambda_rule = "lambda.min") {
  n <- length(y); oof <- matrix(NA_real_, n, n_rep)
  sel <- matrix(0, n_rep*n_fold, ncol(X), dimnames = list(NULL, colnames(X)))
  cfs <- matrix(NA_real_, n_rep*n_fold, ncol(X), dimnames = list(NULL, colnames(X)))
  aucs <- numeric(n_rep); r <- 0L
  for (rep_i in seq_len(n_rep)) {
    fold <- strat_folds(y, n_fold, seed = seed + rep_i)
    for (k in seq_len(n_fold)) {
      te <- which(fold == k); tr <- which(fold != k)
      f <- fit_predict(X[tr,,drop=FALSE], y[tr], X[te,,drop=FALSE], alpha, lambda_rule)
      oof[te, rep_i] <- f$p; r <- r + 1L
      sel[r,] <- as.integer(abs(f$coef) > 1e-8); cfs[r,] <- f$coef
    }
    aucs[rep_i] <- tryCatch(as.numeric(pROC::auc(pROC::roc(y, oof[,rep_i], quiet=TRUE, direction="<"))),
                            error = function(e) NA_real_)
  }
  list(oof = oof, oof_mean = rowMeans(oof, na.rm=TRUE), auc_rep = aucs,
       sel_freq = colMeans(sel), coef_mean = colMeans(cfs, na.rm=TRUE), y = y)
}

perf <- function(y, p) {
  r <- pROC::roc(y, p, quiet=TRUE, direction="<"); ci <- as.numeric(pROC::ci.auc(r, method="delong"))
  eps <- 1e-6; lp <- qlogis(pmin(pmax(p, eps), 1-eps))
  slope <- tryCatch(coef(glm(y ~ lp, family=binomial))[2], error=function(e) NA_real_)
  inter <- tryCatch(coef(glm(y ~ offset(lp), family=binomial))[1], error=function(e) NA_real_)
  co <- pROC::coords(r, "best", best.method="youden", transpose=FALSE)
  ppv <- tryCatch(pROC::coords(r, co$threshold[1], ret="ppv", transpose=FALSE)$ppv[1], error=function(e) NA_real_)
  npv <- tryCatch(pROC::coords(r, co$threshold[1], ret="npv", transpose=FALSE)$npv[1], error=function(e) NA_real_)
  data.frame(AUC=as.numeric(pROC::auc(r)), AUC_lo=ci[1], AUC_hi=ci[3], Brier=mean((p-y)^2),
             cal_slope=as.numeric(slope), cal_intercept=as.numeric(inter),
             threshold=co$threshold[1], sens=co$sensitivity[1], spec=co$specificity[1],
             PPV=ppv, NPV=npv, accuracy=mean((p >= co$threshold[1]) == y))
}

boot_optimism <- function(X, y, alpha=1, B=500, seed=99, lambda_rule="lambda.min") {
  app <- fit_predict(X, y, X, alpha, lambda_rule)
  auc_app <- as.numeric(pROC::auc(pROC::roc(y, app$p, quiet=TRUE, direction="<")))
  idxs <- lapply(seq_len(B), function(b){ set.seed(seed+b); sample(length(y), replace=TRUE) })
  one <- function(i) {
    if (length(unique(y[i])) < 2) return(NA_real_)
    fb <- fit_predict(X[i,,drop=FALSE], y[i], X[i,,drop=FALSE], alpha, lambda_rule)
    fo <- fit_predict(X[i,,drop=FALSE], y[i], X,                alpha, lambda_rule)
    a1 <- tryCatch(as.numeric(pROC::auc(pROC::roc(y[i], fb$p, quiet=TRUE, direction="<"))), error=function(e) NA_real_)
    a2 <- tryCatch(as.numeric(pROC::auc(pROC::roc(y,    fo$p, quiet=TRUE, direction="<"))), error=function(e) NA_real_)
    a1 - a2 }
  opt <- unlist(parallel::mclapply(idxs, one, mc.cores=NCORE)); opt <- opt[is.finite(opt)]
  o <- mean(opt, na.rm=TRUE)
  list(auc_apparent=auc_app, optimism=o, auc_corrected=auc_app-o, n_boot=length(opt))
}

boot_stability <- function(X, y, alpha=1, B=500, seed=7, lambda_rule="lambda.min") {
  idxs <- lapply(seq_len(B), function(b){ set.seed(seed+b); sample(length(y), replace=TRUE) })
  one <- function(i) { if (length(unique(y[i]))<2) return(rep(NA_real_, ncol(X)))
    as.integer(abs(fit_predict(X[i,,drop=FALSE], y[i], X[i,,drop=FALSE], alpha, lambda_rule)$coef) > 1e-8) }
  M <- do.call(rbind, parallel::mclapply(idxs, one, mc.cores=NCORE))
  M <- M[stats::complete.cases(M),,drop=FALSE]
  setNames(colMeans(M), colnames(X))
}

perm_test <- function(X, y, alpha=1, n_perm=500, n_fold=10, seed=5, lambda_rule="lambda.min", obs_auc) {
  one <- function(i) {
    set.seed(seed*1000L+i); ys <- sample(y)
    fold <- strat_folds(ys, n_fold, seed=seed+i); p <- numeric(length(ys))
    for (k in seq_len(n_fold)) { te <- which(fold==k); tr <- which(fold!=k)
      p[te] <- fit_predict(X[tr,,drop=FALSE], ys[tr], X[te,,drop=FALSE], alpha, lambda_rule)$p }
    tryCatch(as.numeric(pROC::auc(pROC::roc(ys,p,quiet=TRUE,direction="<"))), error=function(e) 0.5) }
  null <- unlist(parallel::mclapply(seq_len(n_perm), one, mc.cores=NCORE))
  list(null=null, p_value=(sum(null >= obs_auc)+1)/(n_perm+1))
}

dca <- function(y, p, thresholds = seq(0.05, 0.80, by=0.01)) {
  n <- length(y); prev <- mean(y)
  do.call(rbind, lapply(thresholds, function(pt) {
    pred <- p >= pt; tp <- sum(pred & y==1); fp <- sum(pred & y==0)
    data.frame(threshold=pt, model=tp/n - (fp/n)*(pt/(1-pt)),
               treat_all=prev - (1-prev)*(pt/(1-pt)), treat_none=0) }))
}
