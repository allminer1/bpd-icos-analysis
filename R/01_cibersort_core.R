if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- Sys.getenv("BPD_PROJECT_ROOT", ".")
# =====================================================================
# CIBERSORT core algorithm -- local R implementation
# Faithful re-implementation of Newman et al., Nat Methods 2015;12:453-457
#   "Robust enumeration of cell subsets from tissue expression profiles"
# nu-support vector regression (linear kernel), nu in {0.25, 0.5, 0.75},
# best nu chosen by lowest RMSE; coefficients clipped at 0 and sum-normalised.
# Significance by Monte-Carlo permutation of the mixture (null R distribution).
# =====================================================================

suppressPackageStartupMessages({
  library(e1071)
  library(parallel)
})

# ---- Core deconvolution for one mixture vector -----------------------
CoreAlg <- function(X, y) {
  nus <- c(0.25, 0.50, 0.75)

  out <- lapply(nus, function(nu) {
    try(e1071::svm(X, y, type = "nu-regression", kernel = "linear",
                   nu = nu, scale = FALSE), silent = TRUE)
  })

  ok <- !vapply(out, inherits, logical(1), "try-error")
  if (!any(ok)) return(list(w = rep(NA_real_, ncol(X)), mix_rmse = NA_real_, mix_r = NA_real_))
  out <- out[ok]

  nusvm <- numeric(length(out))
  corrv <- numeric(length(out))

  for (t in seq_along(out)) {
    weights <- t(out[[t]]$coefs) %*% out[[t]]$SV
    weights[weights < 0] <- 0
    w <- weights / sum(weights)
    u <- sweep(X, MARGIN = 2, w, "*")
    k <- rowSums(u)
    nusvm[t] <- sqrt(mean((k - y)^2))
    corrv[t] <- cor(k, y)
  }

  mn <- which.min(nusvm)
  model <- out[[mn]]
  q <- t(model$coefs) %*% model$SV
  q[q < 0] <- 0
  w <- q / sum(q)

  list(w = as.numeric(w), mix_rmse = nusvm[mn], mix_r = corrv[mn])
}

# ---- Null distribution of R by permuting the mixture -----------------
doPerm <- function(perm, X, Y, n_cores = 1L, seed = 42L) {
  Ylist <- as.numeric(data.matrix(Y))
  ng <- nrow(X)

  one <- function(i) {
    set.seed(seed + i)
    yr <- Ylist[sample(length(Ylist), ng)]
    yr <- (yr - mean(yr)) / stats::sd(yr)
    CoreAlg(X, yr)$mix_r
  }

  if (n_cores > 1L) {
    d <- unlist(parallel::mclapply(seq_len(perm), one, mc.cores = n_cores))
  } else {
    d <- vapply(seq_len(perm), one, numeric(1))
  }
  sort(d)
}

# ---- Main entry point ------------------------------------------------
# sig_matrix : genes x cell-types (LM22), linear (non-log) space
# mixture    : genes x samples, linear (non-log) space
# perm       : number of permutations for the p-value (0 = skip)
CIBERSORT <- function(sig_matrix, mixture, perm = 1000, QN = FALSE,
                      n_cores = max(1L, parallel::detectCores() - 1L),
                      verbose = TRUE) {

  X <- data.matrix(sig_matrix)
  Y <- data.matrix(mixture)

  X <- X[order(rownames(X)), , drop = FALSE]
  Y <- Y[order(rownames(Y)), , drop = FALSE]

  # anti-log if the data still look log-transformed
  if (max(Y, na.rm = TRUE) < 50) {
    if (verbose) message("  mixture looks log2-scaled (max < 50) -> anti-logging")
    Y <- 2^Y
  }

  # optional quantile normalisation of the mixture (recommended OFF for
  # RNA-seq and for already-RMA-normalised arrays; see CIBERSORT docs)
  if (QN) {
    tmpc <- colnames(Y); tmpr <- rownames(Y)
    Y <- preprocessCore::normalize.quantiles(Y)
    colnames(Y) <- tmpc; rownames(Y) <- tmpr
  }

  # intersect genes
  common <- intersect(rownames(X), rownames(Y))
  if (verbose) message(sprintf("  signature genes: %d | matched in mixture: %d (%.1f%%)",
                               nrow(X), length(common), 100 * length(common) / nrow(X)))
  Xs <- X[common, , drop = FALSE]
  Ys <- Y[common, , drop = FALSE]

  # standardise signature matrix (global z-score, as in the original code)
  Xs <- (Xs - mean(Xs)) / stats::sd(as.vector(Xs))

  # null distribution
  nulldist <- NULL
  if (perm > 0) {
    if (verbose) message(sprintf("  building null distribution (%d permutations, %d cores)...",
                                 perm, n_cores))
    nulldist <- doPerm(perm, Xs, Ys, n_cores = n_cores)
  }

  # deconvolve each sample
  if (verbose) message(sprintf("  deconvolving %d samples...", ncol(Ys)))
  run_one <- function(j) {
    y <- Ys[, j]
    y <- (y - mean(y)) / stats::sd(y)
    r <- CoreAlg(Xs, y)
    pv <- if (!is.null(nulldist)) {
      1 - (which.min(abs(nulldist - r$mix_r)) / length(nulldist))
    } else NA_real_
    # exact empirical p: P(null R >= observed R)
    pv_emp <- if (!is.null(nulldist)) {
      (sum(nulldist >= r$mix_r) + 1) / (length(nulldist) + 1)
    } else NA_real_
    c(r$w, `P-value` = pv_emp, `Correlation` = r$mix_r, RMSE = r$mix_rmse)
  }

  res <- if (n_cores > 1L) {
    parallel::mclapply(seq_len(ncol(Ys)), run_one, mc.cores = n_cores)
  } else {
    lapply(seq_len(ncol(Ys)), run_one)
  }

  out <- do.call(rbind, res)
  colnames(out) <- c(colnames(Xs), "P-value", "Correlation", "RMSE")
  rownames(out) <- colnames(Ys)
  as.data.frame(out)
}
