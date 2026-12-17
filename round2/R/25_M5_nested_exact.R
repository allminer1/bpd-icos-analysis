# =====================================================================
# Round 2 / Phase 5 -- Reviewer 3 M5: exact nested validation and full-pipeline permutation
# Inside every training fold: quantile normalisation + limma (training samples only) ->
# down-genes (BH q < 0.05, log2FC <= -0.5) ∩ real consensus target list (>= 2 resources,
# any of the 4 miRNAs; label-independent, from Phase 3) -> LASSO (inner 10-fold CV, lambda.min,
# as published; unpenalised logistic if a single gene) -> predict the held-out fold.
# Empty fold -> predict training prevalence.
# Usage: Rscript 25_M5_nested_exact.R [main|perm|timing] [n_perm]
# =====================================================================
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # placeholders contain – Δ ρ ≥; a C locale would escape them
set.seed(20261011)
REV <- Sys.getenv("BPD_REV", "."); R2 <- file.path(REV, "round2")
PROJECT_ROOT <- REV; source(file.path(REV, "R", "04_ml_core.R"))
suppressPackageStartupMessages({library(limma); library(splines); library(pROC); library(jsonlite); library(parallel); library(data.table)})
args <- commandArgs(TRUE); MODE <- if (length(args)) args[1] else "main"; NPERM <- if (length(args) > 1) as.integer(args[2]) else 1000

S <- readRDS(file.path(R2, "data", "r2_objects.rds")); P3 <- readRDS(file.path(R2, "data", "phase3_results.rds"))
d <- S$d; cl <- S$clin95; y0 <- d$y
TARGETS <- P3$G[t_cons == TRUE]$gene                       # label-independent consensus list
Pm <- d$probes; sym <- d$probe_sym[rownames(Pm)]; E <- d$expr
cv0 <- data.frame(ga = cl$ga_weeks, bw100 = cl$birthweight_g / 100, male = cl$male, day = cl$day)

# variant: "U" = quantile + limma (primary, user-confirmed rule; reproduces the 65 down-genes),
#          "A1" = same with A1 covariates, "U_vooma" = quantile + limma with vooma weights (GEO2R option; sensitivity)
fold_candidates <- function(tr, y, variant) {
  M <- normalizeBetweenArrays(Pm[, tr, drop = FALSE], method = "quantile")
  yy <- factor(y[tr], levels = c(0, 1))
  X <- if (variant == "A1") model.matrix(~ yy + ns(ga, df = 3) + bw100 + male + day, cv0[tr, ]) else model.matrix(~ yy)
  fit <- if (variant == "U_vooma") lmFit(vooma(M, X), X) else lmFit(M, X)
  tt <- topTable(eBayes(fit), coef = "yy1", number = Inf, sort.by = "none")
  dn <- unique(na.omit(sym[rownames(tt)[tt$adj.P.Val < 0.05 & tt$logFC <= -0.5]]))
  intersect(intersect(dn, TARGETS), rownames(E)) }

one_fold <- function(tr, te, y, variant) {
  cand <- fold_candidates(tr, y, variant)
  if (!length(cand)) return(list(p = rep(mean(y[tr]), length(te)), n = 0L, icos = FALSE, sel = character()))
  Xtr <- t(E[cand, tr, drop = FALSE]); Xte <- t(E[cand, te, drop = FALSE])
  f <- fit_predict(Xtr, y[tr], Xte, alpha = if (length(cand) == 1) NA else 1, lambda_rule = "lambda.min", inner_k = 10)
  sel <- names(f$coef)[abs(f$coef) > 1e-8]
  list(p = f$p, n = length(cand), icos = "ICOS" %in% sel, sel = sel) }

run_cv <- function(y, n_rep, n_fold, seed, variant, cores = NCORE) {
  jobs <- expand.grid(rep = seq_len(n_rep), fold = seq_len(n_fold))
  folds <- lapply(seq_len(n_rep), function(r) strat_folds(y, n_fold, seed + r))
  res <- mclapply(seq_len(nrow(jobs)), function(j) { r <- jobs$rep[j]; k <- jobs$fold[j]
    te <- which(folds[[r]] == k); tr <- which(folds[[r]] != k); o <- one_fold(tr, te, y, variant); o$te <- te; o$rep <- r; o }, mc.cores = cores)
  oof <- matrix(NA_real_, length(y), n_rep)
  for (o in res) oof[o$te, o$rep] <- o$p
  auc_rep <- apply(oof, 2, function(p) as.numeric(auc(roc(y, p, quiet = TRUE, direction = "<"))))
  list(oof = oof, auc_rep = auc_rep, n_cand = sapply(res, `[[`, "n"), icos = sapply(res, `[[`, "icos"),
       sel = unlist(lapply(res, `[[`, "sel")), n_folds = length(res)) }

fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.3f", p))

if (MODE == "timing") {
  t0 <- Sys.time(); o <- run_cv(y0, 1, 10, 20261011, "U", cores = 1); dt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("one 1x10-fold run, single core: %.1f s  ->  B = %d permutations on %d cores ~ %.0f min\n", dt, NPERM, NCORE, dt * NPERM / NCORE / 60))
  quit(save = "no")
}

if (MODE == "main") {
  sink(file.path(R2, "logs", "25_M5_nested_exact.log"), split = TRUE)
  cat("Phase 5 main run:", format(Sys.time()), "| consensus target list:", length(TARGETS), "genes\n")
  out <- list()
  for (tag in c("U", "A1", "U_vooma")) {
    r <- run_cv(y0, 20, 10, 20261011, tag)
    pf <- perf(y0, rowMeans(r$oof))
    cat(sprintf("\n[%s] pooled out-of-fold AUC %.3f (95%% CI %.3f-%.3f); per-repeat AUC 2.5-97.5%%: %.3f-%.3f; mean %.3f\n",
                tag, pf$AUC, pf$AUC_lo, pf$AUC_hi, quantile(r$auc_rep, .025), quantile(r$auc_rep, .975), mean(r$auc_rep)))
    cat(sprintf("     folds with no candidate: %d of %d | median candidates per fold %g (range %d-%d) | ICOS retained in %.0f%% of folds\n",
                sum(r$n_cand == 0), r$n_folds, median(r$n_cand), min(r$n_cand), max(r$n_cand), 100 * mean(r$icos)))
    tab <- sort(table(r$sel), decreasing = TRUE); cat("     genes selected (folds):", paste(names(tab), tab, sep = " ", collapse = ", "), "\n")
    out[[tag]] <- list(r = r, pf = pf)
  }
  saveRDS(out, file.path(R2, "data", "phase5_nested.rds"))
  PH <- file.path(R2, "tables", "placeholders_R2.json"); PHL <- fromJSON(PH)
  u <- out$U; a <- out$A1
  PHL[["M5.nested_AUC"]] <- sprintf("%.3f (95%% CI %.3f–%.3f; range across 20 repeats %.3f–%.3f)", u$pf$AUC, u$pf$AUC_lo, u$pf$AUC_hi, quantile(u$r$auc_rep, .025), quantile(u$r$auc_rep, .975))
  PHL[["M5.n_folds_empty"]] <- sprintf("%d of %d", sum(u$r$n_cand == 0), u$r$n_folds)
  PHL[["M5.ICOS_selected_pct"]] <- sprintf("%.0f%%", 100 * mean(u$r$icos))
  PHL[["M5.median_n_candidates"]] <- sprintf("%g (range %d–%d)", median(u$r$n_cand), min(u$r$n_cand), max(u$r$n_cand))
  PHL[["M5.nested_AUC_A1"]] <- if (all(a$r$n_cand == 0))
    sprintf("not estimable: no gene passed the A1-adjusted fold DE in any of %d folds, so the pipeline returns the training prevalence (no discrimination; the formal pooled AUC of %.3f reflects the known downward bias of prevalence-only cross-validated predictions)", a$r$n_folds, a$pf$AUC) else
    sprintf("%.3f (95%% CI %.3f–%.3f); %d of %d folds had no candidate gene", a$pf$AUC, a$pf$AUC_lo, a$pf$AUC_hi, sum(a$r$n_cand == 0), a$r$n_folds)
  vv <- out$U_vooma
  PHL[["M5.nested_AUC_vooma"]] <- sprintf("%.3f (95%% CI %.3f–%.3f); %d of %d folds had no candidate gene", vv$pf$AUC, vv$pf$AUC_lo, vv$pf$AUC_hi, sum(vv$r$n_cand == 0), vv$r$n_folds)
  write.csv(do.call(rbind, lapply(names(out), function(k) { o <- out[[k]]; data.frame(variant = k, pooled_AUC = o$pf$AUC, AUC_lo = o$pf$AUC_lo, AUC_hi = o$pf$AUC_hi,
    rep_AUC_mean = mean(o$r$auc_rep), rep_AUC_p2.5 = quantile(o$r$auc_rep, .025), rep_AUC_p97.5 = quantile(o$r$auc_rep, .975),
    folds = o$r$n_folds, folds_empty = sum(o$r$n_cand == 0), median_candidates = median(o$r$n_cand), min_candidates = min(o$r$n_cand),
    max_candidates = max(o$r$n_cand), ICOS_selected_pct = 100 * mean(o$r$icos)) })), file.path(R2, "tables", "R2_M5_nested_exact.csv"), row.names = FALSE)

  # ---- clinical vs clinical + ICOS (round-1 reproduction) vs clinical + module score
  # identical to repo/R/11_multivariable_stability_auc.R: d$clin covariates, unpenalised, 20 x 10-fold, seed 2026, same folds;
  # round 1 reported the mean per-repeat AUC; pooled AUC (mean out-of-fold prediction) and paired DeLong are given alongside
  mod <- as.numeric(scale(rowMeans(scale(d$genes9[, d$GENES9]))))
  dc <- d$clin; Xc <- cbind(ga = dc$ga_weeks, bw100 = dc$birthweight_g / 100, male = dc$male)
  XX <- list(clinical = Xc, `clinical + ICOS` = cbind(Xc, icos = d$genes9[, "ICOS"]), `clinical + module` = cbind(Xc, module = mod))
  CV <- lapply(XX, function(X) nested_cv(X, y0, alpha = NA, n_rep = 20, n_fold = 10, seed = 2026))
  rc <- lapply(CV, function(o) roc(y0, o$oof_mean, quiet = TRUE, direction = "<"))
  clin_tab <- do.call(rbind, lapply(names(CV), function(k) { o <- CV[[k]]; dA <- o$auc_rep - CV$clinical$auc_rep
    data.frame(model = k, AUC_mean_repeats = mean(o$auc_rep), AUC_pooled = as.numeric(auc(rc[[k]])),
               AUC_pooled_lo = perf(y0, o$oof_mean)$AUC_lo, AUC_pooled_hi = perf(y0, o$oof_mean)$AUC_hi,
               dAUC_vs_clinical = mean(dA), dAUC_p2.5 = quantile(dA, .025), dAUC_p97.5 = quantile(dA, .975),
               DeLong_P_vs_clinical = if (k == "clinical") NA else roc.test(rc$clinical, rc[[k]], method = "delong", paired = TRUE)$p.value) }))
  cat("\n== Clinical comparison (20 x 10-fold, unpenalised, seed 2026; round 1 reported 0.871 / 0.876, DeLong P = 0.82) ==\n")
  print(clin_tab, row.names = FALSE, digits = 3)
  write.csv(clin_tab, file.path(R2, "tables", "R2_M5_clinical_module_cv.csv"), row.names = FALSE)
  cm <- clin_tab[clin_tab$model == "clinical + module", ]; cc <- clin_tab[clin_tab$model == "clinical", ]
  PHL[["M5.clin_plus_module"]] <- sprintf("clinical model %.3f vs clinical + module score %.3f (ΔAUC %+.3f, 2.5–97.5%% across repeats %+.3f to %+.3f; DeLong P = %s)",
    cc$AUC_mean_repeats, cm$AUC_mean_repeats, cm$dAUC_vs_clinical, cm$dAUC_p2.5, cm$dAUC_p97.5, fmt_p(cm$DeLong_P_vs_clinical))
  write(toJSON(PHL, auto_unbox = TRUE, pretty = TRUE), PH); sink()
}

if (MODE == "perm") {
  obs <- readRDS(file.path(R2, "data", "phase5_nested.rds"))$U
  obs_auc <- as.numeric(auc(roc(y0, obs$r$oof[, 1], quiet = TRUE, direction = "<")))   # single 1x10-fold, same as each permutation
  t0 <- Sys.time()
  perm <- unlist(mclapply(seq_len(NPERM), function(i) { set.seed(20261011 + i); yp <- sample(y0)
    r <- run_cv(yp, 1, 10, 20261011 + 1000 * i, "U", cores = 1); r$auc_rep }, mc.cores = NCORE))
  Pv <- (1 + sum(perm >= obs_auc)) / (length(perm) + 1)
  saveRDS(list(perm = perm, obs_auc = obs_auc, P = Pv, minutes = as.numeric(difftime(Sys.time(), t0, units = "mins"))), file.path(R2, "data", "phase5_permutation.rds"))
}

if (MODE %in% c("perm", "perm_report")) {
  PP <- readRDS(file.path(R2, "data", "phase5_permutation.rds")); perm <- PP$perm
  # a permutation whose every fold is empty returns the training prevalence; its AUC is the same constant for every such permutation
  prev_auc <- readRDS(file.path(R2, "data", "phase5_nested.rds"))$A1$r$auc_rep[1]
  n_empty <- sum(abs(perm - prev_auc) < 1e-9)
  sink(file.path(R2, "logs", "25_M5_permutation.log"), split = TRUE)
  cat(sprintf("Full-pipeline permutation: B = %d (1 x 10-fold per permutation)%s\n", length(perm), if (!is.null(PP$minutes)) sprintf(", run time %.0f min", PP$minutes) else ""))
  cat(sprintf("observed AUC (repeat 1, 1 x 10-fold) = %.3f; null mean %.3f (95%% range %.3f-%.3f; max %.3f); P = %s\n",
              PP$obs_auc, mean(perm), quantile(perm, .025), quantile(perm, .975), max(perm), fmt_p(PP$P)))
  cat(sprintf("permutations in which no gene passed the fold DE in any fold (prediction = training prevalence, AUC %.3f): %d of %d\n", prev_auc, n_empty, length(perm)))
  PH <- file.path(R2, "tables", "placeholders_R2.json"); PHL <- fromJSON(PH)
  PHL[["M5.perm_B"]] <- as.character(length(perm)); PHL[["M5.perm_P"]] <- if (sum(perm >= PP$obs_auc) == 0) sprintf("%.4f (1/%d: no permutation reached the observed AUC; the minimum attainable with B = %d)", PP$P, length(perm) + 1, length(perm)) else fmt_p(PP$P)
  PHL[["M5.perm_null_mean"]] <- sprintf("%.3f (maximum %.3f); in %d of %d permutations no gene passed the fold-level DE threshold in any fold, so the pipeline returned the training prevalence", mean(perm), max(perm), n_empty, length(perm))
  PHL[["M5.perm_observed_AUC"]] <- sprintf("%.3f", PP$obs_auc)
  write(toJSON(PHL, auto_unbox = TRUE, pretty = TRUE), PH); sink()
}
