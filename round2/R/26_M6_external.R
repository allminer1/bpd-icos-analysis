# =====================================================================
# Round 2 / Phase 6 -- Reviewer 3 M6: ICOS and the external-validation statistics (GSE220135, day 14)
#   a) paired DeLong: unweighted 9-gene score / ridge / elastic net vs ICOS-only (BH across 3) + bootstrap ΔAUC CI
#   b) transformation sensitivity of single-gene AUCs (VST, z-score, rank-based normal scores) and of the adjusted ICOS OR
# Scores are the locked round-1 scores (results_validation.rds); nothing is refitted.
# =====================================================================
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # placeholders contain – Δ ρ ≥; a C locale would escape them
set.seed(20261011)
REV <- Sys.getenv("BPD_REV", "."); R2 <- file.path(REV, "round2")
suppressPackageStartupMessages({library(pROC); library(jsonlite)})
sink(file.path(R2, "logs", "26_M6_external.log"), split = TRUE); cat("Phase 6 run:", format(Sys.time()), "\n")
V <- readRDS(file.path(REV, "results_validation.rds")); S <- readRDS(file.path(R2, "data", "r2_objects.rds"))
PH <- file.path(R2, "tables", "placeholders_R2.json"); PHL <- fromJSON(PH)
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.3f", p))
y <- V$meta$y; Xv <- V$Xv; G <- colnames(Xv); B <- 2000

# consistency: the round-1 VST equals the round-2 rebuild (Phase 0)
cat(sprintf("max |round-1 VST - round-2 VST| over the 9 genes: %.2e\n", max(abs(Xv - t(S$v$vst[G, V$meta$gsm])))))

icos_only <- -as.numeric(scale(Xv[, "ICOS"]))
sc <- list(`ICOS only` = icos_only, `9-gene mean score (unweighted)` = V$score$`9-gene mean score (unweighted)`,
           Ridge = V$score$Ridge, `Elastic net` = V$score$`Elastic net`)
roc_ <- function(s, yy = y) roc(yy, s, quiet = TRUE, direction = "<")
cat(sprintf("AUC ICOS-only %.4f vs published LASSO score %.4f (identical by construction: %s)\n",
            as.numeric(auc(roc_(icos_only))), as.numeric(auc(roc_(V$score$LASSO))),
            isTRUE(all.equal(as.numeric(auc(roc_(icos_only))), as.numeric(auc(roc_(V$score$LASSO)))))))

# ---- a) paired DeLong + stratified bootstrap ΔAUC
i1 <- which(y == 1); i0 <- which(y == 0)
boots <- replicate(B, c(sample(i1, replace = TRUE), sample(i0, replace = TRUE)))
fast_auc <- function(s, yy) { r <- rank(s); n1 <- sum(yy); n0 <- length(yy) - n1; (sum(r[yy == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
cmp <- do.call(rbind, lapply(names(sc)[-1], function(k) {
  r1 <- roc_(sc[[k]]); r0 <- roc_(sc$`ICOS only`); t <- roc.test(r1, r0, paired = TRUE, method = "delong")
  bd <- apply(boots, 2, function(ix) fast_auc(sc[[k]][ix], y[ix]) - fast_auc(sc$`ICOS only`[ix], y[ix]))
  data.frame(model = k, AUC_model = as.numeric(auc(r1)), AUC_ICOS = as.numeric(auc(r0)), dAUC = as.numeric(auc(r1)) - as.numeric(auc(r0)),
             boot_lo = quantile(bd, .025), boot_hi = quantile(bd, .975), DeLong_Z = unname(t$statistic), DeLong_P = t$p.value, B = B) }))
cmp$q_BH <- p.adjust(cmp$DeLong_P, "BH"); rownames(cmp) <- NULL
cat("\n== a) Paired DeLong vs ICOS-only in GSE220135 (n = 68; 14 BPD) ==\n"); print(cmp, row.names = FALSE, digits = 3)
write.csv(cmp, file.path(R2, "tables", "R2_M6_delong_vs_ICOS.csv"), row.names = FALSE)
put <- function(key, k) { r <- cmp[cmp$model == k, ]
  PHL[[key]] <<- sprintf("AUC %.3f vs %.3f (ΔAUC %+.3f, bootstrap 95%% CI %+.3f to %+.3f; DeLong P = %s, BH q = %s)",
                         r$AUC_model, r$AUC_ICOS, r$dAUC, r$boot_lo, r$boot_hi, fmt_p(r$DeLong_P), fmt_p(r$q_BH)) }
put("M6.delong_score_vs_ICOS", "9-gene mean score (unweighted)"); put("M6.delong_ridge_vs_ICOS", "Ridge"); put("M6.delong_en_vs_ICOS", "Elastic net")

# ---- b) transformation sensitivity
rn <- function(v) qnorm((rank(v) - 0.5) / length(v))
tr <- do.call(rbind, lapply(G, function(g) { a <- function(v) as.numeric(auc(roc(y, v, quiet = TRUE, direction = ">")))
  data.frame(gene = g, AUC_VST = a(Xv[, g]), AUC_zscore = a(as.numeric(scale(Xv[, g]))), AUC_rank_normal = a(rn(Xv[, g]))) }))
tr$identical <- apply(tr[, 2:4], 1, function(z) diff(range(z)) < 1e-12)
cat("\n== b) Single-gene AUCs under monotone transformations ==\n"); print(tr, row.names = FALSE, digits = 4)
adj <- V$adj[V$adj$Model %in% c("Linear ICOS z-score + GA, BW, sex", "Rank-based ICOS + GA, birth weight, sex",
                                 "Linear ICOS z-score + GA, BW, sex, zero-count samples excluded"), ]
cat("\n   Adjusted ICOS OR per SD (GA + BW + sex), round-1 object:\n"); print(adj, row.names = FALSE, digits = 3)
write.csv(tr, file.path(R2, "tables", "R2_M6_transformation_AUC.csv"), row.names = FALSE)
f3 <- function(m) { r <- adj[adj$Model == m, ]; sprintf("%.2f (%.2f–%.2f; P = %s, n = %d)", r$OR_ICOS_per_SD, r$lo, r$hi, fmt_p(r$P), r$n) }
PHL[["M6.transform_AUC_identical"]] <- sprintf("%d of 9 genes have identical AUCs under VST, z-score and rank-normal scores", sum(tr$identical))
PHL[["M6.ICOS_OR_adjusted_3ways"]] <- sprintf("linear VST, all samples %s; rank-based normal scores %s; zero-count samples excluded %s",
  f3("Linear ICOS z-score + GA, BW, sex"), f3("Rank-based ICOS + GA, birth weight, sex"), f3("Linear ICOS z-score + GA, BW, sex, zero-count samples excluded"))
cat("\nReused keys: M1.module_OR_220135_adj =", PHL[["M1.module_OR_220135_adj"]], "| M6.camera9_220135_P =", PHL[["M6.camera9_220135_P"]], "\n")
saveRDS(list(cmp = cmp, tr = tr, adj = adj, boots_B = B), file.path(R2, "data", "phase6_results.rds"))
write(toJSON(PHL, auto_unbox = TRUE, pretty = TRUE), PH); sink()
