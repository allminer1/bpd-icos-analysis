# =====================================================================
# R REPLICATION of Phase 7 (primary run: py/27_M7_M8_python.py, which writes the M7 placeholders).
# Reproduces every number of the Python run; adds transcript-cluster-level percentiles (R2_TASKS wording) and the
# combined |rho| >= 0.3 & q < 0.05 count used by the naming rule. Writes no placeholders.
# Round 2 / Phase 7 -- Reviewer 3 M7: is the LIS an inflammation index or a myeloid-content proxy?
#   7a expression percentiles of the LIS genes; 7b partial Spearman of the 9 genes with LIS adjusted for GA + myeloid content;
#   7c GA-adjusted group difference; 7d pre-specified naming rule (LIS vs "myeloid-associated expression score", MAES)
# =====================================================================
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # placeholders contain – Δ ρ ≥; a C locale would escape them
set.seed(20261011)
REV <- Sys.getenv("BPD_REV", "."); R2 <- file.path(REV, "round2")
suppressPackageStartupMessages({library(ppcor); library(jsonlite)})
sink(file.path(R2, "logs", "27_M7_LIS_R_replication.log"), split = TRUE); cat("Phase 7 run:", format(Sys.time()), "\n")
S <- readRDS(file.path(R2, "data", "r2_objects.rds")); P2 <- readRDS(file.path(R2, "data", "phase2_results.rds"))
d <- S$d; E <- d$expr; cl <- S$clin95; y <- d$y; G9 <- d$GENES9
put <- function(k, v) cat(sprintf("   [%s] %s\n", k, v))           # replication: print only, placeholders untouched
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.3f", p))
z <- function(v) (v - mean(v)) / sd(v)
LIS <- rowMeans(sapply(d$LIS6, function(g) z(E[g, ])))
cat(sprintf("LIS reproduced: median BPD+ %.3f, BPD- %.3f, Wilcoxon P = %.4f (manuscript 0.163 / -0.225, P = 0.0295)\n",
            median(LIS[y == 1]), median(LIS[y == 0]), wilcox.test(LIS[y == 1], LIS[y == 0], exact = FALSE)$p.value))

# ---- 7a expression percentiles
pm <- rowMeans(d$probes); pct_tc <- ecdf(pm); gm <- rowMeans(E); pct_g <- ecdf(gm)
REF <- c(d$LIS6, "ALB", "INS", "SFTPC", "CD3E", "HBB")
pc <- do.call(rbind, lapply(REF, function(g) { ids <- names(d$probe_sym)[which(d$probe_sym == g)]; ids <- intersect(ids, names(pm))
  b <- ids[which.max(pm[ids])]
  data.frame(gene = g, role = ifelse(g %in% d$LIS6, "LIS gene", ifelse(g %in% c("ALB","INS","SFTPC"), "not expected in blood", "high-expression reference")),
             n_clusters = length(ids), mean_log2_cluster = pm[b], pct_all_clusters = 100 * pct_tc(pm[b]),
             mean_log2_gene = if (g %in% rownames(E)) gm[g] else NA, pct_genes = if (g %in% rownames(E)) 100 * pct_g(gm[g]) else NA) }))
cat(sprintf("\n== 7a. Expression percentiles (mean log2 RMA; %d transcript clusters, %d genes) ==\n", length(pm), length(gm)))
print(pc, row.names = FALSE, digits = 3)
write.csv(pc, file.path(R2, "tables", "R2_M7_R_expression_percentiles_clusters.csv"), row.names = FALSE)
put("M7.cytokine_percentiles", paste0(paste(sprintf("%s %.0fth", pc$gene[1:6], pc$pct_all_clusters[1:6]), collapse = ", "),
    sprintf(" percentile of all transcript clusters (genes not expected in blood: ALB %.0fth, INS %.0fth, SFTPC %.0fth)",
            pc$pct_all_clusters[pc$gene == "ALB"], pc$pct_all_clusters[pc$gene == "INS"], pc$pct_all_clusters[pc$gene == "SFTPC"])))

# ---- 7b partial Spearman
adjsets <- list(`GA + neutrophil + monocyte marker scores` = cbind(ga = cl$ga_weeks, P2$mk32[, c("neut", "mono")]),
                `GA + CIBERSORT Gran + Mono/Mac` = cbind(ga = cl$ga_weeks, Gran = P2$lin1$Gran, MonoMac = P2$lin1$MonoMac))
PC <- do.call(rbind, lapply(names(adjsets), function(a) { Z <- adjsets[[a]]
  r <- do.call(rbind, lapply(G9, function(g) { t <- pcor.test(E[g, ], LIS, Z, method = "spearman")
    data.frame(adjustment = a, gene = g, rho_unadjusted = cor(E[g, ], LIS, method = "spearman"), partial_rho = t$estimate, P = t$p.value) }))
  r$q_BH <- p.adjust(r$P, "BH"); r }))
PC$meets_rule <- abs(PC$partial_rho) >= 0.3 & PC$q_BH < 0.05
cat("\n== 7b. Partial Spearman of the 9 genes with LIS ==\n"); print(PC, row.names = FALSE, digits = 3)
write.csv(PC, file.path(R2, "tables", "R2_M7_R_partial_correlations_rule.csv"), row.names = FALSE)
p1 <- PC[PC$adjustment == names(adjsets)[1], ]; p2 <- PC[PC$adjustment == names(adjsets)[2], ]
put("M7.partial_rho_range", sprintf("%.2f to %.2f after GA + neutrophil/monocyte marker scores (unadjusted %.2f to %.2f); %.2f to %.2f after GA + CIBERSORT granulocyte and monocyte/macrophage fractions",
    min(p1$partial_rho), max(p1$partial_rho), min(p1$rho_unadjusted), max(p1$rho_unadjusted), min(p2$partial_rho), max(p2$partial_rho)))
put("M7.n_partial_sig", sprintf("%d of 9 (|ρ| ≥ 0.3 and q < 0.05; CIBERSORT-fraction adjustment: %d of 9)", sum(p1$meets_rule), sum(p2$meets_rule)))

# ---- 7c GA-adjusted group difference
m <- lm(LIS ~ y + ga + bw100 + male + day, data.frame(LIS, y, ga = cl$ga_weeks, bw100 = cl$birthweight_g / 100, male = cl$male, day = cl$day))
b <- coef(summary(m))["y", ]; ci <- confint(m)["y", ]; sdL <- sd(LIS)
cat(sprintf("\n== 7c. lm(LIS ~ BPD + GA + BW + sex + day): BPD %.3f LIS units (95%% CI %.3f to %.3f; P = %.3f) = %.2f SD\n", b[1], ci[1], ci[2], b[4], b[1] / sdL))
put("M7.LIS_adj", sprintf("%+.2f SD (95%% CI %+.2f to %+.2f; P = %s)", b[1] / sdL, ci[1] / sdL, ci[2] / sdL, fmt_p(b[4])))

# ---- 7d naming rule
cyt_ok <- all(pc$pct_all_clusters[pc$gene %in% c("IL6", "TNF", "IL1B", "CXCL8")] > 50); cor_ok <- sum(p1$meets_rule) >= 7
verdict <- if (cyt_ok && cor_ok) "keep LIS" else "rename to MAES"
cat(sprintf("\n== 7d. Rule: partial-correlation criterion met: %s (%d of 9); IL6/TNF/IL1B/CXCL8 all above 50th percentile: %s -> %s\n",
            cor_ok, sum(p1$meets_rule), cyt_ok, verdict))
put("M7.verdict", verdict)
saveRDS(list(LIS = LIS, pc = pc, PC = PC, lm = m, verdict = verdict), file.path(R2, "data", "phase7_R_replication.rds"))
sink()
