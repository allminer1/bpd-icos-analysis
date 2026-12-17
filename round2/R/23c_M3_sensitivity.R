# =====================================================================
# Phase 3 sensitivity analyses (run AFTER the pre-specified verdict; they do not change it,
# they show how robust it is). Reported in full per CLAUDE.md rule 3.
#   S1 the up-gene control under the same matched-null procedure as the down-genes
#   S2 matched null per miRNA family and per resource subset
#   S3 multiplicity across the three families for the genome-wide shift
#   S4 random gene sets of 60 drawn from the whole universe with the same bin structure
#      (how often does a T-cell-unrelated set reach P < 0.05?)
# =====================================================================
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # placeholders contain – Δ ρ ≥; a C locale would escape them
set.seed(20261011)
R2 <- file.path(Sys.getenv("BPD_REV", "."), "round2")
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
sink(file.path(R2, "logs", "23c_M3_sensitivity.log"), split = TRUE); cat("Phase 3 sensitivity run:", format(Sys.time()), "\n")
P3 <- readRDS(file.path(R2, "data", "phase3_results.rds")); G <- copy(P3$G)
PH <- file.path(R2, "tables", "placeholders_R2.json"); PHL <- fromJSON(PH); put <- function(k, v) PHL[[k]] <<- v
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.3f", p))
B <- 10000
MIR <- c("hsa-let-7b-5p","hsa-let-7c-5p","hsa-miR-27a-3p","hsa-miR-182-5p")
G[, t_TS_DB := Reduce(`|`, lapply(MIR, function(m) G[[paste0("TS_", m)]] | G[[paste0("DB_", m)]]))]
G[, t_MW := Reduce(`|`, lapply(MIR, function(m) G[[paste0("MW_", m)]]))]

matched <- function(set_col, tcols, B) {
  obs_genes <- G[get(set_col) == TRUE]$gene
  pool <- split(G[get(set_col) == FALSE]$gene, G[get(set_col) == FALSE]$bin); need <- table(G[get(set_col) == TRUE]$bin)
  tv <- lapply(tcols, function(t) setNames(G[[t]], G$gene))
  null <- t(replicate(B, { s <- unlist(lapply(names(need), function(b) sample(pool[[b]], need[[b]], replace = length(pool[[b]]) < need[[b]])))
    sapply(tv, function(v) sum(v[s])) }))
  if (length(tcols) == 1) null <- matrix(null, ncol = 1)
  obs <- sapply(tv, function(v) sum(v[obs_genes]))
  data.frame(gene_set = set_col, target_def = tcols, n = length(obs_genes), observed = obs, null_mean = colMeans(null),
             null_lo = apply(null, 2, quantile, .025), null_hi = apply(null, 2, quantile, .975),
             empirical_P = (1 + colSums(sweep(null, 2, obs, ">="))) / (B + 1), B = B) }
tcols <- c("t_any", "t_cons", "any_let7", "any_miR27a", "any_miR182", "t_TS_DB", "t_MW")
M <- rbind(matched("down", tcols, B), matched("up", tcols, B))
cat("\n== S1/S2. Matched-null tests, down-genes and up-gene control, by target definition ==\n"); print(M, row.names = FALSE, digits = 3)
write.csv(M, file.path(R2, "tables", "R2_M3_matched_null_sensitivity.csv"), row.names = FALSE)

sh <- P3$shift; s1 <- sh[sh$model == "A1", ]
s1$P_holm <- p.adjust(s1$P_one_sided_lower, "holm")
cat("\n== S3. Genome-wide shift under A1 with Holm correction across 3 families ==\n"); print(s1, row.names = FALSE, digits = 3)
cat(sprintf("   largest effect: %s beta = %.4f log2 units (fold change %.4f)\n", s1$family[which.min(s1$beta)], min(s1$beta), 2^min(s1$beta)))

# S4: how often does an arbitrary gene set with the same bin composition reach matched-null P < 0.05?
need <- table(G[down == TRUE]$bin); all_pool <- split(G$gene, G$bin); tv <- setNames(G$t_any, G$gene)
null_ref <- replicate(2000, { s <- unlist(lapply(names(need), function(b) sample(all_pool[[b]], need[[b]]))); sum(tv[s]) })
rand_sets <- replicate(500, { s <- unlist(lapply(names(need), function(b) sample(all_pool[[b]], need[[b]]))); sum(tv[s]) })
fpr <- mean(sapply(rand_sets, function(o) (1 + sum(null_ref >= o)) / (length(null_ref) + 1)) < 0.05)
cat(sprintf("\n== S4. Random bin-matched gene sets (n = 500): fraction reaching matched-null P < 0.05 = %.3f (nominal 0.05) ==\n", fpr))

dn <- M[M$gene_set == "down" & M$target_def == "t_any", ]; up <- M[M$gene_set == "up" & M$target_def == "t_any", ]
put("M3.matched_up_control", sprintf("up-genes: observed %d vs matched-null mean %.1f (P = %s); down-genes: %d vs %.1f (P = %s)",
    up$observed, up$null_mean, fmt_p(up$empirical_P), dn$observed, dn$null_mean, fmt_p(dn$empirical_P)))
put("M3.shift_A1_holm", paste(sprintf("%s Holm-adjusted P = %s", s1$family, fmt_p(s1$P_holm)), collapse = "; "))
saveRDS(list(M = M, shiftA1 = s1, fpr = fpr), file.path(R2, "data", "phase3_sensitivity.rds"))
write(toJSON(PHL, auto_unbox = TRUE, pretty = TRUE), PH); sink()
