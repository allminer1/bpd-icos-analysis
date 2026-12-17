# =====================================================================
# Round 2 / Phase 8 (R part) -- Reviewer 3 M8: surrogate variables and array scan dates
# (UMAP, cluster drivers and the severity gradient were run in py/27_M7_M8_python.py; this script adds what needs R/CEL files)
# Usage: Rscript 28_M8_sva_scandate.R [sva|scandate]
# =====================================================================
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # placeholders contain – Δ ρ ≥; a C locale would escape them
set.seed(20261011)
REV <- Sys.getenv("BPD_REV", "."); R2 <- file.path(REV, "round2")
suppressPackageStartupMessages({library(limma); library(splines); library(sva); library(jsonlite); library(pROC)})
MODE <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "sva"
S <- readRDS(file.path(R2, "data", "r2_objects.rds")); P2 <- readRDS(file.path(R2, "data", "phase2_results.rds"))
d <- S$d; cl <- S$clin95; down65 <- S$down65
PH <- file.path(R2, "tables", "placeholders_R2.json"); PHL <- fromJSON(PH); put <- function(k, v) PHL[[k]] <<- v
cv <- data.frame(y = factor(ifelse(d$y == 1, "bpd", "cont"), levels = c("cont", "bpd")), ga = cl$ga_weeks,
                 bw100 = cl$birthweight_g / 100, male = cl$male, day = cl$day)
um <- read.csv(file.path(R2, "tables", "R2_M8_umap_coordinates.csv")); stopifnot(identical(um$gsm, d$gsm))

if (MODE == "sva") {
  sink(file.path(R2, "logs", "28_M8_sva.log"), split = TRUE); cat("Phase 8 SVA run:", format(Sys.time()), "\n")
  M95 <- normalizeBetweenArrays(d$probes, method = "quantile"); sym <- d$probe_sym[rownames(M95)]
  gene_level <- function(tt) { tt <- tt[order(tt$P.Value), ]; tt[!duplicated(tt$sym), ] }
  calls <- function(tt) { s <- tt$adj.P.Val < 0.05 & abs(tt$logFC) >= 0.5
    list(down = unique(tt$sym[s & tt$logFC < 0]), up = unique(tt$sym[s & tt$logFC > 0])) }
  run <- function(des) { tt <- topTable(eBayes(lmFit(M95, des)), coef = "ybpd", number = Inf, sort.by = "none"); tt$sym <- sym[rownames(tt)]; tt[!is.na(tt$sym), ] }
  one <- function(mod, mod0, label) {
    set.seed(20261011); n <- num.sv(M95, mod, method = "be", seed = 20261011)
    sv <- if (n > 0) sva(M95, mod, mod0, n.sv = n)$sv else NULL
    if (!is.null(sv)) { sv <- as.matrix(sv); colnames(sv) <- paste0("SV", seq_len(ncol(sv))) }
    C0 <- calls(run(mod)); C1 <- calls(run(cbind(mod, sv)))
    cat(sprintf("\n[%s] n.sv = %d | without SVs: %d down / %d up, overlap with 65 = %d | with SVs: %d down / %d up, overlap with 65 = %d\n",
                label, n, length(C0$down), length(C0$up), sum(down65 %in% C0$down), length(C1$down), length(C1$up), sum(down65 %in% C1$down)))
    list(n = n, sv = sv, C0 = C0, C1 = C1) }
  modA1 <- model.matrix(~ y + ns(ga, df = 3) + bw100 + male + day, cv); modA0 <- modA1[, colnames(modA1) != "ybpd"]
  A <- one(modA1, modA0, "A1 + SVs (primary)")
  U <- one(model.matrix(~ y, cv), model.matrix(~ 1, cv), "unadjusted + SVs (sensitivity)")
  # what do the SVs capture?
  assoc <- function(sv) if (is.null(sv)) NULL else do.call(rbind, lapply(colnames(sv), function(k) {
    v <- list(`UMAP cluster` = um$cluster, `GSM order` = seq_along(d$gsm), `LM22 T` = P2$lin1$T, `LM22 Gran` = P2$lin1$Gran,
              `LM22 Mono/Mac` = P2$lin1$MonoMac, `pan-T score` = P2$mk32[, "panT"], `neutrophil score` = P2$mk32[, "neut"], GA = cl$ga_weeks, BPD = d$y)
    data.frame(SV = k, variable = names(v), spearman = sapply(v, function(x) cor(sv[, k], x, method = "spearman"))) }))
  aA <- assoc(A$sv); aU <- assoc(U$sv)
  cat("\nSV associations (Spearman), A1 SVs:\n"); print(reshape(aA, idvar = "variable", timevar = "SV", direction = "wide"), row.names = FALSE, digits = 2)
  if (!is.null(aU)) { cat("\nSV associations, unadjusted-model SVs:\n"); print(reshape(aU, idvar = "variable", timevar = "SV", direction = "wide"), row.names = FALSE, digits = 2) }
  out <- data.frame(model = c("A1", "A1 + SVs", "unadjusted", "unadjusted + SVs"), n_sv = c(0, A$n, 0, U$n),
                    n_down = c(length(A$C0$down), length(A$C1$down), length(U$C0$down), length(U$C1$down)),
                    n_up = c(length(A$C0$up), length(A$C1$up), length(U$C0$up), length(U$C1$up)),
                    overlap65 = c(sum(down65 %in% A$C0$down), sum(down65 %in% A$C1$down), sum(down65 %in% U$C0$down), sum(down65 %in% U$C1$down)))
  write.csv(out, file.path(R2, "tables", "R2_M8_sva.csv"), row.names = FALSE); write.csv(rbind(aA, aU), file.path(R2, "tables", "R2_M8_sva_associations.csv"), row.names = FALSE)
  put("M8.n_sv", as.character(A$n)); put("M8.n_overlap_SVA", as.character(sum(down65 %in% A$C1$down)))
  put("M8.sva_unadj_text", sprintf("with %d surrogate variables estimated without covariates, %d of the 65 genes remained in the unadjusted model", U$n, sum(down65 %in% U$C1$down)))
  top <- function(k) { r <- aA[aA$SV == k & aA$variable != "BPD", ]; r[which.max(abs(r$spearman)), ] }
  t1 <- top("SV1"); t2 <- top("SV2"); g2 <- aA[aA$SV == "SV2" & aA$variable == "GA", "spearman"]
  stopifnot(t1$variable == "UMAP cluster", t2$variable %in% c("LM22 Gran", "LM22 T", "pan-T score", "neutrophil score"))
  sp <- function(k, v) aA[aA$SV == k & aA$variable == v, "spearman"]
  put("M8.sva_text", sprintf("SV1 tracked the two UMAP clusters (ρ = %.2f with cluster membership) and SV2 the balance of T cells and granulocytes (ρ = %.2f with the LM22 T-cell and %.2f with the granulocyte fraction; %.2f with gestational age), so the surrogate variables absorb cell composition",
      sp("SV1", "UMAP cluster"), sp("SV2", "LM22 T"), sp("SV2", "LM22 Gran"), sp("SV2", "GA")))
  saveRDS(list(A = A, U = U, assoc = rbind(aA, aU), out = out), file.path(R2, "data", "phase8_sva.rds"))
  write(toJSON(PHL, auto_unbox = TRUE, pretty = TRUE), PH); sink()
}

if (MODE == "scandate") {
  sink(file.path(R2, "logs", "28_M8_scandate.log"), split = TRUE); cat("Phase 8 scan-date run:", format(Sys.time()), "\n")
  fs <- list.files(file.path(R2, "data", "cel"), pattern = "CEL.gz$", full.names = TRUE); fg <- sub("_.*", "", basename(fs))
  stopifnot(setequal(fg, d$gsm)); fs <- fs[match(d$gsm, fg)]
  sd <- as.POSIXct(sapply(fs, function(f) affyio::read.celfile.header(f, info = "full")$ScanDate), format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  day <- as.Date(sd); days <- as.numeric(day - min(day)); batch <- factor(format(day))
  cat(sprintf("95 CEL headers read; scans on %d different days, %s to %s\n", nlevels(batch), min(day), max(day)))
  print(table(scan_day = batch, cluster = um$cluster, BPD = d$y))
  M95 <- normalizeBetweenArrays(d$probes, method = "quantile"); pca <- prcomp(t(M95), center = TRUE)
  ve <- pca$sdev^2 / sum(pca$sdev^2); ord <- seq_along(d$gsm); pc1 <- pca$x[, 1] * sign(cor(pca$x[, 1], ord, method = "s")); pc2 <- pca$x[, 2]
  cat(sprintf("PCA check vs Python run: PC1 %.0f%% of variance (Python 24%%), rho(PC1, GSM order) = %.2f (Python 0.72)\n", 100 * ve[1], cor(pc1, ord, method = "s")))
  auc2 <- function(x) { a <- as.numeric(auc(roc(um$cluster, x, quiet = TRUE, direction = "<"))); max(a, 1 - a) }
  eta2 <- function(f) summary(lm(um$cluster ~ f))$r.squared
  sv <- readRDS(file.path(R2, "data", "phase8_sva.rds"))$A$sv
  tab <- data.frame(variable = c("scan date (days since first scan)", "GSM order"),
                    AUC_cluster = c(auc2(days), auc2(ord)),
                    P_cluster = c(wilcox.test(days ~ um$cluster, exact = FALSE)$p.value, wilcox.test(ord ~ um$cluster, exact = FALSE)$p.value),
                    rho_PC1 = c(cor(days, pc1, method = "s"), cor(ord, pc1, method = "s")),
                    rho_SV1 = c(cor(days, sv[, 1], method = "s"), cor(ord, sv[, 1], method = "s")),
                    rho_with_GSM_order = c(cor(days, ord, method = "s"), 1))
  tab$eta2_scan_day_batches <- c(eta2(batch), NA)
  bp <- fisher.test(table(batch, d$y), simulate.p.value = TRUE, B = 1e5)$p.value
  ga <- kruskal.test(cl$ga_weeks ~ batch)$p.value
  cat("\n"); print(tab, row.names = FALSE, digits = 3)
  cat(sprintf("scan-day batches vs BPD: Fisher P = %.3f (simulated, B = 1e5); vs GA: Kruskal P = %.3f; scan-day batches explain %.0f%% of cluster membership (eta^2)\n", bp, ga, 100 * eta2(batch)))
  out <- data.frame(gsm = d$gsm, scan_datetime = format(sd, "%Y-%m-%d %H:%M"), scan_day = format(day), cluster = um$cluster, bpd = d$y)
  write.csv(out, file.path(R2, "tables", "R2_M8_scandates.csv"), row.names = FALSE)
  summ <- data.frame(tab, scan_days = nlevels(batch), first_scan = format(min(day)), last_scan = format(max(day)), P_scanday_vs_BPD = bp, P_scanday_vs_GA = ga)
  write.csv(summ, file.path(R2, "tables", "R2_M8_scandate_summary.csv"), row.names = FALSE)
  saveRDS(list(sd = sd, batch = batch, tab = tab, bp = bp, ga = ga), file.path(R2, "data", "phase8_scandate.rds"))
  sink()
}
