if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- Sys.getenv("BPD_PROJECT_ROOT", ".")
# =====================================================================
# 02 -- Run CIBERSORT (LM22, 1000 permutations) on the timeline-B subset
# =====================================================================

ROOT <- file.path(PROJECT_ROOT, "deconvolution")
source(file.path(ROOT, "cibersort_core.R"))
suppressPackageStartupMessages(library(ADAPTS))

set.seed(2026)

dat   <- readRDS(file.path(ROOT, "data", "gse32472_timelineB.rds"))
expr  <- dat$expr          # log2 RMA, genes x samples
pheno <- dat$pheno

# LM22 signature matrix (547 genes x 22 leukocyte subsets, Newman et al. 2015)
data("LM22", package = "ADAPTS")
sig <- as.matrix(LM22)
message(sprintf("LM22 signature: %d genes x %d cell types", nrow(sig), ncol(sig)))

# LM22 as shipped is in log space in ADAPTS? -- check and linearise if so
if (max(sig) < 50) {
  message("LM22 appears log2-scaled -> anti-logging to linear space")
  sig <- 2^sig
}

mix <- 2^expr             # linear space

message("\n== Running CIBERSORT ==")
t0  <- Sys.time()
res <- CIBERSORT(sig_matrix = sig, mixture = mix, perm = 1000, QN = FALSE,
                 n_cores = max(1L, parallel::detectCores() - 1L))
message(sprintf("elapsed: %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# tidy cell-type names
cellcols <- setdiff(colnames(res), c("P-value", "Correlation", "RMSE"))
pretty <- gsub("\\.+", " ", cellcols)
pretty <- gsub(" $", "", pretty)
pretty <- gsub("Tregs", "(Tregs)", pretty, fixed = TRUE)

out <- data.frame(Sample = rownames(res), res, check.names = FALSE)
out <- merge(pheno[, c("gsm","subject","day","group","bpd_label","sex",
                       "ga_weeks","birthweight_g")],
             out, by.x = "gsm", by.y = "Sample")

write.csv(out, file.path(ROOT, "results", "CIBERSORT_LM22_timelineB.csv"),
          row.names = FALSE)
saveRDS(list(res = res, out = out, cellcols = cellcols, pretty = pretty),
        file.path(ROOT, "results", "cibersort_results.rds"))

cat("\n== Deconvolution quality ==\n")
cat(sprintf("CIBERSORT p < 0.05 : %d / %d samples (%.0f%%)\n",
            sum(res$`P-value` < 0.05), nrow(res),
            100*mean(res$`P-value` < 0.05)))
cat(sprintf("Pearson R  : median %.3f (range %.3f-%.3f)\n",
            median(res$Correlation), min(res$Correlation), max(res$Correlation)))
cat(sprintf("RMSE       : median %.3f (range %.3f-%.3f)\n",
            median(res$RMSE), min(res$RMSE), max(res$RMSE)))

cat("\n== Mean fraction per group ==\n")
mm <- aggregate(out[, cellcols], by = list(group = out$group), FUN = mean)
print(t(round(mm[, -1], 4)))
