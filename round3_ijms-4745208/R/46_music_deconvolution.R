# =====================================================================
# Round 3 (ijms-4745208) / Reviewer 2, comment 2: MuSiC with a multi-infant neonatal reference (sensitivity to reference choice)
#   Reference: GSE271413 pseudobulk per infant x cell type (py/45_music_reference.py).
#   Bulk: GSE220135 day-14 whole-blood RNA-seq, depositors' gene-level counts (68 libraries).
#   The basis is built from the per-infant pseudobulk exactly as MuSiC::music_basis does from cells
#   (relative abundance per subject -> mean and cross-subject variance; mean library size per cell), and each bulk sample is
#   fitted with MuSiC's own estimator (music.iter; iter.max = 1000, nu = 1e-4, eps = 0.01), as in MuSiC::music_prop.
#   Fractions are relative to the cell types present in the reference (see the coverage line in logs/45_music_reference.log).
# Environment: R with MuSiC 0.2.0 (conda r-music).
# =====================================================================
set.seed(20261217)
REV <- Sys.getenv("BPD_REV", "."); R2 <- file.path(REV, "round2"); R3 <- file.path(REV, "round3_ijms-4745208")
suppressPackageStartupMessages(library(MuSiC))
music_iter <- get("music.iter", envir = asNamespace("MuSiC"))
sink(file.path(R3, "logs", "46_music.log"), split = TRUE); cat("Run:", format(Sys.time()), "| MuSiC", as.character(packageVersion("MuSiC")), "\n")
pb <- read.csv(gzfile(file.path(R3, "data", "R3_music_pseudobulk_counts.csv.gz")), row.names = 1, check.names = FALSE)
gr <- read.csv(file.path(R3, "data", "R3_music_pseudobulk_groups.csv"), stringsAsFactors = FALSE)
stopifnot(identical(colnames(pb), gr$key)); pb <- as.matrix(pb)
MIN_INF <- 3
cts <- names(which(table(gr$celltype) >= MIN_INF))
cat("Reference cell types with >=", MIN_INF, "infants:", paste(sprintf("%s (%d infants, %d cells)", cts, as.integer(table(gr$celltype)[cts]),
    sapply(cts, function(k) sum(gr$n_cells[gr$celltype == k]))), collapse = "; "), "\n")
basis <- function(use_ct) {
  th <- lapply(use_ct, function(k) { j <- gr$celltype == k; t(t(pb[, j, drop = FALSE]) / colSums(pb[, j, drop = FALSE])) })
  M.theta <- sapply(th, rowMeans); Sigma <- sapply(th, function(x) apply(x, 1, var)); colnames(M.theta) <- colnames(Sigma) <- use_ct
  M.S <- sapply(use_ct, function(k) mean(gr$sum_counts[gr$celltype == k] / gr$n_cells[gr$celltype == k]))
  list(D = t(t(M.theta) * M.S), M.S = M.S, Sigma = Sigma) }
S <- readRDS(file.path(R2, "data", "r2_objects.rds")); mv <- S$v$meta; bulk <- S$v$counts[, mv$gsm]; rm(S); invisible(gc())
hb <- grep("^HB[ABDEGMQZ][0-9]*$", rownames(bulk), value = TRUE); mt_rp <- grep("^MT-|^RP[SL][0-9]", rownames(bulk), value = TRUE)
cat(sprintf("Haemoglobin genes (%s) carry a median of %.0f%% (range %.0f-%.0f%%) of the bulk counts.\n", paste(hb, collapse = ", "),
            100 * median(colSums(bulk[hb, ]) / colSums(bulk)), 100 * min(colSums(bulk[hb, ]) / colSums(bulk)), 100 * max(colSums(bulk[hb, ]) / colSums(bulk))))
# marker genes come from the REFERENCE only: for each cell type the ntop genes with the largest log2 ratio of mean relative
# abundance to the highest other cell type (haemoglobin, mitochondrial and ribosomal-protein genes excluded; mean abundance >= 1e-5)
mk_from_ref <- function(use_ct, ntop, min_theta = 1e-5) {
  b <- basis(use_ct); th <- t(t(b$D) / b$M.S); th <- th[!(rownames(th) %in% c(hb, mt_rp)) & rownames(th) %in% rownames(bulk), ]
  unique(unlist(lapply(use_ct, function(k) { oth <- apply(th[, setdiff(use_ct, k), drop = FALSE], 1, max)
    sc <- log2((th[, k] + 1e-7) / (oth + 1e-7)); sc[th[, k] < min_theta] <- -Inf; names(sort(sc, decreasing = TRUE))[1:ntop] }))) }
deconv <- function(use_ct, genes = NULL, tag) {
  b <- basis(use_ct); g <- intersect(rownames(b$D)[rowSums(b$D) > 0], rownames(bulk)[rowMeans(bulk) != 0]); if (!is.null(genes)) g <- intersect(genes, g)
  Y <- t(t(bulk[g, ]) / colSums(bulk[g, ])); D1 <- b$D[g, ]; Sg <- b$Sigma[g, ]
  P <- t(sapply(seq_len(ncol(Y)), function(i) { k <- Y[, i] != 0
    r <- music_iter(Y[k, i], D1[k, ], b$M.S, Sg[k, ], iter.max = 1000, nu = 1e-04, eps = 0.01, centered = FALSE, normalize = FALSE); c(r$p.weight, R2 = r$R.squared) }))
  rownames(P) <- colnames(Y); colnames(P) <- c(use_ct, "R2"); P <- as.data.frame(P); m <- complete.cases(mv$cd4t_pct)
  sp <- function(a, b) suppressWarnings(cor(a[m], b[m], method = "spearman"))
  attr(P, "summary") <- data.frame(variant = tag, cell_types = length(use_ct), genes = length(g), median_R2 = median(P$R2), zero_CD4 = sum(P[["CD4 T"]] == 0), zero_CD8 = sum(P[["CD8 T"]] == 0),
    rho_CD4 = sp(P[["CD4 T"]], mv$cd4t_pct), rho_CD8 = sp(P[["CD8 T"]], mv$cd8t_pct), rho_T = sp(P[["CD4 T"]] + P[["CD8 T"]], mv$cd4t_pct + mv$cd8t_pct),
    rho_B = sp(P$B, mv$b_pct), rho_NK = sp(P$NK, mv$nk_pct), rho_mono = sp(P$Monocyte, mv$mono_pct), rho_gran = if ("Neutrophil" %in% use_ct) sp(P$Neutrophil, mv$gran_pct) else NA,
    rho_methCD4_musicCD8 = sp(P[["CD8 T"]], mv$cd4t_pct), rho_methCD8_musicCD4 = sp(P[["CD4 T"]], mv$cd8t_pct))
  P }
ct6 <- c("CD4 T", "CD8 T", "B", "NK", "Monocyte", "Neutrophil"); stopifnot(all(ct6 %in% cts))
# Variants. The choice among them is judged ONLY by agreement with the methylation estimates, never by the BPD association.
V <- list(`all reference types, all genes (MuSiC default)` = deconv(cts, NULL, "all reference types, all genes (MuSiC default)"),
          `6 leukocyte types, all genes except Hb/mito/ribosomal` = deconv(ct6, setdiff(rownames(bulk), c(hb, mt_rp)), "6 leukocyte types, all genes except Hb/mito/ribosomal"))
for (n in c(25, 50, 100, 200)) { tg <- sprintf("6 leukocyte types, top %d reference markers per type", n); V[[tg]] <- deconv(ct6, mk_from_ref(ct6, n), tg) }
SUMM <- do.call(rbind, lapply(V, attr, "summary")); rownames(SUMM) <- NULL
cat("\nMuSiC variants: fit and Spearman agreement with the methylation estimates (61 paired infants)\n"); print(SUMM, digits = 2, row.names = FALSE)
write.csv(SUMM, file.path(R3, "tables", "R3_MU1_music_variants_summary.csv"), row.names = FALSE)
PRIMARY <- "6 leukocyte types, top 100 reference markers per type"
out <- data.frame(gsm = mv$gsm, y = mv$y, V[[PRIMARY]], check.names = FALSE)
for (n in c(25, 50, 200)) { x <- V[[sprintf("6 leukocyte types, top %d reference markers per type", n)]][, c("CD4 T", "CD8 T")]; names(x) <- sprintf("m%d: %s", n, names(x)); out <- cbind(out, x) }
d0 <- V[[1]][, c("CD4 T", "CD8 T", "Erythroid", "Neutrophil")]; names(d0) <- paste0("default: ", names(d0)); out <- cbind(out, d0)
write.csv(out, file.path(R3, "tables", "R3_MU1_music_fractions_GSE220135.csv"), row.names = FALSE)
writeLines(mk_from_ref(ct6, 100), file.path(R3, "tables", "R3_MU1_music_marker_genes_top100.txt"))
cat("\nPrimary variant (", PRIMARY, "): median estimated fraction by group\n"); print(round(sapply(ct6, function(k) tapply(V[[PRIMARY]][[k]], mv$y, median)), 3))
writeLines(capture.output(sessionInfo()), file.path(R3, "logs", "sessionInfo_46_deconv_env.txt"))
sink()
