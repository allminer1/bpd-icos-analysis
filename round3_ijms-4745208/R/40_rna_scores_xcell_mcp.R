# =====================================================================
# Round 3 (ijms-4745208) / Reviewer 2, comment 2
#   RNA-based abundance scores for comparison with the methylation estimates:
#     MCP-counter: "T cells", "CD8 T cells" (plus the other populations)
#     xCell:       "CD4+ T-cells", "CD8+ T-cells" (plus all 64 scores)
#   GSE220135 (whole-blood RNA-seq) and GSE32472 (Ficoll-enriched arrays) are scored SEPARATELY.
#   Output: one analysis table per cohort (data/R3_*_table.csv) used by py/41-43.
#
# Environment: R 4.4.x with xCell 1.1.0, MCPcounter 1.1.0 (conda: r-xcell, r-mcpcounter).
#   xCell 1.1.0 calls the pre-2.0 GSVA interface, so the raw ssGSEA step is re-implemented below with
#   GSVA::ssgseaParam (normalize = FALSE); transformScores() and spillOver() are xCell's own.
# Run: BPD_REV=/path/to/revision_ijms Rscript R/40_rna_scores_xcell_mcp.R
# =====================================================================
set.seed(20261217)
REV <- Sys.getenv("BPD_REV", ".")
R2 <- file.path(REV, "round2"); R3 <- file.path(REV, "round3_ijms-4745208")
suppressPackageStartupMessages({library(xCell); library(MCPcounter); library(GSVA); library(GSEABase); library(data.table)})
sink(file.path(R3, "logs", "40_rna_scores.log"), split = TRUE)
cat("Run:", format(Sys.time()), "| xCell", as.character(packageVersion("xCell")), "| MCPcounter", as.character(packageVersion("MCPcounter")),
    "| GSVA", as.character(packageVersion("GSVA")), "\n")
S  <- readRDS(file.path(R2, "data", "r2_objects.rds"))
P1 <- readRDS(file.path(R2, "data", "phase1_results.rds")); P2 <- readRDS(file.path(R2, "data", "phase2_results.rds"))
d <- S$d; G9 <- d$GENES9; mv <- S$v$meta

# ------------------------------------------------------------------ xCell with the current GSVA interface
xcell_scores <- function(expr, rnaseq) {
  data("xCell.data", package = "xCell")
  genes <- intersect(rownames(expr), xCell.data$genes)
  cat(sprintf("   xCell: %d of %d xCell genes present\n", length(genes), length(xCell.data$genes)))
  stopifnot(length(genes) >= 5000)
  ex <- apply(expr[genes, ], 2, rank)                                    # as in xCell::rawEnrichmentAnalysis
  gs <- geneIds(xCell.data$signatures)                                   # named list, one entry per signature
  sc <- gsva(ssgseaParam(ex, gs, normalize = FALSE, minSize = 1), verbose = FALSE)
  sc <- sc - apply(sc, 1, min)
  ct <- unlist(strsplit(rownames(sc), "%"))[seq(1, 3 * nrow(sc), 3)]
  agg <- aggregate(sc ~ ct, FUN = mean); rownames(agg) <- agg[, 1]; raw <- as.matrix(agg[, -1])
  fv <- if (rnaseq) xCell.data$spill$fv else xCell.data$spill.array$fv
  K  <- if (rnaseq) xCell.data$spill$K  else xCell.data$spill.array$K
  tr <- transformScores(raw, fv)
  spillOver(tr, K)
}

# ------------------------------------------------------------------ GSE220135 (whole blood, RNA-seq)
cat("\n[GSE220135]\n")
# TPM for all 68 day-14 libraries from the depositors' counts (the counts used everywhere else in the manuscript).
# NCBI's own TPM matrix lacks 3 of the 68 day-14 libraries (GSM6792077, GSM6792180, GSM6792182; two of them BPD), so it is
# used only to recover gene lengths: TPM = (count/L)/sum(count/L)*1e6, hence count/TPM = L x (sample constant);
# data/GSE220135_gene_relative_length_from_NCBI_counts_TPM.csv holds the per-gene median of that ratio (py/40_fetch_inputs.py).
len <- read.csv(file.path(R3, "data", "GSE220135_gene_relative_length_from_NCBI_counts_TPM.csv"), stringsAsFactors = FALSE)
len <- len[!duplicated(len$gene_symbol), ]
cnt <- S$v$counts[, mv$gsm]; g <- intersect(rownames(cnt), len$gene_symbol)
rpk <- cnt[g, ] / len$rel_length[match(g, len$gene_symbol)]
X <- t(t(rpk) / colSums(rpk)) * 1e6
cat(sprintf("   TPM from the depositors' counts: %d genes with a length, %d day-14 samples\n", nrow(X), ncol(X)))
xc22 <- xcell_scores(X, rnaseq = TRUE)
mcp22_tpm <- MCPcounter.estimate(log2(X + 1), featuresType = "HUGO_symbols")
mcp22_vst <- MCPcounter.estimate(S$v$vst, featuresType = "HUGO_symbols")          # authors' counts, DESeq2 VST (primary for MCP-counter)
cat("   MCP-counter (VST) vs MCP-counter (log2 TPM), Spearman: T cells",
    round(cor(mcp22_vst["T cells", ], mcp22_tpm["T cells", ], method = "s"), 3), "| CD8 T cells",
    round(cor(mcp22_vst["CD8 T cells", ], mcp22_tpm["CD8 T cells", ], method = "s"), 3), "\n")
D22 <- P2$D22
z <- function(x) as.numeric(scale(x))
T22 <- data.frame(gsm = mv$gsm, patient = mv$id, y = mv$y, ga = mv$ga, bw100 = mv$bw / 100, male = as.integer(mv$sex == "M"),
                  b = mv$b_pct, cd4t = mv$cd4t_pct, cd8t = mv$cd8t_pct, nk = mv$nk_pct, gran = mv$gran_pct, mono = mv$mono_pct, nrbc = mv$nrbc_pct,
                  module = D22$module, panT_rna = D22$panT_rna,
                  mcp_T = mcp22_vst["T cells", ], mcp_CD8 = mcp22_vst["CD8 T cells", ], mcp_cytolymph = mcp22_vst["Cytotoxic lymphocytes", ],
                  mcp_B = mcp22_vst["B lineage", ], mcp_NK = mcp22_vst["NK cells", ], mcp_mono = mcp22_vst["Monocytic lineage", ],
                  mcp_neut = mcp22_vst["Neutrophils", ],
                  xcell_CD4 = xc22["CD4+ T-cells", ], xcell_CD4naive = xc22["CD4+ naive T-cells", ], xcell_CD8 = xc22["CD8+ T-cells", ],
                  xcell_CD8naive = xc22["CD8+ naive T-cells", ], xcell_B = xc22["B-cells", ], xcell_NK = xc22["NK cells", ],
                  xcell_mono = xc22["Monocytes", ], xcell_neut = xc22["Neutrophils", ], xcell_ery = xc22["Erythrocytes", ],
                  t(S$v$vst[G9, ]), check.names = FALSE)
stopifnot(nrow(D22) == nrow(mv), all(D22$y == mv$y))
write.csv(T22, file.path(R3, "data", "R3_GSE220135_table.csv"), row.names = FALSE)
write.csv(round(xc22, 5), file.path(R3, "tables", "R3_xCell_all_scores_GSE220135.csv"))
write.csv(round(mcp22_vst, 4), file.path(R3, "tables", "R3_MCPcounter_all_scores_GSE220135.csv"))
cat("   xCell scores equal to zero: CD4+ T-cells", sum(T22$xcell_CD4 == 0), "| CD8+ T-cells", sum(T22$xcell_CD8 == 0),
    "| CD4+ naive", sum(T22$xcell_CD4naive == 0), "| CD8+ naive", sum(T22$xcell_CD8naive == 0), "of", nrow(T22), "\n")

# ------------------------------------------------------------------ GSE32472 (Ficoll-enriched fraction, Gene 1.0 ST arrays)
cat("\n[GSE32472]\n")
E <- d$expr; cl <- S$clin95
xc32 <- xcell_scores(2^E, rnaseq = FALSE)
mcp32 <- MCPcounter.estimate(E, featuresType = "HUGO_symbols")
lin <- P2$lin1; D32 <- P2$D32
T32 <- data.frame(gsm = d$gsm, y = cl$y, grade = cl$grade, ga = cl$ga_weeks, bw100 = cl$birthweight_g / 100, male = cl$male, day = cl$day,
                  module = D32$module, panT = P2$mk32[, "panT"], mono_score = P2$mk32[, "mono"], neut_score = P2$mk32[, "neut"],
                  lm22_T = lin$T, lm22_CD8 = d$frac[, "T.cells.CD8"],
                  lm22_CD4 = rowSums(d$frac[, grep("^T\\.cells\\.CD4", colnames(d$frac))]),
                  mcp_T = mcp32["T cells", ], mcp_CD8 = mcp32["CD8 T cells", ], mcp_B = mcp32["B lineage", ], mcp_NK = mcp32["NK cells", ],
                  mcp_mono = mcp32["Monocytic lineage", ], mcp_neut = mcp32["Neutrophils", ],
                  xcell_CD4 = xc32["CD4+ T-cells", ], xcell_CD4naive = xc32["CD4+ naive T-cells", ], xcell_CD8 = xc32["CD8+ T-cells", ],
                  xcell_CD8naive = xc32["CD8+ naive T-cells", ], xcell_B = xc32["B-cells", ], xcell_NK = xc32["NK cells", ],
                  xcell_mono = xc32["Monocytes", ], xcell_neut = xc32["Neutrophils", ],
                  d$genes9[, G9], check.names = FALSE)
write.csv(T32, file.path(R3, "data", "R3_GSE32472_table.csv"), row.names = FALSE)
write.csv(round(xc32, 5), file.path(R3, "tables", "R3_xCell_all_scores_GSE32472.csv"))
write.csv(round(mcp32, 4), file.path(R3, "tables", "R3_MCPcounter_all_scores_GSE32472.csv"))
cat("   xCell scores equal to zero: CD4+ T-cells", sum(T32$xcell_CD4 == 0), "| CD8+ T-cells", sum(T32$xcell_CD8 == 0), "of", nrow(T32), "\n")
cat("   candidate genes inside the MCP-counter T-cell / CD8 signatures:",
    paste(intersect(G9, c("CD28","CD3D","CD3G","CD5","CD6","CHRM3-AS2","CTLA4","FLT3LG","ICOS","MAL","MGC40069","PBX4","SIRPG","THEMIS","TNFRSF25","TRAT1","CD8B")), collapse = ", "), "\n")
writeLines(capture.output(sessionInfo()), file.path(R3, "logs", "sessionInfo_40_deconv_env.txt"))
sink()
