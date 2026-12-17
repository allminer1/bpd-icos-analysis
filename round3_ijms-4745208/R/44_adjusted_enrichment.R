# =====================================================================
# Round 3 (ijms-4745208) / Reviewer 3, comment 3: functional enrichment on the ADJUSTED results
#   The over-representation analysis of Figure 4 used the unadjusted 65-gene list. After adjustment no gene
#   passes the thresholds, so a list-based test is not possible; rank-based tests are used instead.
#   a) preranked GSEA (fgsea, moderated t) for GO BP, KEGG (legacy) and Reactome under
#        GSE32472: U (unadjusted), A1 (GA spline + BW + sex + day), A2-markers (A1 + pan-T, monocyte, neutrophil scores)
#        GSE220135: U, A (GA + BW + sex), A+comp (A + methylation T-cell and granulocyte proportions, logit)
#   b) camera (competitive, inter-gene correlation estimated) for the gene sets highlighted in Figure 4 / Section 3.2
# Also writes data/entrez_symbol_map.csv (used by R/40).
# Run: BPD_REV=/path/to/revision_ijms Rscript R/44_adjusted_enrichment.R      (R >= 4.5; limma, fgsea, msigdbr)
# =====================================================================
set.seed(20261217)
REV <- Sys.getenv("BPD_REV", ".")
R2 <- file.path(REV, "round2"); R3 <- file.path(REV, "round3_ijms-4745208")
suppressPackageStartupMessages({library(limma); library(splines); library(fgsea); library(msigdbr); library(data.table)})
sink(file.path(R3, "logs", "44_adjusted_enrichment.log"), split = TRUE)
cat("Run:", format(Sys.time()), "| limma", as.character(packageVersion("limma")), "| fgsea", as.character(packageVersion("fgsea")),
    "| msigdbr", as.character(packageVersion("msigdbr")), "\n")
S <- readRDS(file.path(R2, "data", "r2_objects.rds")); P1 <- readRDS(file.path(R2, "data", "phase1_results.rds")); P2 <- readRDS(file.path(R2, "data", "phase2_results.rds"))
d <- S$d; cl <- S$clin95; mv <- S$v$meta

# ------------------------------------------------------------------ gene sets
getsets <- function(coll, sub) { m <- as.data.frame(msigdbr(species = "Homo sapiens", collection = coll, subcollection = sub)); m }
M <- list(GOBP = getsets("C5", "GO:BP"), GOCC = getsets("C5", "GO:CC"), KEGG = getsets("C2", "CP:KEGG_LEGACY"), REACTOME = getsets("C2", "CP:REACTOME"))
cat("MSigDB version:", unique(M$GOBP$db_version), "\n")
ecol <- intersect(c("ncbi_gene", "entrez_gene"), names(M$GOBP))[1]
map <- unique(do.call(rbind, lapply(M, function(m) data.frame(entrez = m[[ecol]], gene_symbol = m$gene_symbol))))
map <- map[!is.na(map$entrez) & !duplicated(map$entrez), ]
fwrite(map, file.path(R3, "data", "entrez_symbol_map.csv")); cat("entrez-symbol map:", nrow(map), "genes\n")
SETS <- lapply(M[c("GOBP", "KEGG", "REACTOME")], function(m) split(m$gene_symbol, m$gs_name))
ALL  <- lapply(M, function(m) split(m$gene_symbol, m$gs_name))
FIG4 <- c(GOBP = "GOBP_REGULATION_OF_T_CELL_ACTIVATION", GOBP = "GOBP_T_CELL_RECEPTOR_SIGNALING_PATHWAY", GOCC = "GOCC_T_CELL_RECEPTOR_COMPLEX",
          KEGG = "KEGG_T_CELL_RECEPTOR_SIGNALING_PATHWAY", KEGG = "KEGG_PRIMARY_IMMUNODEFICIENCY",
          REACTOME = "REACTOME_IMMUNOREGULATORY_INTERACTIONS_BETWEEN_A_LYMPHOID_AND_A_NON_LYMPHOID_CELL",
          REACTOME = "REACTOME_TRANSLOCATION_OF_ZAP_70_TO_IMMUNOLOGICAL_SYNAPSE", REACTOME = "REACTOME_TCR_SIGNALING",
          REACTOME = "REACTOME_REGULATION_OF_T_CELL_ACTIVATION_BY_CD28_FAMILY", REACTOME = "REACTOME_CO_STIMULATION_BY_CD28")
fig4 <- mapply(function(db, nm) ALL[[db]][[nm]], names(FIG4), FIG4, SIMPLIFY = FALSE); names(fig4) <- FIG4
miss <- names(fig4)[sapply(fig4, is.null)]
if (length(miss)) cat("Figure 4 sets not present in this MSigDB release (dropped):", paste(miss, collapse = ", "), "\n")
fig4 <- fig4[!sapply(fig4, is.null)]; FIG4 <- FIG4[FIG4 %in% names(fig4)]

gene_level <- function(tt) { tt <- tt[order(tt$P.Value), ]; tt[!duplicated(tt$sym), ] }
run_fg <- function(stat) rbindlist(lapply(names(SETS), function(db) { set.seed(20261217)
  r <- fgsea(SETS[[db]], stat, minSize = 15, maxSize = 500, eps = 0); r$db <- db; r[, .(db, pathway, size, NES, pval, padj)] }))
summ_fg <- function(r, cohort, model) data.frame(cohort = cohort, model = model, r[, .(n_sets = .N, n_q05 = sum(padj < 0.05, na.rm = TRUE),
  n_q05_negative = sum(padj < 0.05 & NES < 0, na.rm = TRUE), n_q05_positive = sum(padj < 0.05 & NES > 0, na.rm = TRUE)), by = db])
tcell_pat <- "T_CELL|TCR|LYMPHOCYTE|CD28|ZAP_70|PD_1|IMMUNOLOGICAL_SYNAPSE"

# ------------------------------------------------------------------ GSE32472
cv <- data.frame(y = factor(ifelse(cl$y == 1, "bpd", "cont"), levels = c("cont", "bpd")), ga = cl$ga_weeks, bw100 = cl$birthweight_g / 100,
                 male = cl$male, day = cl$day, panT = P2$mk32[, "panT"], mono = P2$mk32[, "mono"], neut = P2$mk32[, "neut"])
des32 <- list(U = model.matrix(~ y, cv), A1 = model.matrix(~ y + ns(ga, df = 3) + bw100 + male + day, cv),
              `A2-markers` = model.matrix(~ y + ns(ga, df = 3) + bw100 + male + day + panT + mono + neut, cv))
TT32 <- list(U = P1$TT$U, A1 = P1$TT$A1, `A2-markers` = P2$TT2$`A2-markers`)
E32 <- d$expr
FG <- list(); SUM <- list(); CAM <- list()
for (k in names(TT32)) {
  g <- gene_level(TT32[[k]]); stat <- setNames(g$t, g$sym); stat <- stat[is.finite(stat)]
  r <- run_fg(stat); FG[[paste("GSE32472", k)]] <- cbind(cohort = "GSE32472", model = k, r); SUM[[length(SUM) + 1]] <- summ_fg(r, "GSE32472", k)
  idx <- ids2indices(fig4, rownames(E32)); cm <- camera(E32, idx, des32[[k]], contrast = "ybpd", inter.gene.cor = NA, sort = FALSE)
  CAM[[length(CAM) + 1]] <- data.frame(cohort = "GSE32472", model = k, set = rownames(cm), n_genes = cm$NGenes, direction = cm$Direction, camera_P = cm$PValue,
                                       fgsea_NES = r$NES[match(rownames(cm), r$pathway)], fgsea_padj = r$padj[match(rownames(cm), r$pathway)])
}

# ------------------------------------------------------------------ GSE220135 (limma-trend on the blind VST used throughout the manuscript)
V <- S$v$vst; lg <- function(p) qlogis(pmin(pmax(p, 0.001), 0.999))
c2 <- data.frame(y = factor(ifelse(mv$y == 1, "bpd", "cont"), levels = c("cont", "bpd")), ga = mv$ga, bw100 = mv$bw / 100, male = as.integer(mv$sex == "M"),
                 lT = lg((mv$cd4t_pct + mv$cd8t_pct) / 100), lGran = lg(mv$gran_pct / 100), row.names = mv$gsm)
mods <- list(U = list(f = ~ y, keep = rep(TRUE, nrow(c2))),
             A = list(f = ~ y + ga + bw100 + male, keep = complete.cases(c2[, c("ga", "bw100", "male")])),
             `A (n with methylation)` = list(f = ~ y + ga + bw100 + male, keep = complete.cases(c2)),
             `A+composition` = list(f = ~ y + ga + bw100 + male + lT + lGran, keep = complete.cases(c2)))
DE22 <- list()
for (k in names(mods)) {
  kp <- mods[[k]]$keep; X <- model.matrix(mods[[k]]$f, c2[kp, ]); fit <- eBayes(lmFit(V[, kp], X), trend = TRUE)
  tt <- topTable(fit, coef = "ybpd", number = Inf, sort.by = "none"); tt$sym <- rownames(tt); DE22[[k]] <- tt
  cat(sprintf("GSE220135 %-24s n = %d (BPD %d): genes with BH q < 0.05: %d (down %d, up %d)\n", k, sum(kp), sum(c2$y[kp] == "bpd"),
              sum(tt$adj.P.Val < 0.05), sum(tt$adj.P.Val < 0.05 & tt$logFC < 0), sum(tt$adj.P.Val < 0.05 & tt$logFC > 0)))
  stat <- setNames(tt$t, tt$sym); r <- run_fg(stat)
  FG[[paste("GSE220135", k)]] <- cbind(cohort = "GSE220135", model = k, r); SUM[[length(SUM) + 1]] <- summ_fg(r, "GSE220135", k)
  idx <- ids2indices(fig4, rownames(V)); cm <- camera(V[, kp], idx, X, contrast = "ybpd", inter.gene.cor = NA, sort = FALSE)
  CAM[[length(CAM) + 1]] <- data.frame(cohort = "GSE220135", model = k, set = rownames(cm), n_genes = cm$NGenes, direction = cm$Direction, camera_P = cm$PValue,
                                       fgsea_NES = r$NES[match(rownames(cm), r$pathway)], fgsea_padj = r$padj[match(rownames(cm), r$pathway)])
}
saveRDS(DE22, file.path(R3, "data", "R3_GSE220135_limma_tables.rds"))

FGa <- rbindlist(FG); SUMa <- do.call(rbind, SUM); CAMa <- do.call(rbind, CAM)
CAMa$camera_q_within_model <- ave(CAMa$camera_P, CAMa$cohort, CAMa$model, FUN = function(p) p.adjust(p, "BH"))
FGa$tcell_set <- grepl(tcell_pat, FGa$pathway)
tc <- FGa[, .(n_Tcell_sets = sum(tcell_set), n_Tcell_q05_negative = sum(tcell_set & padj < 0.05 & NES < 0, na.rm = TRUE)), by = .(cohort, model)]
cat("\n== Preranked GSEA: number of gene sets with BH q < 0.05 ==\n"); print(SUMa, row.names = FALSE)
cat("\n== T-cell-related sets (name matches ", tcell_pat, ") with q < 0.05 and negative NES ==\n"); print(as.data.frame(tc), row.names = FALSE)
cat("\n== Gene sets highlighted in Figure 4 / Section 3.2 ==\n"); print(CAMa, row.names = FALSE, digits = 3)
top <- FGa[, .SD[order(pval)][1:15], by = .(cohort, model)]
cat("\n== Top 15 sets per model ==\n"); print(as.data.frame(top[, .(cohort, model, db, pathway = substr(pathway, 1, 70), size, NES = round(NES, 2), padj = signif(padj, 2))]), row.names = FALSE)
fwrite(SUMa, file.path(R3, "tables", "R3_E1_gsea_summary.csv")); fwrite(CAMa, file.path(R3, "tables", "R3_E1_figure4_sets_by_model.csv"))
fwrite(FGa[padj < 0.25 | pathway %in% FIG4][order(cohort, model, pval)], file.path(R3, "tables", "R3_E1_fgsea_q25_all_models.csv"))
fwrite(top, file.path(R3, "tables", "R3_E1_fgsea_top15_per_model.csv")); fwrite(as.data.frame(tc), file.path(R3, "tables", "R3_E1_Tcell_sets_count.csv"))
# concordance of the adjusted statistics between cohorts
g32 <- gene_level(TT32$A1); common <- intersect(g32$sym, rownames(DE22$A))
cat(sprintf("\nCross-cohort concordance of adjusted t statistics (A1 vs A): Spearman rho = %.3f over %d genes\n",
            cor(g32$t[match(common, g32$sym)], DE22$A[common, "t"], method = "spearman"), length(common)))
writeLines(capture.output(sessionInfo()), file.path(R3, "logs", "sessionInfo_44.txt"))
sink()
