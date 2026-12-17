# =====================================================================
# Round 3 (ijms-4745208) / Reviewer 1, comment 3 (Figure 4 unreadable) and Reviewer 3, comment 3
#   Re-computes the over-representation analysis behind Figure 4 (65 genes down-regulated BEFORE adjustment) so that the
#   figure can be redrawn at a readable size, with the same settings as Section 2.5:
#   clusterProfiler / ReactomePA, background = annotated genes tested on GPL6244, BH FDR < 0.05, GO simplified (Wang, 0.70).
#   The original figure script is not in this project folder (it was made on another computer); counts are compared
#   with the manuscript text in the log.
# Output: tables/R3_F4_ORA_{GO,KEGG,Reactome}.csv  -> py/47_figures.py
# =====================================================================
set.seed(20261217)
REV <- Sys.getenv("BPD_REV", ".")
R2 <- file.path(REV, "round2"); R3 <- file.path(REV, "round3_ijms-4745208")
suppressPackageStartupMessages({library(clusterProfiler); library(ReactomePA); library(org.Hs.eg.db)})
sink(file.path(R3, "logs", "45_figure4_ORA.log"), split = TRUE)
cat("Run:", format(Sys.time()), "| clusterProfiler", as.character(packageVersion("clusterProfiler")), "| ReactomePA", as.character(packageVersion("ReactomePA")), "\n")
S <- readRDS(file.path(R2, "data", "r2_objects.rds")); down65 <- S$down65
univ_sym <- unique(na.omit(S$sym[rownames(S$de_U_97)]))                 # annotated genes among the transcripts tested (GPL6244)
eg <- suppressMessages(bitr(univ_sym, "SYMBOL", "ENTREZID", OrgDb = org.Hs.eg.db)); eg <- eg[!duplicated(eg$SYMBOL), ]
gene <- eg$ENTREZID[match(down65, eg$SYMBOL)]; gene <- gene[!is.na(gene)]
cat(sprintf("65 down-regulated genes: %d mapped to Entrez; background: %d genes\n", length(gene), nrow(eg)))
fe <- function(df) { gr <- sapply(strsplit(df$GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
  br <- sapply(strsplit(df$BgRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2])); df$gene_ratio <- gr; df$fold_enrichment <- gr / br; df }
GO <- do.call(rbind, lapply(c("BP", "CC", "MF"), function(o) { e <- enrichGO(gene, OrgDb = org.Hs.eg.db, ont = o, universe = eg$ENTREZID, pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 1, readable = TRUE)
  n0 <- nrow(as.data.frame(e)); if (n0 > 0) e <- simplify(e, cutoff = 0.70, by = "p.adjust", select_fun = min, measure = "Wang")
  d <- as.data.frame(e); cat(sprintf("GO %s: %d terms at FDR < 0.05, %d after simplify\n", o, n0, nrow(d))); if (nrow(d)) cbind(ontology = o, fe(d)) else NULL }))
KE <- tryCatch({ e <- enrichKEGG(gene, organism = "hsa", universe = eg$ENTREZID, pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 1); fe(as.data.frame(setReadable(e, org.Hs.eg.db, "ENTREZID"))) },
               error = function(e) { cat("KEGG REST not reachable:", conditionMessage(e), "\n"); NULL })
RE <- fe(as.data.frame(enrichPathway(gene, organism = "human", universe = eg$ENTREZID, pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 1, readable = TRUE)))
keep <- c("ID", "Description", "GeneRatio", "BgRatio", "gene_ratio", "fold_enrichment", "pvalue", "p.adjust", "Count", "geneID")
write.csv(GO[, c("ontology", keep)], file.path(R3, "tables", "R3_F4_ORA_GO.csv"), row.names = FALSE)
if (!is.null(KE)) write.csv(KE[, intersect(c("category", "subcategory", keep), names(KE))], file.path(R3, "tables", "R3_F4_ORA_KEGG.csv"), row.names = FALSE)
write.csv(RE[, keep], file.path(R3, "tables", "R3_F4_ORA_Reactome.csv"), row.names = FALSE)
show <- function(d, by) { d <- d[order(d[[by]], decreasing = by != "p.adjust"), ]; head(d[, c("Description", "Count", "fold_enrichment", "p.adjust")], 13) }
cat("\nGO BP (by FDR):\n"); print(show(GO[GO$ontology == "BP", ], "p.adjust"), row.names = FALSE, digits = 3)
cat("\nGO CC (by FDR):\n"); print(show(GO[GO$ontology == "CC", ], "p.adjust"), row.names = FALSE, digits = 3)
if (!is.null(KE)) { cat("\nKEGG (by FDR):\n"); print(show(KE, "p.adjust"), row.names = FALSE, digits = 3) }
cat("\nReactome (by FDR):\n"); print(show(RE, "p.adjust"), row.names = FALSE, digits = 3)
cat("\nManuscript Section 3.2 names: GO BP 'regulation of T cell activation' (most significant), GO CC 'T cell receptor complex',\n",
    "KEGG 'T cell receptor signaling pathway' (most significant) and 'Primary immunodeficiency' (highest enrichment),\n",
    "Reactome 'Immunoregulatory interactions between a Lymphoid and a non-Lymphoid cell' (most significant) and 'Translocation of ZAP-70 to Immunological synapse' (highest enrichment).\n")
sink()
