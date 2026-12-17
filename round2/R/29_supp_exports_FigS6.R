# =====================================================================
# Round 2 / Phase 9-10 -- exports for Supplementary Tables S16-S17 and Figure S6
#   * per-gene results for the 65 down-regulated genes under U, A1, A2, A2-minus65, A2-markers (Table S16)
#   * gestational-age strata of the module score (Table S17)
#   * Figure S6 = previous Figure 7 (gene-fraction Spearman correlations), redrawn with blank cells instead of "NA"
# =====================================================================
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
set.seed(20261011)
REV <- Sys.getenv("BPD_REV", "."); R2 <- file.path(REV, "round2")
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
S <- readRDS(file.path(R2, "data", "r2_objects.rds")); P1 <- readRDS(file.path(R2, "data", "phase1_results.rds"))
P2 <- readRDS(file.path(R2, "data", "phase2_results.rds")); d <- S$d; down65 <- S$down65

gl <- function(tt) { tt <- tt[!is.na(tt$sym), ]; tt <- tt[order(tt$P.Value), ]; tt <- tt[!duplicated(tt$sym), ]; tt[match(down65, tt$sym), ] }
mods <- c(list(U = P1$TT$U, A1 = P1$TT$A1), P2$TT2[c("A2", "A2-minus65", "A2-markers")])
G65 <- data.frame(gene = down65, candidate = down65 %in% d$GENES9)
for (k in names(mods)) { g <- gl(mods[[k]]); G65[[paste0("log2FC_", k)]] <- g$logFC; G65[[paste0("q_", k)]] <- g$adj.P.Val }
G65 <- G65[order(G65$log2FC_U), ]
write.csv(G65, file.path(R2, "tables", "R2_M1M2_65genes_by_model.csv"), row.names = FALSE)
write.csv(P1$ST, file.path(R2, "tables", "R2_M1_GA_strata.csv"), row.names = FALSE)
cat(sprintf("65-gene table: %d genes; q < 0.05 & |log2FC| >= 0.5 under A1: %d\n", nrow(G65), sum(G65$q_A1 < 0.05 & abs(G65$log2FC_A1) >= 0.5, na.rm = TRUE)))

# ---- Figure S6 (previous Figure 7)
G6 <- setdiff(d$GENES9, c("ICOS", "CD28", "CD96")); FR <- d$FRAC13
cc <- expand.grid(gene = G6, cell = FR, stringsAsFactors = FALSE)
cc$rho <- mapply(function(g, f) cor(d$genes9[, g], d$frac[, f], method = "spearman"), cc$gene, cc$cell)
cc$P <- mapply(function(g, f) cor.test(d$genes9[, g], d$frac[, f], method = "spearman", exact = FALSE)$p.value, cc$gene, cc$cell)
cc$q <- p.adjust(cc$P, "BH"); cc$star <- ifelse(cc$q < 0.001, "***", ifelse(cc$q < 0.01, "**", ifelse(cc$q < 0.05, "*", "")))
cc$show <- abs(cc$rho) >= 0.5 & cc$q < 0.05
cat(sprintf("Figure S6 check: PRKCH vs T.cells.CD8 rho = %.2f (legend: 0.59); cells meeting |rho| >= 0.5 & q < 0.05: %d of %d\n",
            cc$rho[cc$gene == "PRKCH" & cc$cell == "T.cells.CD8"], sum(cc$show), nrow(cc)))
write.csv(cc, file.path(R2, "tables", "R2_FigS6_gene_fraction_correlations.csv"), row.names = FALSE)
lab <- function(x) gsub("\\.", " ", sub("T.cells.CD4.memory.", "CD4 memory ", sub("T.cells.CD4.naive", "CD4 naive", sub("T.cells.CD8", "CD8 T", x))))
cc$cell_l <- factor(lab(cc$cell), levels = lab(FR)); cc$gene <- factor(cc$gene, levels = rev(G6))
fill <- scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B35806", midpoint = 0, limits = c(-1, 1), name = "Spearman ρ", na.value = "white")
th <- theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(), plot.title = element_text(face = "bold"))
pA <- ggplot(cc, aes(cell_l, gene, fill = rho)) + geom_tile(colour = "grey85") + geom_text(aes(label = star), size = 3) + fill + th +
  labs(x = NULL, y = NULL, title = "A  All 78 correlations (* q < 0.05, ** q < 0.01, *** q < 0.001)")
pB <- ggplot(cc, aes(cell_l, gene, fill = ifelse(show, rho, NA))) + geom_tile(colour = "grey85") +
  geom_text(aes(label = ifelse(show, sprintf("%.2f", rho), "")), size = 2.8) + fill + th +
  labs(x = NULL, y = NULL, title = "B  Correlations with |ρ| ≥ 0.50 and q < 0.05 (other cells blank)")
p <- pA / pB + plot_layout(guides = "collect")
for (ext in c("png", "tiff")) ggsave(file.path(R2, "figures", paste0("R2_FigS6_gene_fraction.", ext)), p, width = 7.5, height = 6.5, dpi = 600,
                                     bg = "white")

# ---- small tables for S19, S20, S23 (values from saved results; nothing re-estimated)
PP <- readRDS(file.path(R2, "data", "phase5_permutation.rds")); prev <- readRDS(file.path(R2, "data", "phase5_nested.rds"))$A1$r$auc_rep[1]
write.csv(data.frame(B = length(PP$perm), design = "1 x 10-fold per permutation", observed_AUC = PP$obs_auc, null_mean = mean(PP$perm),
                     null_p2.5 = quantile(PP$perm, .025), null_p97.5 = quantile(PP$perm, .975), null_max = max(PP$perm),
                     n_perm_no_gene_selected = sum(abs(PP$perm - prev) < 1e-9), n_null_ge_observed = sum(PP$perm >= PP$obs_auc), P = PP$P),
          file.path(R2, "tables", "R2_M5_permutation_summary.csv"), row.names = FALSE)
V <- readRDS(file.path(REV, "results_validation.rds"))
write.csv(V$adj, file.path(R2, "tables", "R2_M6_ICOS_adjusted_variants.csv"), row.names = FALSE)
rho <- as.data.frame(P2$rho); rho$comparison <- rownames(P2$rho)
write.csv(rho[, c("comparison", setdiff(names(rho), "comparison"))], file.path(R2, "tables", "R2_M2_lineage_agreement.csv"), row.names = FALSE)
