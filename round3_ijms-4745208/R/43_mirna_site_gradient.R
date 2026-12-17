# =====================================================================
# Round 3 (ijms-4745208) / Reviewer 2, comment 4: does predicted site strength track down-regulation?
#   Universe: the 16,483 genes of the round-2 target analysis (DE-tested, with a 3'UTR annotation; data/phase3_results.rds).
#   Response: covariate-adjusted log2 fold change (model A1: GA spline + BW + sex + day); unadjusted (U) shown for comparison.
#   Predictors, per seed family (let-7b-5p and let-7c-5p share the let-7 seed, so there are THREE families: let-7, miR-27, miR-182):
#     (a) strongest canonical site class in the 3'UTR, ordered 0 = none, 1 = 6mer, 2 = 7mer-A1, 3 = 7mer-m8, 4 = 8mer
#     (b) minus the cumulative weighted context++ score (TargetScan 8.0; 0 when the gene has no site).
#         Multiple sites in one 3'UTR are combined as TargetScan does: the cumulative weighted context++ score is the sum of the
#         site scores of the representative transcript, each weighted by the affected isoform ratio (Agarwal et al. 2015).
#     (c) number of families (0-3) with at least one >= 7mer site
#   Model: log2FC ~ predictor + log(3'UTR length) + mean expression. Test: one-sided for a negative slope
#   (stronger predicted site -> lower expression in BPD), Holm-corrected across the three families.
# Input: data/TargetScan80_human_3families_summary_counts.tsv (TargetScan 8.0 Summary_Counts.all_predictions, human rows, 3 families).
# =====================================================================
set.seed(20261217)
REV <- Sys.getenv("BPD_REV", ".")
R2 <- file.path(REV, "round2"); R3 <- file.path(REV, "round3_ijms-4745208")
suppressPackageStartupMessages(library(data.table))
sink(file.path(R3, "logs", "43_mirna_site_gradient.log"), split = TRUE); cat("Run:", format(Sys.time()), "\n")
P3 <- readRDS(file.path(R2, "data", "phase3_results.rds")); G <- as.data.table(P3$G)
ts <- fread(file.path(R3, "data", "TargetScan80_human_3families_summary_counts.tsv"))
setnames(ts, c("Gene Symbol","Number of conserved 8mer sites","Number of conserved 7mer-m8 sites","Number of conserved 7mer-1a sites",
               "Number of nonconserved 8mer sites","Number of nonconserved 7mer-m8 sites","Number of nonconserved 7mer-1a sites","Number of 6mer sites",
               "Cumulative weighted context++ score","Total context++ score"),
         c("gene","c8","c7m8","c7a1","n8","n7m8","n7a1","n6","cwcs","tcs"))
ts[, fam := c(`let-7-5p/98-5p` = "let7", `miR-27-3p` = "miR27", `miR-182-5p` = "miR182")[family]]
ts[, `:=`(s8 = c8 + n8, s7m8 = c7m8 + n7m8, s7a1 = c7a1 + n7a1)]
ts[, cls := fifelse(s8 > 0, 4L, fifelse(s7m8 > 0, 3L, fifelse(s7a1 > 0, 2L, fifelse(n6 > 0, 1L, 0L))))]
ts[, cwcs := suppressWarnings(as.numeric(cwcs))]
ts <- ts[order(gene, fam, cwcs)][!duplicated(paste(gene, fam))]            # one representative transcript per gene and family
cat(sprintf("TargetScan 8.0 human rows: %d gene-family records; genes: %d\n", nrow(ts), uniqueN(ts$gene)))
FAMS <- c("let7", "miR27", "miR182")
for (f in FAMS) { x <- ts[fam == f]; i <- match(G$gene, x$gene)
  G[, (paste0("cls_", f)) := fifelse(is.na(i), 0L, x$cls[i])]
  G[, (paste0("ctx_", f)) := fifelse(is.na(i) | is.na(x$cwcs[i]), 0, -x$cwcs[i])]
  G[, (paste0("n7_", f))  := fifelse(is.na(i), 0L, as.integer((x$s8 + x$s7m8 + x$s7a1)[i]))] }
G[, nfam7 := (cls_let7 >= 2) + (cls_miR27 >= 2) + (cls_miR182 >= 2)]
cat(sprintf("Universe: %d genes; 65 down-genes in universe: %d\n", nrow(G), sum(G$down)))
for (f in FAMS) cat(sprintf("  %-7s site class counts (none/6mer/7mer-A1/7mer-m8/8mer): %s; genes with >= 2 sites of >= 7 nt: %d\n", f,
                            paste(table(factor(G[[paste0("cls_", f)]], 0:4)), collapse = " / "), sum(G[[paste0("n7_", f)]] >= 2)))

fit1 <- function(resp, pred, data = G) { m <- lm(reformulate(c(pred, "log(utrlen)", "meanexpr"), resp), data); s <- summary(m)$coefficients[pred, ]
  ci <- confint(m)[pred, ]; c(beta = s[[1]], lo = ci[[1]], hi = ci[[2]], t = s[[3]], P_one_sided_negative = pt(s[[3]], m$df.residual), n = nobs(m)) }
RES <- rbindlist(lapply(c("lfc_A1", "lfc_U"), function(resp) rbindlist(lapply(FAMS, function(f) rbindlist(list(
  data.table(response = resp, family = f, predictor = "site class (0-4, per class)", t(fit1(resp, paste0("cls_", f)))),
  data.table(response = resp, family = f, predictor = "-cumulative weighted context++ score (per unit)", t(fit1(resp, paste0("ctx_", f)))),
  data.table(response = resp, family = f, predictor = "site class, genes with a site only", t(fit1(resp, paste0("cls_", f), G[get(paste0("cls_", f)) > 0]))),
  data.table(response = resp, family = f, predictor = "-context++ score, genes with a >= 7mer site only", t(fit1(resp, paste0("ctx_", f), G[get(paste0("cls_", f)) >= 2])))))))))
RES[, P_holm_3_families := p.adjust(P_one_sided_negative, "holm"), by = .(response, predictor)]
NF <- rbindlist(lapply(c("lfc_A1", "lfc_U"), function(resp) data.table(response = resp, family = "all three", predictor = "number of families with a >= 7mer site (0-3)", t(fit1(resp, "nfam7")), P_holm_3_families = NA_real_)))
RES <- rbind(RES, NF)
cat("\n== Site-strength gradient (negative beta = stronger predicted site, lower expression in BPD) ==\n")
print(as.data.frame(RES[, .(response, family, predictor, n, beta = signif(beta, 3), lo = signif(lo, 3), hi = signif(hi, 3), P_one_sided_negative = signif(P_one_sided_negative, 3), P_holm_3_families = signif(P_holm_3_families, 3))]), row.names = FALSE)
fwrite(RES, file.path(R3, "tables", "R3_M1_site_gradient.csv"))

CM <- rbindlist(lapply(FAMS, function(f) G[, .(family = f, n_genes = .N, n_of_65_down = sum(down), mean_lfc_A1 = mean(lfc_A1), se_lfc_A1 = sd(lfc_A1) / sqrt(.N),
                                              mean_lfc_U = mean(lfc_U), se_lfc_U = sd(lfc_U) / sqrt(.N)), by = .(site_class = get(paste0("cls_", f)))][order(site_class)]))
CM[, site_class_label := c("none", "6mer", "7mer-A1", "7mer-m8", "8mer")[site_class + 1]]
CMn <- G[, .(family = "families with >= 7mer site", n_genes = .N, n_of_65_down = sum(down), mean_lfc_A1 = mean(lfc_A1), se_lfc_A1 = sd(lfc_A1) / sqrt(.N),
             mean_lfc_U = mean(lfc_U), se_lfc_U = sd(lfc_U) / sqrt(.N)), by = .(site_class = nfam7)][order(site_class)]
CMn[, site_class_label := as.character(site_class)]
cat("\n== Mean log2FC by strongest site class ==\n"); print(as.data.frame(rbind(CM, CMn)), row.names = FALSE, digits = 3)
fwrite(rbind(CM, CMn), file.path(R3, "tables", "R3_M1_site_class_means.csv"))

# the 65 down-regulated genes: is a stronger site more common among them? (trend test on site class)
TR <- rbindlist(lapply(FAMS, function(f) { cl <- G[[paste0("cls_", f)]]; tb <- table(G$down, factor(cl >= 2, c(FALSE, TRUE)))
  pt <- prop.trend.test(tapply(G$down, cl, sum), tapply(G$down, cl, length)); ft <- fisher.test(tb)
  data.table(family = f, down_with_7mer = tb["TRUE", "TRUE"], down_total = sum(G$down), univ_with_7mer_pct = 100 * mean(cl >= 2), fisher_OR = ft$estimate, fisher_lo = ft$conf.int[1],
             fisher_hi = ft$conf.int[2], fisher_P = ft$p.value, trend_P = pt$p.value) }))
TR[, fisher_P_holm := p.adjust(fisher_P, "holm")]
cat("\n== 65 down-regulated genes: presence of a >= 7mer site ==\n"); print(as.data.frame(TR), row.names = FALSE, digits = 3)
fwrite(TR, file.path(R3, "tables", "R3_M1_down65_site_presence.csv"))
fwrite(G[, .(gene, down, up, lfc_U, lfc_A1, utrlen, meanexpr, cls_let7, cls_miR27, cls_miR182, ctx_let7, ctx_miR27, ctx_miR182, nfam7)], file.path(R3, "data", "R3_M1_gene_table.csv"))

# the pre-specified round-2 rule, restated with and without multiplicity correction (Reviewer 1, comment 1)
sh <- P3$shift[P3$shift$model == "A1", ]; sh$P_holm <- p.adjust(sh$P_one_sided_lower, "holm")
cat("\n== Round-2 genome-wide shift (binary target status, model A1): one-sided P and Holm across the three families ==\n"); print(sh, row.names = FALSE, digits = 3)
fwrite(sh, file.path(R3, "tables", "R3_M1_round2_shift_with_holm.csv"))
sink()
